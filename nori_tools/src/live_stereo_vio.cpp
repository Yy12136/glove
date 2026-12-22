// Streaming adapter for the existing fresh-stereo full-VIO v3 objects.
// Binary stdin contains ONLY arrived measurements. No dataset or trajectory
// input, loop closure, backward smoothing, or WRIST camera input is supported.
#include <chrono>
#include <atomic>
#include <ctime>
#include <mutex>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <thread>
#include <vector>
#include <opencv2/imgcodecs.hpp>
#include <tbb/global_control.h>
#include <basalt/vi_estimator/vio_estimator.h>
#include <basalt/calibration/calibration.hpp>
#include <basalt/serialization/headers_serialization.h>

static int64_t now_ns() {
  timespec t;
  if(clock_gettime(CLOCK_MONOTONIC_RAW,&t))throw std::runtime_error("RAW host clock unavailable");
  return int64_t(t.tv_sec)*1000000000+t.tv_nsec;
}
static void read_exact(char* data, size_t size) {
  if (!std::cin.read(data, size)) throw std::runtime_error("Truncated live input");
}
template<class T> static T value(const char* data) {
  T out; std::memcpy(&out,data,sizeof(T)); return out;
}

int main(int argc,char** argv) {
  if(argc!=3) { std::cerr<<"Usage: live_stereo_vio calibration.json config.json\n"; return 2; }
  try {
    tbb::global_control threads(tbb::global_control::max_allowed_parallelism,4);
    cv::setNumThreads(1);
    basalt::Calibration<double> calib;
    {std::ifstream file(argv[1]); cereal::JSONInputArchive archive(file); archive(calib);}
    if(calib.intrinsics.size()!=2 || calib.cam_time_offset_ns!=0)
      throw std::runtime_error("Need RGB13 stereo and already-applied camera time offset");
    basalt::VioConfig config; config.load(argv[2]);
    if(config.optical_flow_type!="geometry_guided_stereo" || config.vio_enforce_realtime)
      throw std::runtime_error("Unexpected full-VIO config");
    auto flow=basalt::OpticalFlowFactory::getOpticalFlow(config,calib);
    auto vio=basalt::VioEstimatorFactory::getVioEstimator(config,calib,basalt::constants::g,true,true);
    tbb::concurrent_bounded_queue<basalt::PoseVelBiasState<double>::Ptr> states;
    states.set_capacity(100);
    flow->input_queue.set_capacity(1);
    vio->vision_data_queue.set_capacity(1);
    vio->imu_data_queue.set_capacity(10000);
    tbb::concurrent_bounded_queue<basalt::OpticalFlowResult::Ptr> tracked;
    tracked.set_capacity(1);
    flow->output_queue=&tracked;
    vio->out_state_queue=&states;
    vio->initialize(Eigen::Vector3d::Zero(),Eigen::Vector3d::Zero());
    std::ofstream output("live_states.jsonl"),drops("live_drops.jsonl");
    if(!output||!drops) throw std::runtime_error("Cannot open live output logs");
    output<<std::setprecision(17);
    std::mutex drops_mutex;
    std::atomic<uint64_t> dropped_tracked{0};
    // Do not let a blocked estimator queue force optical flow to carry an
    // extra stale image. Keep only the newest waiting tracked frame. IMU
    // samples are never dropped and the estimator integrates the full gap.
    std::thread dispatch([&] {
      basalt::OpticalFlowResult::Ptr next;
      while(true) {
        tracked.pop(next);
        if(!next){vio->vision_data_queue.push(nullptr);break;}
        while(!vio->vision_data_queue.try_push(next)) {
          basalt::OpticalFlowResult::Ptr stale;
          if(vio->vision_data_queue.try_pop(stale)&&stale) {
            std::lock_guard<std::mutex> lock(drops_mutex);
            drops<<"{\"timestamp_ns\":"<<stale->t_ns<<",\"dropped_ns\":"<<now_ns()<<",\"stage\":\"tracked_waiting\"}\n";
            drops.flush();++dropped_tracked;
          }
        }
      }
    });
    std::thread sink([&] {
      basalt::PoseVelBiasState<double>::Ptr s;
      while(true) {
        states.pop(s); if(!s)break;
        const auto matrix=s->T_w_i.matrix();
        output<<"{\"timestamp_ns\":"<<s->t_ns<<",\"arrival_ns\":"<<now_ns()
              <<",\"T_world_ego_imu\":[";
        for(int r=0;r<4;++r) { if(r)output<<','; output<<'[';
          for(int c=0;c<4;++c){if(c)output<<','; output<<matrix(r,c);} output<<']'; }
        output<<']';
        auto vec=[&](const char* name,const Eigen::Vector3d& v) {
          output<<",\""<<name<<"\":["<<v[0]<<','<<v[1]<<','<<v[2]<<']';
        };
        vec("velocity",s->vel_w_i);vec("gyro_bias",s->bias_gyro);vec("accel_bias",s->bias_accel);
        output<<"}\n"; output.flush();
        if(!output) {std::cerr<<"Live pose output failed\n";std::exit(3);}
      }
    });
    int64_t last_imu=std::numeric_limits<int64_t>::min(),last_image=last_imu;
    uint64_t images=0,imu=0,dropped=0;
    std::cout<<"LIVE_INPUT_READY\n"<<std::flush;
    try {
      while(true) {
        char header[20];read_exact(header,sizeof(header));
        if(std::memcmp(header,"LVI1",4))throw std::runtime_error("Bad live input magic");
        const auto type=value<uint32_t>(header+4);
        const auto t=value<int64_t>(header+8);
        const auto size=value<uint32_t>(header+16);
        if(size>16*1024*1024)throw std::runtime_error("Oversize live payload");
        std::vector<char> bytes(size); if(size)read_exact(bytes.data(),size);
        if(type==0) {if(size)throw std::runtime_error("Nonempty END");break;}
        if(type==1) {
          if(size!=48||t<=last_imu)throw std::runtime_error("Bad/reordered IMU");
          auto data=std::make_shared<basalt::ImuData<double>>();data->t_ns=t;
          for(int j=0;j<3;++j) {
            data->gyro[j]=value<double>(bytes.data()+8*j);
            data->accel[j]=value<double>(bytes.data()+8*(j+3));
          }
          if(!data->gyro.allFinite()||!data->accel.allFinite())throw std::runtime_error("Nonfinite IMU");
          if(!vio->imu_data_queue.try_push(data))throw std::runtime_error("IMU queue overflow; no silent drops");
          last_imu=t;++imu;
        } else if(type==2) {
          if(size<8||t<=last_image)throw std::runtime_error("Bad/reordered images");
          uint32_t lengths[2]={value<uint32_t>(bytes.data()),value<uint32_t>(bytes.data()+4)};
          if(uint64_t(lengths[0])+lengths[1]+8!=size)throw std::runtime_error("Image length mismatch");
          auto data=std::make_shared<basalt::OpticalFlowInput>(); data->t_ns=t;data->img_data.resize(2);
          size_t offset=8;
          for(int c=0;c<2;++c) {
            cv::Mat encoded(1,lengths[c],CV_8UC1,bytes.data()+offset);
            cv::Mat image=cv::imdecode(encoded,cv::IMREAD_GRAYSCALE);offset+=lengths[c];
            if(image.cols!=1280||image.rows!=1024)throw std::runtime_error("Unexpected image size");
            data->img_data[c].img.reset(new basalt::ManagedImage<uint16_t>(image.cols,image.rows));
            for(int y=0;y<image.rows;++y)for(int x=0;x<image.cols;++x)
              data->img_data[c].img->ptr[y*image.cols+x]=uint16_t(image.at<uint8_t>(y,x))<<8;
          }
          while(!flow->input_queue.try_push(data)) {
            basalt::OpticalFlowInput::Ptr stale;
            if(flow->input_queue.try_pop(stale)&&stale) {
              std::lock_guard<std::mutex> lock(drops_mutex);
              drops<<"{\"timestamp_ns\":"<<stale->t_ns<<",\"dropped_ns\":"<<now_ns()<<"}\n";
              drops.flush();++dropped;
            }
          }
          last_image=t;++images;
        } else throw std::runtime_error("Unknown live input type");
      }
    } catch(const std::exception& e) {
      std::cerr<<"LIVE_INPUT_ERROR: "<<e.what()<<'\n'<<std::flush;
      std::exit(2); // no waiting indefinitely on a corrupt/incomplete producer
    }
    vio->imu_data_queue.push(nullptr);
    flow->input_queue.push(nullptr);
    dispatch.join();vio->maybe_join();sink.join();
    flow.reset();vio.reset();
    std::ofstream report("live_engine_summary.json");
    report<<"{\"input_images\":"<<images<<",\"input_imu\":"<<imu
          <<",\"dropped_waiting_images\":"<<dropped<<",\"dropped_waiting_tracked\":"<<dropped_tracked.load()
          <<",\"host_clock\":\"CLOCK_MONOTONIC_RAW\",\"full_vio\":true,\"wrist_vio\":false}\n";
    return 0;
  } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
}
