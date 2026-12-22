#pragma once
// Offline pure-VO repair. No IMU, mocap, VIO trajectory, or temporal smoothing.
#include <basalt/vi_estimator/ba_base.h>
#include <basalt/utils/ba_utils.h>
#include <opencv2/calib3d.hpp>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>

namespace fresh_vo {
using Base=basalt::BundleAdjustmentBase<double>;
using Flow=basalt::OpticalFlowResult;
using Cal=basalt::Calibration<double>;
using Pose=Sophus::SE3d;
using V2=Eigen::Vector2d;
using V3=Eigen::Vector3d;
using V4=Eigen::Vector4d;
using Connections=std::vector<std::vector<int>>;
using StereoPoints=Eigen::aligned_map<int,V3>;
constexpr int MIN_INLIERS=12;
constexpr int LOW_MAP_OBSERVATIONS=40;
constexpr double PIXEL_GATE=3.;

inline StereoPoints stereoPoints(const Flow& flow,const Cal& cal) {
  StereoPoints points;
  const Pose source_from_target=cal.T_i_c[0].inverse()*cal.T_i_c[1];
  const Pose target_from_source=source_from_target.inverse();
  for(const auto& [id,p]:flow.observations[0]) {
    auto right=flow.observations[1].find(id);if(right==flow.observations[1].end())continue;
    V2 l=p.translation().cast<double>(),r=right->second.translation().cast<double>();
    V4 a,b;
    if(!cal.intrinsics[0].unproject(l,a)||!cal.intrinsics[1].unproject(r,b))continue;
    V4 homogeneous=Base::triangulate(a.head<3>(),b.head<3>(),source_from_target);
    if(!homogeneous.allFinite()||homogeneous[3]<=0)continue;
    V3 xyz=homogeneous.head<3>()/homogeneous[3],xyz_right=target_from_source*xyz;
    if(xyz.z()<=.1||xyz_right.z()<=.1||xyz.norm()>100)continue;
    V2 lp,rp;
    if(!cal.intrinsics[0].project(xyz,lp)||!cal.intrinsics[1].project(xyz_right,rp))continue;
    if((lp-l).norm()>2.5||(rp-r).norm()>2.5)continue;
    points[int(id)]=xyz;
  }
  return points;
}

struct Motion {
  bool valid=false;
  int candidates=0,second_view_checked=0;
  Pose current_cam_from_previous_cam;
  std::set<int> inliers,candidate_ids;
  StereoPoints points;
  double median_pixel_error=1e9,reverse_translation_error=-1,reverse_rotation_error=-1;
};

inline Motion fitMotion(const StereoPoints& points,const Flow& current,const Cal& cal,int minimum=MIN_INLIERS) {
  Motion result;result.points=points;
  std::vector<int> ids;std::vector<cv::Point3d> objects;std::vector<cv::Point2d> pixels;
  for(const auto& [id,p]:points) {
    auto it=current.observations[0].find(id);if(it==current.observations[0].end())continue;
    V4 ray;if(!cal.intrinsics[0].unproject(it->second.translation().cast<double>(),ray)||ray.z()<=.1)continue;
    ids.push_back(id);objects.emplace_back(p.x(),p.y(),p.z());pixels.emplace_back(ray.x()/ray.z(),ray.y()/ray.z());
    result.candidate_ids.insert(id);
  }
  result.candidates=int(ids.size());if(int(ids.size())<minimum)return result;
  cv::Mat rvec,tvec,inliers;cv::setRNGSeed(17);
  const cv::Mat K=cv::Mat::eye(3,3,CV_64F);
  const double normalized_gate=PIXEL_GATE/cal.intrinsics[0].getParam()[0];
  bool ok=cv::solvePnPRansac(objects,pixels,K,cv::noArray(),rvec,tvec,false,1000,float(normalized_gate),.999,inliers,cv::SOLVEPNP_EPNP);
  if(!ok||inliers.rows<minimum)return result;
  std::vector<cv::Point3d> selected_objects;std::vector<cv::Point2d> selected_pixels;
  for(int i=0;i<inliers.rows;++i){int k=inliers.at<int>(i);selected_objects.push_back(objects[k]);selected_pixels.push_back(pixels[k]);}
  cv::solvePnPRefineLM(selected_objects,selected_pixels,K,cv::noArray(),rvec,tvec);
  cv::Mat rotation;cv::Rodrigues(rvec,rotation);Eigen::Matrix3d R;V3 t;
  for(int y=0;y<3;++y){t[y]=tvec.at<double>(y);for(int x=0;x<3;++x)R(y,x)=rotation.at<double>(y,x);}
  if(!R.allFinite()||!t.allFinite())return result;
  result.current_cam_from_previous_cam=Pose(R,t);
  const Pose right_from_left=cal.T_i_c[1].inverse()*cal.T_i_c[0];
  std::vector<double> errors;std::set<std::pair<int,int>> occupied;
  for(int i=0;i<inliers.rows;++i) {
    int id=ids[inliers.at<int>(i)];V3 xyz=result.current_cam_from_previous_cam*points.at(id);V2 projected;
    const V2 observed=current.observations[0].at(id).translation().cast<double>();
    if(xyz.z()<=.1||!cal.intrinsics[0].project(xyz,projected)||(projected-observed).norm()>PIXEL_GATE)continue;
    auto right=current.observations[1].find(id);
    if(right!=current.observations[1].end()) {
      V2 other;V3 q=right_from_left*xyz;
      if(q.z()<=.1||!cal.intrinsics[1].project(q,other)||(other-right->second.translation().cast<double>()).norm()>PIXEL_GATE)continue;
      ++result.second_view_checked;
    }
    result.inliers.insert(id);errors.push_back((projected-observed).norm());
    occupied.emplace(int(observed.x()/160),int(observed.y()/128));
  }
  if(!errors.empty()){std::sort(errors.begin(),errors.end());result.median_pixel_error=errors[errors.size()/2];}
  result.valid=int(result.inliers.size())>=minimum && result.inliers.size()>=.55*ids.size() && occupied.size()>=3;
  return result;
}

inline Motion freshMotion(const Flow& previous,const Flow& current,const Cal& cal) {
  Motion forward=fitMotion(stereoPoints(previous,cal),current,cal);
  if(!forward.valid)return forward;
  const Motion backward=fitMotion(stereoPoints(current,cal),previous,cal);
  // Two independently reconstructed stereo clouds must support compatible motion.
  if(!backward.valid){forward.valid=false;return forward;}
  const Pose cycle=backward.current_cam_from_previous_cam*forward.current_cam_from_previous_cam;
  forward.reverse_translation_error=cycle.translation().norm();
  forward.reverse_rotation_error=cycle.so3().log().norm();
  if(forward.reverse_translation_error>.015||forward.reverse_rotation_error>1.5*M_PI/180)forward.valid=false;
  return forward;
}

inline Motion mapMotion(const Base& base,const Pose& previous_pose,const Flow& current) {
  StereoPoints points;
  const Pose previous_camera_from_world=base.calib.T_i_c[0].inverse()*previous_pose.inverse();
  for(const auto& [identity,landmark]:base.lmdb.getLandmarks()) {
    if(!current.observations[0].count(identity)||landmark.inv_dist<=0)continue;
    V4 direction=basalt::StereographicParam<double>::unproject(landmark.direction);
    const Pose world_from_host=base.getPoseStateWithLin(landmark.host_kf_id.frame_id).getPose()*base.calib.T_i_c[landmark.host_kf_id.cam_id];
    const V3 xyz=previous_camera_from_world*(world_from_host*(direction.head<3>()/landmark.inv_dist));
    if(xyz.allFinite()&&xyz.z()>.1&&xyz.norm()<100)points[int(identity)]=xyz;
  }
  // Six well-distributed, geometrically consistent map points can constrain a pose.
  // This is a geometric inlier test, not accepting six arbitrary optical-flow points.
  return fitMotion(points,current,base.calib,6);
}

inline void validateFreshAgainstMap(Motion& fresh,const Motion& map,const Flow& current,const Cal& cal) {
  if(!map.valid)return;
  fresh.inliers.clear();fresh.candidate_ids.clear();
  const Pose right=cal.T_i_c[1].inverse()*cal.T_i_c[0];
  for(const auto& [id,point]:fresh.points) {
    auto found=current.observations[0].find(id);if(found==current.observations[0].end())continue;
    fresh.candidate_ids.insert(id);
    V3 xyz=map.current_cam_from_previous_cam*point;V2 pixel;
    if(xyz.z()<=.1||!cal.intrinsics[0].project(xyz,pixel)||(pixel-found->second.translation().cast<double>()).norm()>PIXEL_GATE)continue;
    auto second=current.observations[1].find(id);
    if(second!=current.observations[1].end()) {
      V3 q=right*xyz;
      if(q.z()<=.1||!cal.intrinsics[1].project(q,pixel)||(pixel-second->second.translation().cast<double>()).norm()>PIXEL_GATE)continue;
    }
    fresh.inliers.insert(id);
  }
  fresh.candidates=int(fresh.candidate_ids.size());
  fresh.valid=fresh.inliers.size()>=MIN_INLIERS;
}

inline bool projection(const Base& base,int id,int camera,int64_t time,V2& projected) {
  const auto& landmark=base.lmdb.getLandmark(id);
  Pose rel=basalt::computeRelPose<double>(base.getPoseStateWithLin(landmark.host_kf_id.frame_id).getPose(),
      base.calib.T_i_c[landmark.host_kf_id.cam_id],base.getPoseStateWithLin(time).getPose(),base.calib.T_i_c[camera]);
  V4 p=basalt::StereographicParam<double>::unproject(landmark.direction);p[3]=landmark.inv_dist;
  V4 q=rel.matrix()*p;
  return q[3]>0&&q.z()>0&&base.calib.intrinsics[camera].project(q,projected)&&projected.allFinite();
}

inline double poseCost(const Base& base,int64_t time,const Connections& connections,
                       Eigen::Matrix<double,6,6>* H=nullptr,Eigen::Matrix<double,6,1>* b=nullptr) {
  double cost=0;
  if(H)H->setZero();
  if(b)b->setZero();
  for(size_t camera=0;camera<connections.size();++camera)for(int id:connections[camera]) {
    if(!base.lmdb.landmarkExists(id))continue;
    const auto& kp=base.lmdb.getLandmark(id);const basalt::TimeCamId target(time,camera);
    if(!kp.obs.count(target)||kp.host_kf_id.frame_id==time)continue;
    Eigen::Matrix<double,6,6> d_target;
    const auto rel=basalt::computeRelPose<double>(base.getPoseStateWithLin(kp.host_kf_id.frame_id).getPose(),
        base.calib.T_i_c[kp.host_kf_id.cam_id],base.getPoseStateWithLin(time).getPose(),base.calib.T_i_c[camera],nullptr,&d_target);
    Eigen::Matrix4d matrix=rel.matrix();V2 residual;Eigen::Matrix<double,2,6> J;
    const bool valid=std::visit([&](const auto& cam){return basalt::linearizePoint<double>(kp.obs.at(target),kp,matrix,cam,residual,&J);},base.calib.intrinsics[camera].variant);
    if(!valid){cost+=1e6;continue;}
    const double e=residual.norm(),w=e<base.huber_thresh?1.:base.huber_thresh/e;
    const double weight=w/(base.obs_std_dev*base.obs_std_dev);
    cost+=.5*(2-w)*weight*e*e;
    if(H&&b){J*=d_target;H->noalias()+=weight*J.transpose()*J;b->noalias()+=weight*J.transpose()*residual;}
  }
  return cost;
}

inline void robustPoseOnly(Base& base,int64_t time,const Connections& connections) {
  for(int iteration=0;iteration<8;++iteration) {
    Eigen::Matrix<double,6,6> H;Eigen::Matrix<double,6,1> b;
    const double before=poseCost(base,time,connections,&H,&b);
    H.diagonal().array()+=(H.diagonal().array()*1e-5).max(1e-6);
    Eigen::Matrix<double,6,1> increment=-H.ldlt().solve(b);
    if(!increment.allFinite()||increment.norm()<1e-6)break;
    const auto saved=base.frame_poses.at(time);bool accepted=false;
    for(int line=0;line<6;++line) {
      base.frame_poses.at(time)=saved;base.frame_poses.at(time).applyInc(increment);
      if(poseCost(base,time,connections)<before){accepted=true;break;}
      increment*=.5;
    }
    if(!accepted){base.frame_poses.at(time)=saved;break;}
  }
}

inline void addObservation(Base& base,int id,int camera,const Flow& flow) {
  auto it=flow.observations[camera].find(id);if(it==flow.observations[camera].end())return;
  basalt::KeypointObservation<double> observation;observation.kpt_id=id;observation.pos=it->second.translation().cast<double>();
  base.lmdb.addObservation(basalt::TimeCamId(flow.t_ns,camera),observation);
}

inline bool addStereoLandmark(Base& base,int id,const V3& xyz,const Flow& host) {
  if(base.lmdb.landmarkExists(id))return false;
  basalt::Keypoint<double> point;point.host_kf_id=basalt::TimeCamId(host.t_ns,0);
  V4 homogeneous;homogeneous.head<3>()=xyz.normalized();homogeneous[3]=1/xyz.norm();
  point.direction=basalt::StereographicParam<double>::project(homogeneous);point.inv_dist=homogeneous[3];
  base.lmdb.addLandmark(id,point);addObservation(base,id,0,host);addObservation(base,id,1,host);return true;
}

inline int rejectCurrentOutliers(Base& base,const Flow& current,Connections& connections) {
  int removed=0;
  for(size_t camera=0;camera<connections.size();++camera) {
    std::vector<int> keep;
    for(int id:connections[camera]) {
      if(!base.lmdb.landmarkExists(id))continue;
      V2 projected;
      bool good=projection(base,id,int(camera),current.t_ns,projected)&&
        (projected-current.observations[camera].at(id).translation().cast<double>()).norm()<=PIXEL_GATE;
      if(good)keep.push_back(id);
      else{base.lmdb.removeObservations(id,{basalt::TimeCamId(current.t_ns,camera)});++removed;}
    }
    connections[camera]=keep;
  }
  return removed;
}

inline int uniqueSupport(const Connections& connections) {
  std::set<int> ids;for(const auto& view:connections)ids.insert(view.begin(),view.end());return int(ids.size());
}

struct Recorder {
  std::ofstream log;bool continuity=true;bool previous_valid=true;
  Recorder():log("vo_tracking_status.csv") {
    log<<std::setprecision(17);
    log<<"timestamp_ns,tracking_valid,global_continuity_valid,status,old_map_observations,fresh_candidates,fresh_inliers,fresh_valid,added_previous_stereo_points,added_current_stereo_points,rejected_current_observations,retained_unique_points,forced_keyframe,ba_rejected,ba_translation_correction_m,ba_rotation_correction_deg,reverse_translation_error_m,map_pnp_valid,map_pnp_inliers,seed_source\n";
    std::cout<<"FRESH_STEREO_VO_REPAIR_V3: no IMU; robust historical-map PnP before fresh stereo fallback, prompt replenishment and BA consistency guard\n";
  }
};
} // namespace fresh_vo
