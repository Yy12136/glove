// Standalone experimental factory for an offline Basalt executable.
// Original libbasalt.so, default executable, calibration and IMU weights stay unchanged.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <thread>
#include <basalt/optical_flow/frame_to_frame_optical_flow.h>

namespace basalt {
class GeometryGuidedOpticalFlow : public OpticalFlowBase {
  using Matcher = FrameToFrameOpticalFlow<float, Pattern51>;
  using V2 = Eigen::Vector2f;
  using V3 = Eigen::Vector3f;
  using V4 = Eigen::Vector4f;
  using Pose = Eigen::AffineCompact2f;
  using Points = Eigen::aligned_map<KeypointId, Pose>;
  using Pyramid = ManagedImagePyr<uint16_t>;
  using Patch = Eigen::Matrix<float, 81, 1>;
  struct Candidate { V2 xy; float score; };

 public:
  GeometryGuidedOpticalFlow(const VioConfig& cfg, const Calibration<double>& cal)
      : config(cfg), calib(cal.cast<float>()), matcher(cfg, cal) {
    if (cal.intrinsics.size() != 2 || config.optical_flow_pattern != 51)
      throw std::runtime_error("Geometry-guided experiment requires two cameras, pattern51");
    // The composed standard matcher supplies identical temporal-flow methods;
    // its unused queue thread exits immediately.
    matcher.input_queue.push(nullptr);
    input_queue.set_capacity(10);
    patch_coord = matcher.patch_coord;
    Eigen::Matrix4d temp;
    computeEssential(cal.T_i_c[0].inverse() * cal.T_i_c[1], temp);
    essential = temp.cast<float>();
    std::cout << "GEOMETRY_GUIDED_STEREO_V1: calibrated KB4 epipolar-curve patch search; "
              << "range 0.10m..infinity, uniqueness + original FB tolerance + cheirality. "
              << "IMU estimator unchanged." << std::endl;
    worker = std::thread(&GeometryGuidedOpticalFlow::loop, this);
  }
  ~GeometryGuidedOpticalFlow() { worker.join(); }

 private:
  // ZNCC uses a 17x17 support, sampled every two pixels. Reject flat/black
  // patches instead of treating noise/normalization failures as features.
  static bool patch(const Image<const uint16_t>& image, const V2& xy, Patch& data) {
    int n = 0;
    for (int y = -8; y <= 8; y += 2) {
      for (int x = -8; x <= 8; x += 2) {
        V2 p = xy + V2(x,y);
        if (!image.InBounds(p, 2)) return false;
        data[n++] = image.interp<float>(p);
      }
    }
    data.array() -= data.mean();
    const float norm = data.norm();
    if (!std::isfinite(norm) || norm < 2.f * 256.f * std::sqrt(81.f)) return false;
    data /= norm;
    return true;
  }

  // Calibration maps points from camera0 (=physical RGB1) to camera1 (=RGB3).
  // A pixel provides a ray, not a unique target pixel: unknown inverse range
  // is explicitly searched along the distorted-camera epipolar curve.
  bool seed(const Pyramid& left, const Pyramid& right, const V2& xy, V2& result) const {
    V3 ray;
    if (!calib.intrinsics[0].unproject(xy, ray)) return false;
    const Sophus::SE3f target_from_source = calib.T_i_c[1].inverse() * calib.T_i_c[0];
    const V3 rotated = target_from_source.rotationMatrix() * ray.normalized();
    const V3 translation = target_from_source.translation();
    Patch reference;
    if (!patch(left.lvl(0), xy, reference)) return false;
    std::vector<Candidate> candidates;
    candidates.reserve(1500);
    V2 last = V2::Constant(-1e6f);
    for (int i = 0; i <= 400; ++i) {
      const float inverse_range = i * .025f;
      V3 point = rotated + inverse_range * translation;
      V2 center;
      if (point.z() <= 0 || !calib.intrinsics[1].project(point, center)) continue;
      if ((center-last).norm() < .6f && i != 400) continue;
      // Calibration is measured, not exact: allow a narrow +/-2 px corridor.
      V2 next;
      const V3 nearby = point + .025f*translation;
      if (!calib.intrinsics[1].project(nearby, next)) continue;
      V2 tangent = next-center;
      if (tangent.norm() < 1e-6f) continue;
      tangent.normalize();
      const V2 normal(-tangent.y(), tangent.x());
      for (int offset = -2; offset <= 2; ++offset) {
        V2 q = center + float(offset)*normal;
        Patch target;
        if (patch(right.lvl(0), q, target))
          candidates.push_back({q, reference.dot(target)});
      }
      last = center;
    }
    if (candidates.empty()) return false;
    const auto best = std::max_element(candidates.begin(), candidates.end(),
                                      [](const Candidate& a,const Candidate& b){return a.score<b.score;});
    if (best->score < .85f) return false;
    float runner_up = -1.f;
    for (const auto& item : candidates)
      if ((item.xy-best->xy).norm() > 6.f) runner_up=std::max(runner_up,item.score);
    // Do not turn repeated chessboard squares into confident false matches.
    if (best->score-runner_up < .03f) return false;
    result = best->xy;
    return true;
  }

  bool refine(const Pyramid& source, const Pyramid& target, const V2& source_xy, Pose& estimate) const {
    estimate.linear().setIdentity();
    // Seed already accounts for the large stereo displacement. Fine levels
    // avoid losing it again at very coarse, repetitive image levels.
    for (int level = std::min(1,config.optical_flow_levels); level >= 0; --level) {
      const float scale = float(1<<level);
      estimate.translation()/=scale;
      Matcher::PatchT p(source.lvl(level),source_xy/scale);
      const bool valid=p.valid && matcher.trackPointAtLevel(target.lvl(level),p,estimate);
      estimate.translation()*=scale;
      if (!valid) return false;
    }
    return true;
  }

  bool geometry(const V2& a,const V2& b) const {
    V4 pa,pb;
    if (!calib.intrinsics[0].unproject(a,pa) || !calib.intrinsics[1].unproject(b,pb)) return false;
    return std::abs(pa.transpose()*essential*pb) <= config.optical_flow_epipolar_error;
  }

  bool positiveDepth(const V2& a,const V2& b) const {
    V3 ra,rb;
    if (!calib.intrinsics[0].unproject(a,ra) || !calib.intrinsics[1].unproject(b,rb)) return false;
    const Sophus::SE3f t = calib.T_i_c[1].inverse()*calib.T_i_c[0];
    Eigen::Matrix<float,3,2> rays;
    rays.col(0) = t.rotationMatrix()*ra;
    rays.col(1) = -rb;
    const Eigen::Vector2f ranges = rays.colPivHouseholderQr().solve(-t.translation());
    if (!ranges.allFinite() || ranges.minCoeff()<=.1f || ranges.maxCoeff()>100.f) return false;
    // Check the geometrically closest point in both native camera models.
    V2 ab,ba;
    if (!calib.intrinsics[1].project(t*(ranges[0]*ra),ab) ||
        !calib.intrinsics[0].project(t.inverse()*(ranges[1]*rb),ba)) return false;
    return (ab-b).norm()<2.5f && (ba-a).norm()<2.5f;
  }

  bool stereo(const Pyramid& left,const Pyramid& right,const Pose& from,Pose& to) const {
    V2 initial;
    if (!seed(left,right,from.translation(),initial)) return false;
    to.setIdentity();to.translation()=initial;
    if (!refine(left,right,from.translation(),to)) return false;
    if ((to.translation()-initial).norm()>3.f) return false;
    Pose recovered;recovered.setIdentity();recovered.translation()=from.translation();
    if (!refine(right,left,to.translation(),recovered)) return false;
    if ((recovered.translation()-from.translation()).squaredNorm()>=config.optical_flow_max_recovered_dist2) return false;
    Patch a,b;
    if (!patch(left.lvl(0),from.translation(),a) || !patch(right.lvl(0),to.translation(),b) || a.dot(b)<.85f) return false;
    to.linear()=from.linear()*to.linear();
    return geometry(from.translation(),to.translation()) && positiveDepth(from.translation(),to.translation());
  }

  void loop() {
    while (true) {
      OpticalFlowInput::Ptr input;input_queue.pop(input);
      if (!input) {if(output_queue) output_queue->push(nullptr);break;}
      if (input->img_data.size()!=2 || !input->img_data[0].img || !input->img_data[1].img)
        throw std::runtime_error("Missing stereo input");
      auto next_pyr=std::make_shared<std::array<Pyramid,2>>();
      for(int cam=0;cam<2;++cam) next_pyr->at(cam).setFromImage(*input->img_data[cam].img,config.optical_flow_levels);
      auto result=std::make_shared<OpticalFlowResult>();
      result->t_ns=input->t_ns;result->input_images=input;result->observations.resize(2);
      if(previous)
        for(int cam=0;cam<2;++cam)
          matcher.trackPoints(pyramid->at(cam),next_pyr->at(cam),previous->observations[cam],result->observations[cam]);
      Eigen::aligned_vector<Eigen::Vector2d> existing;
      for(const auto& p:result->observations[0]) existing.emplace_back(p.second.translation().cast<double>());
      KeypointsData keypoints;
      detectKeypoints(next_pyr->at(0).lvl(0),keypoints,config.optical_flow_detection_grid_size,1,existing);
      std::vector<KeypointId> newly_added;
      for(const auto& xy:keypoints.corners) {
        Pose p;p.setIdentity();p.translation()=xy.cast<float>();
        result->observations[0][next_id]=p;newly_added.push_back(next_id++);
      }
      // Reacquire missing stereo counterparts every third frame as well as
      // matching new left features. IDs/coordinates remain real observations.
      std::vector<KeypointId> candidates;
      for(const auto& p:result->observations[0])
        if (!result->observations[1].count(p.first) &&
            (frame%3==0 || std::binary_search(newly_added.begin(),newly_added.end(),p.first))) candidates.push_back(p.first);
      std::vector<Pose> outputs(candidates.size());std::vector<uint8_t> valid(candidates.size(),0);
      tbb::parallel_for(tbb::blocked_range<size_t>(0,candidates.size()),[&](const tbb::blocked_range<size_t>& r){
        for(size_t i=r.begin();i<r.end();++i)
          valid[i]=stereo(next_pyr->at(0),next_pyr->at(1),result->observations[0].at(candidates[i]),outputs[i]);
      });
      for(size_t i=0;i<candidates.size();++i) if(valid[i]) result->observations[1][candidates[i]]=outputs[i];
      for(auto it=result->observations[1].begin();it!=result->observations[1].end();) {
        auto left=result->observations[0].find(it->first);
        if(left!=result->observations[0].end() && !geometry(left->second.translation(),it->second.translation()))
          it=result->observations[1].erase(it);
        else ++it;
      }
      previous=result;pyramid=next_pyr;
      if(output_queue && frame%config.optical_flow_skip_frames==0) output_queue->push(result);
      ++frame;
    }
  }
  VioConfig config;
  Calibration<float> calib;
  Matcher matcher;
  Eigen::Matrix4f essential;
  std::thread worker;
  OpticalFlowResult::Ptr previous;
  std::shared_ptr<std::array<Pyramid,2>> pyramid;
  KeypointId next_id=0;
  size_t frame=0;
};

// This definition is linked only into the experimental executable. The
// ordinary library/executable and default config are not replaced.
OpticalFlowBase::Ptr OpticalFlowFactory::getOpticalFlow(const VioConfig& config,
                                                      const Calibration<double>& calibration) {
  if(config.optical_flow_type=="geometry_guided_stereo" && config.optical_flow_pattern==51)
    return OpticalFlowBase::Ptr(new GeometryGuidedOpticalFlow(config,calibration));
  if(config.optical_flow_type=="frame_to_frame" && config.optical_flow_pattern==51)
    return OpticalFlowBase::Ptr(new FrameToFrameOpticalFlow<float,Pattern51>(config,calibration));
  throw std::runtime_error("Experimental engine supports geometry_guided_stereo or frame_to_frame / pattern51 only");
}
} // namespace basalt
