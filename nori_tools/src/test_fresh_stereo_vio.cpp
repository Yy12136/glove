#include <basalt/vi_estimator/sqrt_keypoint_vo.h>
#include <basalt/serialization/headers_serialization.h>
#include "fresh_stereo_vio_helpers.hpp"
#include <cassert>

int main(int argc,char** argv) {
  if(argc!=2)return 2;
  fresh_vo::Cal cal;
  {std::ifstream stream(argv[1]);cereal::JSONInputArchive archive(stream);archive(cal);}
  fresh_vo::Flow previous,current;previous.observations.resize(2);current.observations.resize(2);
  previous.t_ns=1000000000;current.t_ns=1033333333;
  fresh_vo::Pose relative(Sophus::SO3d::exp(fresh_vo::V3(.012,-.025,.006)),fresh_vo::V3(.009,-.006,.004));
  const auto right=cal.T_i_c[1].inverse()*cal.T_i_c[0];int id=0;
  for(int y=-4;y<=4;++y)for(int x=-5;x<=5;++x) {
    fresh_vo::V3 point(x*.19,y*.17,1.3+.13*((x+5+3*(y+4))%7));
    fresh_vo::V3 points[4]={point,right*point,relative*point,right*(relative*point)};
    for(int k=0;k<4;++k) {
      fresh_vo::V2 pixel;assert(cal.intrinsics[k%2].project(points[k],pixel));
      Eigen::AffineCompact2f observation;observation.setIdentity();observation.translation()=pixel.cast<float>();
      (k<2?previous:current).observations[k%2][id]=observation;
    }
    ++id;
  }
  auto result=fresh_vo::freshMotion(previous,current,cal);
  const auto error=result.current_cam_from_previous_cam.inverse()*relative;
  std::cout<<"synthetic known-motion: valid="<<result.valid<<" points="<<result.inliers.size()<<" translation_error="<<error.translation().norm()<<" rotation_error="<<error.so3().log().norm()<<'\n';
  assert(result.valid&&error.translation().norm()<1e-4&&error.so3().log().norm()<1e-4);
  fresh_vo::Base base;base.calib=cal;base.obs_std_dev=.5;base.huber_thresh=1.;
  base.frame_poses[previous.t_ns]=basalt::PoseStateWithLin<double>(previous.t_ns,fresh_vo::Pose());
  for(const auto& [key,point]:fresh_vo::stereoPoints(previous,cal))fresh_vo::addStereoLandmark(base,key,point,previous);
  const auto mapped=fresh_vo::mapMotion(base,fresh_vo::Pose(),current);
  assert(mapped.valid&&(mapped.current_cam_from_previous_cam.inverse()*relative).translation().norm()<1e-4);
  const auto truth=cal.T_i_c[0]*relative.inverse()*cal.T_i_c[0].inverse();
  auto initial=truth;initial.translation()+=fresh_vo::V3(.02,-.01,.005);
  base.frame_poses[current.t_ns]=basalt::PoseStateWithLin<double>(current.t_ns,initial);
  auto noisy=current;
  for(int cam=0;cam<2;++cam)for(auto& [key,observation]:noisy.observations[cam])if(key<10)observation.translation().x()+=40;
  fresh_vo::Connections connections(2);
  for(int cam=0;cam<2;++cam)for(const auto& [key,observation]:noisy.observations[cam]) {
    (void)observation;fresh_vo::addObservation(base,int(key),cam,noisy);connections[cam].push_back(int(key));
  }
  fresh_vo::robustPoseOnly(base,current.t_ns,connections);
  const double robust_error=(base.frame_poses.at(current.t_ns).getPose().translation()-truth.translation()).norm();
  std::cout<<"robust pose with 10% large outliers: translation_error="<<robust_error<<'\n';
  assert(robust_error<.01);
  fresh_vo::Flow empty;empty.observations.resize(2);
  assert(!fresh_vo::freshMotion(previous,empty,cal).valid);
  auto sparse=current;
  for(int cam=0;cam<2;++cam)for(auto it=sparse.observations[cam].begin();it!=sparse.observations[cam].end();)
    if(it->first>=5)it=sparse.observations[cam].erase(it);else ++it;
  assert(!fresh_vo::freshMotion(previous,sparse,cal).valid);
  // Correspondence identities, not just individual stereo geometry, must agree.
  auto corrupted=current;
  for(int cam=0;cam<2;++cam)for(auto& [key,obs]:corrupted.observations[cam])obs=current.observations[cam].at((key*37+19)%id);
  assert(!fresh_vo::freshMotion(previous,corrupted,cal).valid);
  assert(fresh_vio::checkMotion(relative,relative).accepted);
  auto near=relative;near.translation().x()+=.01;
  assert(fresh_vio::checkMotion(relative,near).accepted);
  auto wrong_translation=relative;wrong_translation.translation().x()+=.06;
  assert(!fresh_vio::checkMotion(relative,wrong_translation).accepted);
  const auto wrong_rotation=relative*fresh_vo::Pose(Sophus::SO3d::exp(fresh_vo::V3(0,0,6*M_PI/180)),fresh_vo::V3::Zero());
  assert(!fresh_vio::checkMotion(relative,wrong_rotation).accepted);
  // The same landmarks must work with full VIO states, not just pose-only states.
  fresh_vo::Base inertial_base;inertial_base.calib=cal;
  basalt::PoseVelBiasState<double> previous_state(previous.t_ns,fresh_vo::Pose(),fresh_vo::V3(.1,0,0),fresh_vo::V3::Zero(),fresh_vo::V3::Zero());
  inertial_base.frame_states[previous.t_ns]=basalt::PoseVelBiasStateWithLin<double>(previous_state);
  for(const auto& [key,point]:fresh_vo::stereoPoints(previous,cal))fresh_vo::addStereoLandmark(inertial_base,key,point,previous);
  const auto inertial_map=fresh_vo::mapMotion(inertial_base,fresh_vo::Pose(),current);
  assert(inertial_map.valid&&(inertial_map.current_cam_from_previous_cam.inverse()*relative).translation().norm()<1e-4);
  std::cout<<"PASS: stereo geometry, outlier robustness, sparse/corrupt rejection, inertial admission gates, full VIO-state landmark access\n";
}
