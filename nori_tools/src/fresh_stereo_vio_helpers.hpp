#pragma once
#include "fresh_stereo_vo_helpers.hpp"
#include <cmath>

namespace fresh_vio {
// Admission checks for NEW visual landmarks only. These are conservative,
// provisional engineering thresholds, not replacements for IMU covariance.
constexpr double ADMISSION_TRANSLATION_M=.05;
constexpr double ADMISSION_ROTATION_RAD=5*M_PI/180;
struct Agreement {
  bool accepted=false;
  double translation_m=-1,rotation_deg=-1;
};
inline Agreement checkMotion(const fresh_vo::Pose& inertial,const fresh_vo::Pose& visual) {
  Agreement a;
  if(!inertial.matrix().allFinite()||!visual.matrix().allFinite())return a;
  const auto difference=inertial.inverse()*visual;
  a.translation_m=difference.translation().norm();
  a.rotation_deg=difference.so3().log().norm()*180/M_PI;
  a.accepted=a.translation_m<=ADMISSION_TRANSLATION_M&&a.rotation_deg<=ADMISSION_ROTATION_RAD*180/M_PI;
  return a;
}
struct Recorder {
  std::ofstream log;
  Recorder():log("vio_tracking_status.csv") {
    log<<std::setprecision(17);
    log<<"timestamp_ns,imu_prediction_active,vision_supported,status,old_map_observations,old_left_observations,fresh_candidates,fresh_inliers,fresh_geometry_valid,fresh_imu_agreement,added_previous_stereo_points,forced_keyframe,rejected_observations,temporal_visual_support,all_visual_support,imu_visual_translation_difference_m,imu_visual_rotation_difference_deg,optimized_prediction_correction_m,optimized_prediction_correction_deg,velocity_norm_m_s,gyro_bias_norm,accel_bias_norm\n";
    std::cout<<"FRESH_STEREO_VIO_V3: original IMU preintegration, covariance, velocity and bias optimization; prompt new-stereo landmark admission after initialization with inertial consistency; full-state-aware keyframe selection; no output trajectory blending\n";
  }
};
} // namespace fresh_vio
