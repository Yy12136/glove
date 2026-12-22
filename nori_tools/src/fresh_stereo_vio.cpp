/**
BSD 3-Clause License

This file is part of the Basalt project.
https://gitlab.com/VladyslavUsenko/basalt.git

Copyright (c) 2019, Vladyslav Usenko and Nikolaus Demmel.
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

* Redistributions of source code must retain the above copyright notice, this
  list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright notice,
  this list of conditions and the following disclaimer in the documentation
  and/or other materials provided with the distribution.

* Neither the name of the copyright holder nor the names of its
  contributors may be used to endorse or promote products derived from
  this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#include <basalt/vi_estimator/sqrt_keypoint_vio.h>
#include "fresh_stereo_vio_helpers.hpp"

namespace basalt {
template <>
bool SqrtKeypointVioEstimator<double>::measure(
    const OpticalFlowResult::Ptr& opt_flow_meas,
    const IntegratedImuMeasurement<double>::Ptr& meas) {
  stats_sums_.add("frame_id", opt_flow_meas->t_ns).format("none");
  Timer t_total;
  static fresh_vio::Recorder recorder;
  const int64_t previous_time=last_state_t_ns;
  const SE3 previous_pose=frame_states.at(previous_time).getState().T_w_i;
  OpticalFlowResult::Ptr previous;
  if(meas&&prev_opt_flow_res.count(previous_time))previous=prev_opt_flow_res.at(previous_time);
  fresh_vo::Base& base=static_cast<fresh_vo::Base&>(*this);

  if (meas.get()) {
    BASALT_ASSERT(frame_states[last_state_t_ns].getState().t_ns ==
                  meas->get_start_t_ns());
    BASALT_ASSERT(opt_flow_meas->t_ns ==
                  meas->get_dt_ns() + meas->get_start_t_ns());
    BASALT_ASSERT(meas->get_dt_ns() > 0);

    PoseVelBiasState<Scalar> next_state =
        frame_states.at(last_state_t_ns).getState();

    meas->predictState(frame_states.at(last_state_t_ns).getState(), g,
                       next_state);

    last_state_t_ns = opt_flow_meas->t_ns;
    next_state.t_ns = opt_flow_meas->t_ns;

    frame_states[last_state_t_ns] = PoseVelBiasStateWithLin<Scalar>(next_state);

    imu_meas[meas->get_start_t_ns()] = *meas;
  }

  const SE3 predicted_pose=frame_states.at(last_state_t_ns).getState().T_w_i;

  // save results
  prev_opt_flow_res[opt_flow_meas->t_ns] = opt_flow_meas;

  // Make new residual for existing keypoints
  int connected0 = 0;
  std::map<int64_t, int> num_points_connected;
  std::unordered_set<int> unconnected_obs0;
  for (size_t i = 0; i < opt_flow_meas->observations.size(); i++) {
    TimeCamId tcid_target(opt_flow_meas->t_ns, i);

    for (const auto& kv_obs : opt_flow_meas->observations[i]) {
      int kpt_id = kv_obs.first;

      if (lmdb.landmarkExists(kpt_id)) {
        const TimeCamId& tcid_host = lmdb.getLandmark(kpt_id).host_kf_id;

        KeypointObservation<Scalar> kobs;
        kobs.kpt_id = kpt_id;
        kobs.pos = kv_obs.second.translation().cast<Scalar>();

        lmdb.addObservation(tcid_target, kobs);
        // obs[tcid_host][tcid_target].push_back(kobs);

        if (num_points_connected.count(tcid_host.frame_id) == 0) {
          num_points_connected[tcid_host.frame_id] = 0;
        }
        num_points_connected[tcid_host.frame_id]++;

        if (i == 0) connected0++;
      } else {
        if (i == 0) {
          unconnected_obs0.emplace(kpt_id);
        }
      }
    }
  }

  const int old_left=connected0;
  int old_total=0;
  for(const auto& entry:num_points_connected)old_total+=entry.second;
  const bool weak_map=old_total<fresh_vo::LOW_MAP_OBSERVATIONS||
      old_left<.3*double(opt_flow_meas->observations[0].size());
  fresh_vo::Motion fresh;
  fresh_vio::Agreement agreement;
  int added_previous=0;
  // Basalt's first marginalization assumes only the initial keyframe exists.
  // Do not promote intermediate states during its five-frame initialization.
  if(previous&&weak_map&&opt_started) {
    fresh=fresh_vo::freshMotion(*previous,*opt_flow_meas,calib);
    if(fresh.valid) {
      const SE3 inertial_motion=calib.T_i_c[0].inverse()*predicted_pose.inverse()*previous_pose*calib.T_i_c[0];
      agreement=fresh_vio::checkMotion(inertial_motion,fresh.current_cam_from_previous_cam);
    }
    if(fresh.valid&&agreement.accepted) {
      for(int id:fresh.inliers) {
        if(!fresh_vo::addStereoLandmark(base,id,fresh.points.at(id),*previous))continue;
        ++added_previous;
        for(int camera=0;camera<2;++camera) {
          if(!opt_flow_meas->observations[camera].count(id))continue;
          fresh_vo::addObservation(base,id,camera,*opt_flow_meas);
          ++num_points_connected[previous_time];
          if(camera==0){++connected0;unconnected_obs0.erase(id);}
        }
      }
      if(added_previous) {
        // Host state already exists. Keep its pose after velocity/bias marginalization.
        kf_ids.insert(previous_time);
        num_points_kf[previous_time]=std::max(1,num_points_kf[previous_time]+added_previous);
      }
    }
  }
  const bool forced_keyframe=added_previous>0;
  if(forced_keyframe)take_kf=true;

  if (Scalar(connected0) / std::max<size_t>(1,connected0 + unconnected_obs0.size()) <
          Scalar(config.vio_new_kf_keypoints_thresh) &&
      frames_after_kf > config.vio_min_frames_after_kf)
    take_kf = true;

  if (config.vio_debug) {
    std::cout << "connected0 " << connected0 << " unconnected0 "
              << unconnected_obs0.size() << std::endl;
  }

  if (take_kf) {
    // Triangulate new points from one of the observations (with sufficient
    // baseline) and make keyframe for camera 0
    take_kf = false;
    frames_after_kf = 0;
    kf_ids.emplace(last_state_t_ns);

    TimeCamId tcidl(opt_flow_meas->t_ns, 0);

    int num_points_added = 0;
    for (int lm_id : unconnected_obs0) {
      // Find all observations
      std::map<TimeCamId, KeypointObservation<Scalar>> kp_obs;

      for (const auto& kv : prev_opt_flow_res) {
        for (size_t k = 0; k < kv.second->observations.size(); k++) {
          auto it = kv.second->observations[k].find(lm_id);
          if (it != kv.second->observations[k].end()) {
            TimeCamId tcido(kv.first, k);

            KeypointObservation<Scalar> kobs;
            kobs.kpt_id = lm_id;
            kobs.pos = it->second.translation().template cast<Scalar>();

            // obs[tcidl][tcido].push_back(kobs);
            kp_obs[tcido] = kobs;
          }
        }
      }

      // triangulate
      bool valid_kp = false;
      const Scalar min_triang_distance2 =
          Scalar(config.vio_min_triangulation_dist *
                 config.vio_min_triangulation_dist);
      for (const auto& kv_obs : kp_obs) {
        if (valid_kp) break;
        TimeCamId tcido = kv_obs.first;

        const Vec2 p0 = opt_flow_meas->observations.at(0)
                            .at(lm_id)
                            .translation()
                            .cast<Scalar>();
        const Vec2 p1 = prev_opt_flow_res[tcido.frame_id]
                            ->observations[tcido.cam_id]
                            .at(lm_id)
                            .translation()
                            .template cast<Scalar>();

        Vec4 p0_3d, p1_3d;
        bool valid1 = calib.intrinsics[0].unproject(p0, p0_3d);
        bool valid2 = calib.intrinsics[tcido.cam_id].unproject(p1, p1_3d);
        if (!valid1 || !valid2) continue;

        SE3 T_i0_i1 = getPoseStateWithLin(tcidl.frame_id).getPose().inverse() *
                      getPoseStateWithLin(tcido.frame_id).getPose();
        SE3 T_0_1 =
            calib.T_i_c[0].inverse() * T_i0_i1 * calib.T_i_c[tcido.cam_id];

        if (T_0_1.translation().squaredNorm() < min_triang_distance2) continue;

        Vec4 p0_triangulated = triangulate(p0_3d.template head<3>(),
                                           p1_3d.template head<3>(), T_0_1);

        if (p0_triangulated.array().isFinite().all() &&
            p0_triangulated[3] > 0 && p0_triangulated[3] < 3.0) {
          Keypoint<Scalar> kpt_pos;
          kpt_pos.host_kf_id = tcidl;
          kpt_pos.direction =
              StereographicParam<Scalar>::project(p0_triangulated);
          kpt_pos.inv_dist = p0_triangulated[3];
          lmdb.addLandmark(lm_id, kpt_pos);

          num_points_added++;
          valid_kp = true;
        }
      }

      if (valid_kp) {
        for (const auto& kv_obs : kp_obs) {
          lmdb.addObservation(kv_obs.first, kv_obs.second);
        }
      }
    }

    num_points_kf[opt_flow_meas->t_ns] = num_points_added;
  } else {
    frames_after_kf++;
  }

  std::unordered_set<KeypointId> lost_landmaks;
  if (config.vio_marg_lost_landmarks) {
    for (const auto& kv : lmdb.getLandmarks()) {
      bool connected = false;
      for (size_t i = 0; i < opt_flow_meas->observations.size(); i++) {
        if (opt_flow_meas->observations[i].count(kv.first) > 0)
          connected = true;
      }
      if (!connected) {
        lost_landmaks.emplace(kv.first);
      }
    }
  }

  // Do not substitute a pure-VO pose for the inertial state. Position, rotation,
  // velocity, biases, visual points, and the IMU factors remain jointly optimized.
  optimize();
  const int before_filter=int(lmdb.numObservations());
  if(opt_started)base.filterOutliers(fresh_vo::PIXEL_GATE,2);
  int rejected=before_filter-int(lmdb.numObservations());
  if(rejected>0) {
    optimize();
    const int before_second_filter=int(lmdb.numObservations());
    base.filterOutliers(fresh_vo::PIXEL_GATE,2);
    rejected+=before_second_filter-int(lmdb.numObservations());
  }
  num_points_connected.clear();lost_landmaks.clear();
  std::set<int> temporal_support,all_support;
  for(const auto& [id,point]:lmdb.getLandmarks()) {
    bool seen=false;
    for(int camera=0;camera<2;++camera)if(point.obs.count(TimeCamId(last_state_t_ns,camera))) {
      seen=true;++num_points_connected[point.host_kf_id.frame_id];all_support.insert(int(id));
      if(point.host_kf_id.frame_id!=last_state_t_ns)temporal_support.insert(int(id));
    }
    if(!seen&&config.vio_marg_lost_landmarks)lost_landmaks.insert(id);
  }
  const bool vision_supported=temporal_support.size()>=fresh_vo::MIN_INLIERS;
  const bool initialized_optimizer=opt_started;
  marginalize(num_points_connected,lost_landmaks);

  const auto& final_state=frame_states.at(last_state_t_ns).getState();
  const SE3 prediction_change=predicted_pose.inverse()*final_state.T_w_i;
  const char* status=!initialized_optimizer?"INITIALIZING":
      (!vision_supported?"IMU_DOMINANT_WEAK_VISION":
       (added_previous?"TRACKED_VIO_FRESH_STEREO":"TRACKED_VIO"));
  recorder.log<<last_state_t_ns<<','<<int(bool(meas))<<','<<int(vision_supported)<<','<<status<<','
      <<old_total<<','<<old_left<<','<<fresh.candidates<<','<<fresh.inliers.size()<<','<<int(fresh.valid)<<','
      <<int(agreement.accepted)<<','<<added_previous<<','<<int(forced_keyframe)<<','<<rejected<<','
      <<temporal_support.size()<<','<<all_support.size()<<','<<agreement.translation_m<<','<<agreement.rotation_deg<<','
      <<prediction_change.translation().norm()<<','<<prediction_change.so3().log().norm()*180/M_PI<<','
      <<final_state.vel_w_i.norm()<<','<<final_state.bias_gyro.norm()<<','<<final_state.bias_accel.norm()<<'\n';
  recorder.log.flush();

  if (out_state_queue) {
    PoseVelBiasStateWithLin p = frame_states.at(last_state_t_ns);

    typename PoseVelBiasState<double>::Ptr data(
        new PoseVelBiasState<double>(p.getState().template cast<double>()));

    out_state_queue->push(data);
  }

  if (out_vis_queue) {
    VioVisualizationData::Ptr data(new VioVisualizationData);

    data->t_ns = last_state_t_ns;

    for (const auto& kv : frame_states) {
      data->states.emplace_back(
          kv.second.getState().T_w_i.template cast<double>());
    }

    for (const auto& kv : frame_poses) {
      data->frames.emplace_back(kv.second.getPose().template cast<double>());
    }

    get_current_points(data->points, data->point_ids);

    data->projections.resize(opt_flow_meas->observations.size());
    computeProjections(data->projections, last_state_t_ns);

    data->opt_flow_res = prev_opt_flow_res[last_state_t_ns];

    out_vis_queue->push(data);
  }

  last_processed_t_ns = last_state_t_ns;

  stats_sums_.add("measure", t_total.elapsed()).format("ms");

  return true;
}
} // namespace basalt
