/*
 * Software License Agreement (BSD License)
 *
 * Copyright (c) 2017, Poznan University of Technology
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *     * Redistributions of source code must retain the above copyright
 *       notice, this list of conditions and the following disclaimer.
 *     * Redistributions in binary form must reproduce the above copyright
 *       notice, this list of conditions and the following disclaimer in the
 *       documentation and/or other materials provided with the distribution.
 *     * Neither the name of the Poznan University of Technology nor the names
 *       of its contributors may be used to endorse or promote products
 *       derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

/*
 * Author: Mateusz Przybyla
 */

#pragma once

#include <obstacle_detector/Obstacles.h>
#include "obstacle_detector/utilities/kalman.h"
#include <queue>
#include <utility>

using namespace std;

namespace obstacle_detector
{

class TrackedObstacle {
public:
  double NormalisePI(double d){
      double offset = 1e-3*0.25/2;
      //Transforms the value into +/-pi range

      while (d > M_PI) d -= 2*M_PI;
      while (d < -M_PI) d += 2*M_PI;

      if (d>=-offset && d<=offset) return 0.0;
      else if (d>=M_PI-offset && d<=M_PI+offset) return M_PI;
      else if (d>=-(M_PI+offset) && d<=-(M_PI-offset)) return -M_PI;
      else if (d>=M_PI_2-offset && d<=M_PI_2+offset) return M_PI_2;
      else if (d>=-(M_PI_2+offset) && d<=-(M_PI_2-offset)) return -M_PI_2;

      return d;
  }

  TrackedObstacle(const CircleObstacle& obstacle, double last_times) : obstacle_(obstacle), kf_x_(0, 1, 2), kf_y_(0, 1, 2), kf_r_(0, 1, 2) {
    fade_counter_ = s_fade_counter_size_;
    last_timestamp = last_times;
    timestamps_queue = new deque<double>;
    theta_queue = new deque<double>;
    angular_queue = new deque<double>;
    theta_queue->push_back(NormalisePI(atan2(obstacle.velocity.y, obstacle.velocity.x)));
    timestamps_queue->push_back(last_timestamp);
    initKF();
  }

  TrackedObstacle & operator= ( const TrackedObstacle & other){
    obstacle_ = other.getObstacle();
    kf_x_ = other.kf_x_; 
    kf_y_ = other.kf_y_;
    kf_r_ = other.kf_r_;
    theta_queue = new deque<double>(*other.theta_queue);
    timestamps_queue = new deque<double>(*other.timestamps_queue);
    angular_queue = new deque<double>(*other.angular_queue);
    this->last_timestamp = other.last_timestamp;
    this->s_fade_counter_size_ = other.s_fade_counter_size_;
    this->s_measurement_variance_ = other.s_measurement_variance_;
    this->s_process_rate_variance_ = other.s_process_rate_variance_;
    this->s_process_variance_ = other.s_process_variance_;
    this->s_sampling_time_ = other.s_sampling_time_;
    // delete theta_queue;
    // delete timestamps_queue;
  }

  double median_queue(deque<double>* q){
    deque<double> aux = *q;
    size_t size = aux.size();
    if (size == 0){
      return 0; 
    }
    else{
      sort(aux.begin(), aux.end());
      if (size % 2 == 0){
        return (aux[size / 2 - 1] + aux[size / 2]) / 2;
      }
      else {
        return aux[size / 2];
      }
    }
  }

  void predictState() {
    kf_x_.predictState();
    kf_y_.predictState();
    kf_r_.predictState();

    obstacle_.center.x = kf_x_.q_pred(0);
    obstacle_.center.y = kf_y_.q_pred(0);

    obstacle_.velocity.x = kf_x_.q_pred(1);
    obstacle_.velocity.y = kf_y_.q_pred(1);

    obstacle_.linear_vel =  sqrt(obstacle_.velocity.x*obstacle_.velocity.x + obstacle_.velocity.y*obstacle_.velocity.y); // /2;

    obstacle_.radius = kf_r_.q_pred(0);

    fade_counter_--;
  }

  void correctState(const CircleObstacle& new_obstacle, double timestamp) {
    if (timestamp<=last_timestamp)
      timestamp += 0.01;
    // setSamplingTime(timestamp - last_timestamp);
    last_timestamp = timestamp;
    kf_x_.y(0) = new_obstacle.center.x;
    kf_y_.y(0) = new_obstacle.center.y;
    kf_r_.y(0) = new_obstacle.radius;

    kf_x_.correctState();
    kf_y_.correctState();
    kf_r_.correctState();

    obstacle_.center.x = kf_x_.q_est(0);
    obstacle_.center.y = kf_y_.q_est(0);

    obstacle_.velocity.x = kf_x_.q_est(1);
    obstacle_.velocity.y = kf_y_.q_est(1);

    obstacle_.linear_vel =  sqrt(obstacle_.velocity.x*obstacle_.velocity.x + obstacle_.velocity.y*obstacle_.velocity.y); // /2;
    obstacle_.theta = NormalisePI(atan2(obstacle_.velocity.y, obstacle_.velocity.x)); 

    obstacle_.radius = kf_r_.q_est(0);

	timestamps_queue->push_back(timestamp);
        theta_queue->push_back(obstacle_.theta);
        double time = timestamps_queue->back() - timestamps_queue->front();
        double theta_aux = theta_queue->front();
        angular_queue->push_back(NormalisePI((obstacle_.theta - theta_aux))/time);
        if (theta_aux == 0 && (abs(obstacle_.theta - theta_aux) > 0.1 || obstacle_.theta == 0)){
          obstacle_.angular_vel = 0;
        }
        else{
          double candidate = NormalisePI((obstacle_.theta - theta_aux))/time;
          candidate = min(max(candidate, -1.5), 1.5);
          angular_queue->push_back(candidate);          
          obstacle_.angular_vel = median_queue(angular_queue);
          // obstacle_.angular_vel = NormalisePI((obstacle_.theta - theta_aux))/time;
          if (angular_queue->size()>N_QUEUE){
            angular_queue->pop_front();
          }
        }  
        if (timestamps_queue->size()>N_QUEUE){
          timestamps_queue->pop_front();
          theta_queue->pop_front();
        }
        // if (abs(obstacle_.angular_vel) > 3){
        //   printf("Median W queue: %f. Theta: %f, theta_aux: %f, normalised: %f, time: %f\n", obstacle_.angular_vel, obstacle_.theta, theta_aux, NormalisePI((obstacle_.theta - theta_aux)), time);
        // }
    fade_counter_ = s_fade_counter_size_;
  }

  void updateState() {
    kf_x_.predictState();
    kf_y_.predictState();
    kf_r_.predictState();

    kf_x_.correctState();
    kf_y_.correctState();
    kf_r_.correctState();

    obstacle_.center.x = kf_x_.q_est(0);
    obstacle_.center.y = kf_y_.q_est(0);

    obstacle_.velocity.x = kf_x_.q_est(1);
    obstacle_.velocity.y = kf_y_.q_est(1);

    obstacle_.radius = kf_r_.q_est(0);

    fade_counter_--;
  }

  void updateStaticTimesteps(){
    if (obstacle_.linear_vel <= 0.05){
      obstacle_.timesteps_static++;
    }
    else{
      obstacle_.timesteps_static = 0;
    }
  }

  static void setSamplingTime(double tp) {
    s_sampling_time_ = tp;
  }

  static void setCounterSize(int size) {
    s_fade_counter_size_ = size;
  }

  static void setCovariances(double process_var, double process_rate_var, double measurement_var) {
    s_process_variance_ = process_var;
    s_process_rate_variance_ = process_rate_var;
    s_measurement_variance_ = measurement_var;
  }

  bool hasFaded() const { return ((fade_counter_ <= 0) ? true : false); }
  const CircleObstacle& getObstacle() const { return obstacle_; }
  const KalmanFilter& getKFx() const { return kf_x_; }
  const KalmanFilter& getKFy() const { return kf_y_; }
  const KalmanFilter& getKFr() const { return kf_r_; }

private:
  void initKF() {
    kf_x_.A(0, 1) = s_sampling_time_;
    kf_y_.A(0, 1) = s_sampling_time_;
    kf_r_.A(0, 1) = s_sampling_time_;

    kf_x_.C(0, 0) = 1.0;
    kf_y_.C(0, 0) = 1.0;
    kf_r_.C(0, 0) = 1.0;

    kf_x_.R(0, 0) = s_measurement_variance_;
    kf_y_.R(0, 0) = s_measurement_variance_;
    kf_r_.R(0, 0) = s_measurement_variance_;

    kf_x_.Q(0, 0) = s_process_variance_;
    kf_r_.Q(0, 0) = s_process_variance_;
    kf_y_.Q(0, 0) = s_process_variance_;

    kf_x_.Q(1, 1) = s_process_rate_variance_;
    kf_y_.Q(1, 1) = s_process_rate_variance_;
    kf_r_.Q(1, 1) = s_process_rate_variance_;

    kf_x_.q_pred(0) = obstacle_.center.x;
    kf_r_.q_pred(0) = obstacle_.radius;
    kf_y_.q_pred(0) = obstacle_.center.y;

    kf_x_.q_pred(1) = obstacle_.velocity.x;
    kf_y_.q_pred(1) = obstacle_.velocity.y;

    kf_x_.q_est(0) = obstacle_.center.x;
    kf_r_.q_est(0) = obstacle_.radius;
    kf_y_.q_est(0) = obstacle_.center.y;

    kf_x_.q_est(1) = obstacle_.velocity.x;
    kf_y_.q_est(1) = obstacle_.velocity.y;
  }

  CircleObstacle obstacle_;

  KalmanFilter kf_x_;
  KalmanFilter kf_y_;
  KalmanFilter kf_r_;

  double last_timestamp;
  deque<double>* timestamps_queue;
  deque<double>* theta_queue;
  deque<double>* angular_queue;
  const int N_QUEUE = 15;

  int fade_counter_;

  // Common variables
  static int s_fade_counter_size_;
  static double s_sampling_time_;
  static double s_process_variance_;
  static double s_process_rate_variance_;
  static double s_measurement_variance_;
};

}
