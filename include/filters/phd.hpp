#ifndef PHD_INCLUDE_GM_PHD_HPP_
#define PHD_INCLUDE_GM_PHD_HPP_

#include <algorithm>
#include <cmath>
#include <execution>
#include <mutex>
#include <numbers>
#include <numeric>
#include <random>
#include <ranges>
#include <tuple>
#include <vector>

#include "calibrated_object.hpp"
#include "helpers.hpp"
#include "hypothesis.hpp"

namespace mot {
/**
 * @brief Probability Hypothesis Density (Phd) filter for multi-object tracking.
 * The Phd filter is a recursive Bayesian filter that estimates the number and
 * states of multiple targets in a  given area based on noisy measurements.
 * The filter maintains a set of  hypotheses, where each hypothesis represents
 * a potential target with its state, covariance and weight. The filter consists
 * of three main steps: prediction, update and pruning. In the prediction step,
 * the filter predicts the next state of the system based on the motion model and
 * the probability of survival. In the update step, the filter updates the weights,
 * states and covariances of the hypotheses based on the measurements and the probability
 * of detection. In the pruning step, the filter merges close hypotheses and removes
 * those with low weights. The Phd filter can be used for various applications,
 * such as radar tracking, video surveillance and autonomous driving, where multiple
 * targets need to be tracked simultaneously in a noisy environment.
 *
 * @tparam MotionModel - The motion model used for predicting the state of the targets. The motion
 * model should define the state vector, state matrix, measurement vector and measurement matrix, as
 * well as the PrepareTransitionMatrix, PrepareObservationMatrix and PredictHypothesis methods for
 * predicting the next state of a given hypothesis based on the motion model and the probability of
 * survival.
 * @tparam BirthModelType - The birth model used for generating new hypotheses based on the current
 * measurements.
 */
template <typename MotionModel, typename BirthModelType>
class Phd : public CalibratedObject {
 public:
  using StateVector = MotionModel::StateVector;
  using StateMatrix = MotionModel::StateMatrix;
  using MeasurementVector = MotionModel::MeasurementVector;
  using MeasurementMatrix = MotionModel::MeasurementMatrix;

  using Object = ValueWithCovariance<MotionModel::state_size>;
  using Measurement = ValueWithCovariance<MotionModel::measurement_size>;

  using PhdHypothesis = Hypothesis<MotionModel::state_size, MotionModel::measurement_size>;

 public:
  Phd() = default;
  Phd(const Phd&) = delete;
  Phd(Phd&&) = delete;
  Phd& operator=(const Phd&) = delete;
  Phd& operator=(Phd&&) = delete;
  virtual ~Phd(void) = default;

  /**
   * @brief Run the GmPhd filter
   *
   * @param timestamp of the current cycle, used to calculate time delta for prediction
   * @param measurements collected in the current cycle, used for both birth prediction and update
   */
  void Run(const double timestamp, const std::vector<Measurement>& measurements) {
    SetTimestamps(timestamp);
    // Run Filter
    Predict(measurements);
    Update(measurements);
    // Post Processing
    Prune();
    ExtractObjects();
    // Prepare for next cycle
    std::swap(working_hypotheses_, output_hypotheses_);
    output_hypotheses_.clear();
  }

  /**
   * @brief Express the current estimates in the moved sensor's coordinate frame.
   *
   * The pose delta is the new sensor pose relative to the old sensor frame, in [dx, dy, yaw]
   * order. Its covariance uses the same frame and ordering.
   */
  void MoveSensor(const SensorPoseVector& sensor_pose_delta,
                  const SensorPoseMatrix& sensor_pose_delta_covariance) {
    const auto yaw = sensor_pose_delta(2);
    const auto move = [this, &sensor_pose_delta, &sensor_pose_delta_covariance, yaw](auto& item) {
      TransformToSensorFrame(item.state, item.covariance, sensor_pose_delta,
                             sensor_pose_delta_covariance);
      TransformAdditionalHypothesisState(item, yaw);
    };

    std::for_each(std::execution::par, working_hypotheses_.begin(), working_hypotheses_.end(),
                  move);
    for (auto& object : objects_) {
      TransformToSensorFrame(object.value, object.covariance, sensor_pose_delta,
                             sensor_pose_delta_covariance);
      TransformAdditionalObjectState(object, yaw);
    }
  }

  /**
   * @brief Get the list of extracted objects from the current cycle
   *
   * @return Extracted objects with their state and covariance. GGIW objects also contain an
   * optional spatial extent estimate. The state is in the sensor frame.
   */
  const std::vector<Object>& GetObjects(void) const { return objects_; }

  double GetWeightsSum(void) const {
    return std::transform_reduce(std::execution::par, working_hypotheses_.begin(),
                                 working_hypotheses_.end(), 0.0, std::plus<>(),
                                 [](const PhdHypothesis& hypothesis) { return hypothesis.weight; });
  }

 protected:
  /**
   * @brief Set the Timestamps object
   *
   * @param timestamp
   */
  void SetTimestamps(const double timestamp) {
    if (prev_timestamp_ != 0.0) {
      time_delta_ = timestamp - prev_timestamp_;
    }
    prev_timestamp_ = timestamp;
  }

  /**
   * @brief Predict the next state of the system
   *
   * The prediction step consists of two parts: predicting the birth of new targets and predicting
   * the state of existing targets. The prediction of existing targets is done in parallel using the
   * motion model, which should be implemented by defining the PrepareTransitionMatrix,
   * PrepareObservationMatrix and PredictHypothesis methods. The PrepareTransitionMatrix and
   * PrepareObservationMatrix methods are responsible for preparing the transition and observation
   * matrices based on the current time delta, while the PredictHypothesis method is responsible for
   * predicting the next state of a given hypothesis based on the motion model and the probability
   * of survival. The predicted hypotheses are stored in the working list of hypotheses, which will
   * be used for the measurement update step.
   */
  void Predict(const std::vector<Measurement>& measurements) {
    MotionModel::PrepareTransitionMatrix(time_delta_);
    MotionModel::PrepareObservationMatrix();

    PredictBirths(measurements);
    PredictExistingTargets();
  }

  /**
   * @brief Predict the birth of new targets
   *
   * The birth model is responsible for generating new hypotheses based on the current measurements
   * and the predefined birth model. The predicted birth hypotheses are added to the working list of
   * hypotheses, and will be processed in the next steps of the filter. The birth model can be
   * customized by implementing the BirthModelType interface, which requires
   * defining the PredictBirthHypothesis and PredictBirthHypothesesCount methods. The former should
   * return a single birth hypothesis, while the latter should return the number of birth hypotheses
   * to be generated in each cycle.
   */
  void PredictBirths(const std::vector<Measurement>& measurements) {
    const auto birth_hypotheses = birth_model_.PreparedictBirthHypotheses(measurements);
    working_hypotheses_.insert(working_hypotheses_.end(), birth_hypotheses.begin(),
                               birth_hypotheses.end());
  }

  /**
   * @brief Predict the state of existing targets
   *
   * The prediction of existing targets is done in parallel using the motion
   * model, which should be implemented by defining the PrepareTransitionMatrix,
   * PrepareObservationMatrix and PredictHypothesis methods. The
   * PrepareTransitionMatrix and PrepareObservationMatrix methods are
   * responsible for preparing the transition and observation matrices based on the current time
   * delta, while the PredictHypothesis method is responsible for predicting the next state of a
   * given hypothesis based on the motion model and the probability of survival. The predicted
   * hypotheses are stored in the working list of hypotheses, which will be used for the measurement
   * update step.
   */
  void PredictExistingTargets(void) {
    // Prepare for prediction
    MotionModel::PrepareTransitionMatrix(time_delta_);

    // Predict
    auto predictor = [this](PhdHypothesis& hypothesis) {
      MotionModel::PredictHypothesis(hypothesis, ps_);
    };
    std::for_each(std::execution::par, working_hypotheses_.begin(), working_hypotheses_.end(),
                  predictor);
  }

  /**
   * @brief Update the hypotheses based on the measurements
   *
   * The update step consists of two parts: updating the weights, states and covariances of existing
   * hypotheses, and creating new hypotheses based on the measurements. The updating of existing
   * hypotheses is done in parallel using the measurement model, which should be implemented by
   * defining the MakeMeasurementUpdate method. The creation of new hypotheses is done by
   * implementing the BirthModelType interface, which requires defining the PredictBirthHypothesis
   * and PredictBirthHypothesesCount methods.
   */
  void Update(const std::vector<Measurement>& measurements) {
    UpdateExistedHypothesis();
    MakeMeasurementUpdate(measurements);
  }

  /**
   * @brief Update the weights, states and covariances of existing hypotheses based on the predicted
   * values and the probability of detection. The weights are updated by multiplying the predicted
   * weight by the filter's missed-detection probability, while states and covariances are copied
   * from the predictions. The update runs in parallel.
   */
  void UpdateExistedHypothesis(void) {
    const double missed_detection_probability = GetMissedDetectionProbability();
    auto update = [this, missed_detection_probability](PhdHypothesis& hypothesis) {
      hypothesis.weight = missed_detection_probability * hypothesis.predicted_weight;
      hypothesis.state = hypothesis.predicted_state;
      hypothesis.covariance = hypothesis.predicted_covariance;
    };

    std::for_each(std::execution::par, working_hypotheses_.begin(), working_hypotheses_.end(),
                  update);
  }

  virtual double GetMissedDetectionProbability(void) const { return 1.0 - pd_; }
  virtual bool PruneLowWeightHypothesesBeforeMerging(void) const { return true; }

  /**
   * @brief Update the hypotheses based on the measurements
   *
   * The measurement update step consists of updating the weights, states and covariances of
   * existing hypotheses based on the predicted values and the probability of detection. The updated
   * hypotheses are stored in the working list of hypotheses, which will be used for the measurement
   * update step.
   */
  virtual void MakeMeasurementUpdate(const std::vector<Measurement>& measurements) = 0;

  virtual void MergeAdditionalHypothesisState(
      PhdHypothesis&, const std::vector<PhdHypothesis>&) {}
  virtual void PopulateAdditionalObjectState(Object&, const PhdHypothesis&) const {}
  virtual void TransformAdditionalHypothesisState(PhdHypothesis&, double) {}
  virtual void TransformAdditionalObjectState(Object&, double) {}

  /**
   * @brief Prune the hypotheses
   *
   * The pruning step consists of merging close hypotheses and removing those with low weights.
   */
  void Prune(void) {
    std::stable_sort(working_hypotheses_.begin(), working_hypotheses_.end(),
                     [](const PhdHypothesis& lhs, const PhdHypothesis& rhs) {
                       const bool lhs_finite = std::isfinite(lhs.weight);
                       const bool rhs_finite = std::isfinite(rhs.weight);
                       if (lhs_finite != rhs_finite) {
                         return lhs_finite;
                       }
                       return lhs_finite && lhs.weight > rhs.weight;
                     });

    std::vector<PhdHypothesis> merged;
    merged.reserve(working_hypotheses_.size());
    const bool prune_before_merging = PruneLowWeightHypothesesBeforeMerging();

    for (auto& l : working_hypotheses_) {
      merged.clear();

      if (l.weight > 0.0 && std::isfinite(l.weight) &&
          (!prune_before_merging || l.weight > truncation_threshold_)) {
        if (l.is_merged) {
          continue;
        }

        merged.push_back(l);

        l.is_merged = true;
        const auto inverse_l_cov = (l.covariance + 1.0e-9 * StateMatrix::Identity()).inverse();

        auto is_close = [&l, &inverse_l_cov, this](const PhdHypothesis& n) {
          const auto diff = n.state - l.state;
          const auto mahalanobis_distance = diff.transpose() * inverse_l_cov * diff;
          return mahalanobis_distance < merging_threshold_;
        };

        for (auto& i : working_hypotheses_) {
          if (!i.is_merged && is_close(i)) {
            i.is_merged = true;
            merged.push_back(i);
          }
        }

        auto accumulated_hypothesis =
            std::accumulate(merged.begin(), merged.end(), PhdHypothesis{},
                            [](const PhdHypothesis& acc, const PhdHypothesis& n) {
                              PhdHypothesis merged = acc;
                              merged.weight += n.weight;
                              merged.state += n.weight * n.state;
                              return merged;
                            });
        if (accumulated_hypothesis.weight > 0.0) {
          accumulated_hypothesis.state /= accumulated_hypothesis.weight;
        }
        accumulated_hypothesis = std::ranges::fold_left(
            merged, accumulated_hypothesis, [](const PhdHypothesis& acc, const PhdHypothesis& n) {
              PhdHypothesis sum = acc;
              const auto diff = n.state - acc.state;
              sum.covariance +=
                  (n.weight / acc.weight) * (n.covariance + (diff) * (diff).transpose());
              return sum;
            });
        MergeAdditionalHypothesisState(accumulated_hypothesis, merged);
        if (accumulated_hypothesis.weight > truncation_threshold_) {
          output_hypotheses_.push_back(accumulated_hypothesis);
        }
      }
    }
  }

  /**
   * @brief Extract the list of objects from the current hypotheses
   *
   * The extraction step consists of selecting the hypotheses with weights above a certain threshold
   * and extracting their states and covariances as the list of tracked objects. The extracted
   * objects are stored in the objects_ member variable, which can be used for output or
   * visualization. The state of each object is in the sensor frame, and the covariance is in the
   * state space. The extraction step is done at the end of each cycle, after the prediction and
   * update steps, and before preparing for the next cycle.
   */
  void ExtractObjects(void) {
    objects_.clear();
    for (const auto& hypothesis : output_hypotheses_) {
      if (hypothesis.weight > extraction_threshold_) {
        Object object;
        object.value = hypothesis.state;
        object.covariance = hypothesis.covariance;
        PopulateAdditionalObjectState(object, hypothesis);
        objects_.push_back(std::move(object));
      }
    }
  }

  double time_delta_ =
      0.0;  ///< [s] Time delta between the current and previous cycle, used for prediction
  double prev_timestamp_ =
      0.0;  ///< [s] Timestamp of the previous cycle, used to calculate time delta

  std::vector<Object>
      objects_;  ///< [N/A] List of extracted objects from the current cycle, to be used for output
  std::vector<PhdHypothesis>
      working_hypotheses_;  ///< [N/A] Hypotheses being processed in the current cycle
  std::vector<PhdHypothesis> output_hypotheses_;  ///< [N/A] Hypotheses generated from the current
                                                  ///< cycle, to be used in the next cycle

  BirthModelType birth_model_{};  ///< [N/A] Birth model, responsible for generating new hypotheses
                                  ///< based on the current measurements

  std::mutex push_mutex_;  ///< [N/A] Mutex for synchronizing access to the working list of
                           ///< hypotheses during parallel processing

  double pd_ = 0.8;        ///< [-] Probability of detection
  double ps_ = 0.8;        ///< [-] Probability of survival
  double kappa_ = 1.0e-9;  ///< [-] Clutter intensity

  double truncation_threshold_ =
      0.1;  ///< [-] Threshold for pruning hypotheses based on their weights
  double merging_threshold_ =
      3.0;  ///< [-] Threshold for merging hypotheses based on their Mahalanobis distance
  double extraction_threshold_ = 0.5;  ///< [-] Minimum hypothesis weight for object extraction

 private:
  static void TransformToSensorFrame(StateVector& state, StateMatrix& covariance,
                                     const SensorPoseVector& sensor_pose_delta,
                                     const SensorPoseMatrix& sensor_pose_delta_covariance) {
    static_assert(MotionModel::state_size == 4u,
                  "MoveSensor requires a [x, vx, y, vy] state vector.");

    const auto dx = sensor_pose_delta(0);
    const auto dy = sensor_pose_delta(1);
    const auto yaw = sensor_pose_delta(2);
    const auto cos_yaw = std::cos(yaw);
    const auto sin_yaw = std::sin(yaw);

    const auto relative_x = state(0) - dx;
    const auto relative_y = state(2) - dy;
    const auto velocity_x = state(1);
    const auto velocity_y = state(3);

    state(0) = cos_yaw * relative_x + sin_yaw * relative_y;
    state(1) = cos_yaw * velocity_x + sin_yaw * velocity_y;
    state(2) = -sin_yaw * relative_x + cos_yaw * relative_y;
    state(3) = -sin_yaw * velocity_x + cos_yaw * velocity_y;

    StateMatrix state_jacobian = StateMatrix::Zero();
    state_jacobian(0, 0) = cos_yaw;
    state_jacobian(0, 2) = sin_yaw;
    state_jacobian(1, 1) = cos_yaw;
    state_jacobian(1, 3) = sin_yaw;
    state_jacobian(2, 0) = -sin_yaw;
    state_jacobian(2, 2) = cos_yaw;
    state_jacobian(3, 1) = -sin_yaw;
    state_jacobian(3, 3) = cos_yaw;

    Eigen::Matrix<double, 4, 3> pose_jacobian = Eigen::Matrix<double, 4, 3>::Zero();
    pose_jacobian(0, 0) = -cos_yaw;
    pose_jacobian(0, 1) = -sin_yaw;
    pose_jacobian(0, 2) = state(2);
    pose_jacobian(1, 2) = state(3);
    pose_jacobian(2, 0) = sin_yaw;
    pose_jacobian(2, 1) = -cos_yaw;
    pose_jacobian(2, 2) = -state(0);
    pose_jacobian(3, 2) = -state(1);

    covariance = state_jacobian * covariance * state_jacobian.transpose() +
                 pose_jacobian * sensor_pose_delta_covariance * pose_jacobian.transpose();
  }
};  // class Phd
}  // namespace mot
#endif  // PHD_INCLUDE_GM_PHD_HPP_