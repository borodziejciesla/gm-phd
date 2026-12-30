#ifndef MOT_INCLUDE_CV_MOTION_MODEL_HPP_
#define MOT_INCLUDE_CV_MOTION_MODEL_HPP_

#include <cmath>

#include "helpers.hpp"
#include "hypothesis.hpp"

namespace mot {
/// Constant-velocity model used by the standalone examples and core tests.
class CvMotionModel {
 public:
  static constexpr size_t state_size = 4u;
  static constexpr size_t measurement_size = 2u;

  using StateVector = Vector<state_size>;
  using StateMatrix = Matrix<state_size>;
  using MeasurementVector = Vector<measurement_size>;
  using MeasurementMatrix = Matrix<measurement_size>;
  using Observer = ObservationMatrix<state_size, measurement_size>;

  using CvHypothesis = Hypothesis<state_size, measurement_size>;

  static void PrepareTransitionMatrix(const double time_delta);
  static void PrepareObservationMatrix(void);
  static void PredictHypothesis(CvHypothesis& hypothesis, const double ps);

  static double& StateX(CvHypothesis& hypothesis);
  static double& StateY(CvHypothesis& hypothesis);
  static double& StateYaw(CvHypothesis& hypothesis);

  static const double& MeasurementX(const MeasurementVector& measurement);
  static const double& MeasurementY(const MeasurementVector& measurement);

  static const Observer& GetObservationMatrix(void) { return observation_matrix_; }

 private:
  inline static StateMatrix transition_matrix_ = StateMatrix::Zero();
  inline static StateMatrix process_noise_covariance_matrix_ = StateMatrix::Zero();
  inline static MeasurementMatrix observation_noise_covariance_matrix_ =
      1.0e-9 * MeasurementMatrix::Identity();
  inline static Observer observation_matrix_ = Observer::Zero();
};

inline void CvMotionModel::PrepareTransitionMatrix(const double time_delta) {
  transition_matrix_(0u, 0u) = 1.0;
  transition_matrix_(0u, 1u) = time_delta;
  transition_matrix_(1u, 1u) = 1.0;
  transition_matrix_(2u, 2u) = 1.0;
  transition_matrix_(2u, 3u) = time_delta;
  transition_matrix_(3u, 3u) = 1.0;
}

inline void CvMotionModel::PrepareObservationMatrix() {
  observation_matrix_(0u, 0u) = 1.0;
  observation_matrix_(1u, 2u) = 1.0;
}

inline void CvMotionModel::PredictHypothesis(CvHypothesis& hypothesis, const double ps) {
  hypothesis.predicted_weight = ps * hypothesis.weight;

  hypothesis.predicted_state = transition_matrix_ * hypothesis.state;
  hypothesis.predicted_covariance =
      transition_matrix_ * hypothesis.covariance * transition_matrix_.transpose() +
      process_noise_covariance_matrix_;

  hypothesis.predicted_measurement = observation_matrix_ * hypothesis.predicted_state;

  hypothesis.innovation_matrix =
      observation_noise_covariance_matrix_ +
      observation_matrix_ * hypothesis.predicted_covariance * observation_matrix_.transpose();

  hypothesis.kalman_gain = hypothesis.predicted_covariance * observation_matrix_.transpose() *
                           hypothesis.innovation_matrix.inverse();

  const auto residual_projection =
      StateMatrix::Identity() - hypothesis.kalman_gain * observation_matrix_;
  hypothesis.predicted_covariance_aposteriori =
      residual_projection * hypothesis.predicted_covariance * residual_projection.transpose() +
      hypothesis.kalman_gain * observation_noise_covariance_matrix_ *
          hypothesis.kalman_gain.transpose();
}

inline double& CvMotionModel::StateX(CvHypothesis& hypothesis) { return hypothesis.state(0); }

inline double& CvMotionModel::StateY(CvHypothesis& hypothesis) { return hypothesis.state(2); }

inline double& CvMotionModel::StateYaw(CvHypothesis& hypothesis) {
  static double yaw = 0.0;
  yaw = std::atan2(hypothesis.state(3), hypothesis.state(1));
  return yaw;
}

inline const double& CvMotionModel::MeasurementX(const MeasurementVector& measurement) {
  return measurement(0);
}

inline const double& CvMotionModel::MeasurementY(const MeasurementVector& measurement) {
  return measurement(1);
}
}  // namespace mot

#endif  // MOT_INCLUDE_CV_MOTION_MODEL_HPP_
