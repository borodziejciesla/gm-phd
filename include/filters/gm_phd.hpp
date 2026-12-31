#ifndef GM_PHD_INCLUDE_GM_PHD_HPP_
#define GM_PHD_INCLUDE_GM_PHD_HPP_

#include <algorithm>
#include <cmath>
#include <execution>
#include <mutex>
#include <numbers>
#include <numeric>
#include <random>
#include <ranges>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "calibrated_object.hpp"
#include "hypothesis.hpp"
#include "phd.hpp"

namespace mot {
/**
 * @brief Gaussian Mixture Probability Hypothesis Density (GmPhd) filter for
 * multi-object tracking. The GmPhd filter is a recursive Bayesian filter that
 * estimates the number and states of multiple targets in a given area based on
 * noisy measurements. The filter maintains a set of hypotheses, where each
 * hypothesis represents a potential target with its state, covariance and
 * weight. The filter consists of three main steps: prediction, update and
 * pruning. In the prediction step, the filter predicts the next state of the
 * system based on the motion model and the probability of survival. In the
 * update step, the filter updates the weights, states and covariances of the
 * hypotheses based on the measurements and the probability of detection. In the
 * pruning step, the filter merges close hypotheses and removes those with low
 * weights. The GmPhd filter can be used for various applications, such as radar
 * tracking, video surveillance and autonomous driving, where multiple targets
 * need to be tracked simultaneously in a noisy environment.
 *
 * @tparam MotionModel - The motion model used for predicting the state of the
 * targets. The motion model should define the state vector, state matrix,
 * measurement vector and measurement matrix, as well as the
 * PrepareTransitionMatrix, PrepareObservationMatrix and PredictHypothesis methods
 * for predicting the next state of a given hypothesis based on the motion model
 * and the probability of survival.
 * @tparam BirthModelType - The birth model used for generating new hypotheses
 * based on the current measurements.
 */
template <typename MotionModel, typename BirthModelType>
class GmPhd : public Phd<MotionModel, BirthModelType> {
 public:
  using Base = Phd<MotionModel, BirthModelType>;
  using typename Base::Measurement;
  using typename Base::PhdHypothesis;

 public:
  /**
   * @brief Construct a new Gm Phd object
   */
  GmPhd() : Base() {
    this->RegisterCalibration("pd", this->pd_, 0.0, 1.0);
    this->RegisterCalibration("ps", this->ps_, 0.0, 1.0);
    this->RegisterCalibration("kappa", this->kappa_, 0.0, std::numeric_limits<double>::max());
    this->RegisterCalibration("truncation_threshold", this->truncation_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("merging_threshold", this->merging_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("gating_threshold", this->gating_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("extraction_threshold", this->extraction_threshold_, 0.0,
                              std::numeric_limits<double>::max());
  }

  GmPhd(const GmPhd&) = delete;
  GmPhd(GmPhd&&) = delete;
  GmPhd& operator=(const GmPhd&) = delete;
  GmPhd& operator=(GmPhd&&) = delete;
  virtual ~GmPhd(void) = default;

  /**
   * @brief Update the hypotheses based on the measurements
   *
   * The measurement update step consists of updating the weights, states and covariances of
   * existing hypotheses based on the predicted values and the probability of detection. The updated
   * hypotheses are stored in the working list of hypotheses, which will be used for the measurement
   * update step.
   */
  void MakeMeasurementUpdate(const std::vector<Measurement>& measurements) {
    if (measurements.empty()) {
      return;
    }

    for (const auto& measurement : measurements) {
      if (!measurement.value.allFinite()) {
        throw std::invalid_argument("GM-PHD received a non-finite measurement");
      }
    }
    for (const auto& hypothesis : this->working_hypotheses_) {
      if (!hypothesis.predicted_measurement.allFinite() ||
          !hypothesis.innovation_matrix.allFinite()) {
        throw std::domain_error("GM-PHD prediction produced non-finite measurement statistics");
      }
      Eigen::LLT<typename Base::MeasurementMatrix> innovation_factorization(
          hypothesis.innovation_matrix);
      if (innovation_factorization.info() != Eigen::Success) {
        throw std::domain_error("GM-PHD innovation covariance must be positive definite");
      }
    }

    std::vector<PhdHypothesis> measurement_hypotheses;
    for (const auto& z : measurements) {
      std::vector<PhdHypothesis> new_hypothseses;
      new_hypothseses.reserve(this->working_hypotheses_.size());

      auto create_new = [this, &z, &new_hypothseses](PhdHypothesis& hypothesis) {
        const auto residual = z.value - hypothesis.predicted_measurement;
        if (!residual.allFinite()) {
          return;
        }
        Eigen::LLT<typename Base::MeasurementMatrix> innovation_factorization(
            hypothesis.innovation_matrix);
        if (innovation_factorization.info() != Eigen::Success) {
          return;
        }
        const double mahalanobis_distance = residual.dot(innovation_factorization.solve(residual));
        if (!std::isfinite(mahalanobis_distance) || mahalanobis_distance > gating_threshold_) {
          return;
        }

        PhdHypothesis updated_hypothesis;
        updated_hypothesis.weight =
            this->pd_ * hypothesis.predicted_weight *
            NormPdf<MotionModel::measurement_size>(z.value, hypothesis.predicted_measurement,
                                                   hypothesis.innovation_matrix);
        updated_hypothesis.state =
            hypothesis.predicted_state +
            hypothesis.kalman_gain * (z.value - hypothesis.predicted_measurement);
        updated_hypothesis.covariance = hypothesis.predicted_covariance_aposteriori;

        new_hypothseses.push_back(updated_hypothesis);
      };

      std::for_each(this->working_hypotheses_.begin(), this->working_hypotheses_.end(), create_new);

      const auto weights_sum =
          std::transform_reduce(new_hypothseses.begin(), new_hypothseses.end(), 0.0, std::plus<>(),
                                [](const PhdHypothesis& hypothesis) { return hypothesis.weight; });
      for (auto& it : new_hypothseses) {
        it.weight /= weights_sum + this->kappa_;
      }
      measurement_hypotheses.insert(measurement_hypotheses.end(), new_hypothseses.begin(),
                                    new_hypothseses.end());
    }
    this->working_hypotheses_.insert(this->working_hypotheses_.end(),
                                     measurement_hypotheses.begin(), measurement_hypotheses.end());
  }

 private:
  double gating_threshold_ = 9.21;  ///< [-] Squared Mahalanobis threshold for 2D 99% gating
};
};  //  namespace mot

#endif  //  GM_PHD_INCLUDE_GM_PHD_HPP_
