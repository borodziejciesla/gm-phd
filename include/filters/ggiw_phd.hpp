#ifndef PHD_INCLUDE_GGIW_PHD_HPP_
#define PHD_INCLUDE_GGIW_PHD_HPP_

#include <algorithm>
#include <cmath>
#include <execution>
#include <memory>
#include <mutex>
#include <numbers>
#include <numeric>
#include <random>
#include <ranges>
#include <tuple>
#include <vector>

#include "calibrated_object.hpp"
#include "distnce_partitioner.hpp"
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
class GgiwPhd : public Phd<MotionModel, BirthModelType> {
 public:
  using Base = Phd<MotionModel, BirthModelType>;
  using typename Base::Measurement;
  using typename Base::PhdHypothesis;

 protected:
  using Partitioner = PartitionerBase<MotionModel::measurement_size>;
  using PartitionerDstance = DistancePartitioner<MotionModel::measurement_size>;

 public:
  /**
   * @brief Construct a new GGIW PHD object
   */
  GgiwPhd() : Base() {
    // Set calibrations
    this->calibrations_["pd"] = std::ref(this->pd_);
    this->calibrations_["ps"] = std::ref(this->ps_);
    this->calibrations_["kappa"] = std::ref(this->kappa_);
    this->calibrations_["truncation_threshold"] = std::ref(this->truncation_threshold_);
    this->calibrations_["merging_threshold"] = std::ref(this->merging_threshold_);
    this->calibrations_["extraction_threshold"] = std::ref(this->extraction_threshold_);
    this->calibrations_["max_distance"] = std::ref(this->max_distance_);

    // Create partitioners for merging hypotheses
    this->partitioners_.emplace_back(std::make_unique<PartitionerDstance>());
    this->partitioners_.back()->SetCalibrations("max_distance", this->max_distance_);
  }

  GgiwPhd(const GgiwPhd&) = delete;
  GgiwPhd(GgiwPhd&&) = delete;
  GgiwPhd& operator=(const GgiwPhd&) = delete;
  GgiwPhd& operator=(GgiwPhd&&) = delete;
  virtual ~GgiwPhd(void) = default;

 protected:
  /**
   * @brief Update the hypotheses based on the measurements
   *
   * The measurement update step consists of updating the weights, states and covariances of
   * existing hypotheses based on the predicted values and the probability of detection. The updated
   * hypotheses are stored in the working list of hypotheses, which will be used for the measurement
   * update step.
   */
  void MakeMeasurementUpdate(const std::vector<Measurement>& measurements) {
    // First performe partitioning
    MakePartitioning();

    // Then update hypotheses based on the partitioned measurements`

    std::vector<PhdHypothesis> measurement_hypotheses;
    for (const auto& z : measurements) {
      std::vector<PhdHypothesis> new_hypothseses;
      new_hypothseses.reserve(this->working_hypotheses_.size());

      auto create_new = [this, &z, &new_hypothseses](PhdHypothesis& hypothesis) {
        // Measure distance - if too far, skip update
        const auto distance_x =
            MotionModel::StateX(hypothesis) - MotionModel::MeasurementX(z.value);
        const auto distance_y =
            MotionModel::StateY(hypothesis) - MotionModel::MeasurementY(z.value);

        if (std::pow(distance_x, 2) + std::pow(distance_y, 2) > 25.0) {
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
  void MakePartitioning() {
    partition_indices_.clear();

    for (const auto& partitioner : partitioners_) {
      const auto& indices = partitioner->Partition(this->working_hypotheses_);
      partition_indices_.push_back(indices);
    }
  }

  double max_distance_ = 2.0;  ///< [m] Maximum distance for merging hypotheses based on their
                               ///< Mahalanobis distance
  std::vector<std::unique_ptr<Partitioner>> partitioners_;
  std::vector<std::vector<uint32_t>> partition_indices_;  ///< [N/A] Indices of the partitioned
                                                          ///< subsets of hypotheses, used for
                                                          ///< tracking the association between
                                                          ///< hypotheses and their corresponding
                                                          ///< partitions.
};
};  //  namespace mot

#endif  //  PHD_INCLUDE_GGIW_PHD_HPP_
