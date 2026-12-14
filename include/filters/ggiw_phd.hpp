#ifndef PHD_INCLUDE_GGIW_PHD_HPP_
#define PHD_INCLUDE_GGIW_PHD_HPP_

#include <algorithm>
#include <cmath>
#include <execution>
#include <memory>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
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
    this->calibrations_["gamma"] = std::ref(this->gamma_);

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
    MakePartitioning(measurements);
    if (measurements.empty() || partition_indices_.empty()) {
      return;
    }

    std::vector<PhdHypothesis> measurement_hypotheses;
    for (const auto& partition : partition_indices_) {
      if (partition.empty()) {
        continue;
      }

      const uint32_t partition_count =
          *std::max_element(partition.begin(), partition.end());
      for (uint32_t cell = 1u; cell <= partition_count; ++cell) {
        std::vector<size_t> cell_indices;
        cell_indices.reserve(measurements.size());
        for (size_t i = 0u; i < partition.size(); ++i) {
          if (partition[i] == cell) {
            cell_indices.push_back(i);
          }
        }
        if (cell_indices.empty()) {
          continue;
        }

        std::vector<PhdHypothesis> cell_hypotheses;
        cell_hypotheses.reserve(this->working_hypotheses_.size());
        double detection_sum = 0.0;

        for (auto& hypothesis : this->working_hypotheses_) {
          const auto stacked =
              MakeStackedMeasurement(measurements, cell_indices, hypothesis);
          if (!stacked.has_value()) {
            continue;
          }

          const auto& [stacked_measurement, stacked_mean, stacked_innovation,
                       stacked_measurement_noise] = *stacked;
          const double likelihood =
              NormPdfDynamic(stacked_measurement, stacked_mean, stacked_innovation);
          if (!(likelihood > 0.0) || !std::isfinite(likelihood)) {
            continue;
          }

          if (!(gamma_ > 0.0) || !std::isfinite(gamma_)) {
            continue;
          }
          const double log_gamma_factor =
              static_cast<double>(cell_indices.size()) * std::log(gamma_) - gamma_;
          if (!std::isfinite(log_gamma_factor)) {
            continue;
          }
          const double gamma_factor = std::exp(log_gamma_factor);
          if (!(gamma_factor > 0.0) || !std::isfinite(gamma_factor)) {
            continue;
          }

          if (!(this->kappa_ > 0.0) || !std::isfinite(this->kappa_)) {
            continue;
          }
          const double log_clutter_factor =
              static_cast<double>(cell_indices.size()) * std::log(this->kappa_);
          if (!std::isfinite(log_clutter_factor)) {
            continue;
          }
          const double clutter_factor = std::exp(log_clutter_factor);
          if (!(clutter_factor > 0.0) || !std::isfinite(clutter_factor)) {
            continue;
          }

          Eigen::MatrixXd observation =
              Eigen::MatrixXd::Zero(
                  static_cast<Eigen::Index>(
                      MotionModel::measurement_size * cell_indices.size()),
                  MotionModel::state_size);
          for (size_t i = 0u; i < cell_indices.size(); ++i) {
            const auto& H = MotionModel::GetObservationMatrix();
            observation.block(
                static_cast<Eigen::Index>(i * MotionModel::measurement_size),
                0, MotionModel::measurement_size, MotionModel::state_size) = H;
          }

          Eigen::LDLT<Eigen::MatrixXd> innovation_ldlt(stacked_innovation);
          if (innovation_ldlt.info() != Eigen::Success ||
              !innovation_ldlt.isPositive() ||
              !stacked_innovation.allFinite()) {
            continue;
          }
          Eigen::MatrixXd innovation_inverse =
              innovation_ldlt.solve(
                  Eigen::MatrixXd::Identity(stacked_innovation.rows(),
                                            stacked_innovation.cols()));
          if (!innovation_inverse.allFinite()) {
            continue;
          }

          const Eigen::MatrixXd gain =
              hypothesis.predicted_covariance * observation.transpose() *
              innovation_inverse;
          if (!gain.allFinite()) {
            continue;
          }

          const double phi = likelihood / clutter_factor;
          if (!std::isfinite(phi)) {
            continue;
          }
          const double detection_term =
              gamma_factor * this->pd_ * phi * hypothesis.predicted_weight;
          if (!(detection_term > 0.0) || !std::isfinite(detection_term)) {
            continue;
          }

          PhdHypothesis updated_hypothesis = hypothesis;
          updated_hypothesis.weight = detection_term;
          updated_hypothesis.state =
              hypothesis.predicted_state +
              gain * (stacked_measurement - stacked_mean);

          const Eigen::MatrixXd residual_projection =
              Eigen::MatrixXd::Identity(MotionModel::state_size,
                                        MotionModel::state_size) -
              gain * observation;
          updated_hypothesis.covariance =
              residual_projection * hypothesis.predicted_covariance *
                  residual_projection.transpose() +
              gain * stacked_measurement_noise * gain.transpose();
          if (!updated_hypothesis.state.allFinite() ||
              !updated_hypothesis.covariance.allFinite()) {
            continue;
          }
          detection_sum += detection_term;
          cell_hypotheses.push_back(updated_hypothesis);
        }

        const double d_w =
            detection_sum + (cell_indices.size() == 1u ? 1.0 : 0.0);
        if (!(d_w > 0.0) || !std::isfinite(d_w)) {
          continue;
        }

        for (auto& updated_hypothesis : cell_hypotheses) {
          updated_hypothesis.weight /= d_w;
        }
        measurement_hypotheses.insert(measurement_hypotheses.end(),
                                      cell_hypotheses.begin(),
                                      cell_hypotheses.end());
      }
    }

    this->working_hypotheses_.insert(this->working_hypotheses_.end(),
                                     measurement_hypotheses.begin(),
                                     measurement_hypotheses.end());
  }

 private:
  void MakePartitioning(const std::vector<Measurement>& measurements) {
    partition_indices_.clear();

    for (const auto& partitioner : partitioners_) {
      const auto& indices = partitioner->Partition(measurements);
      partition_indices_.push_back(indices);
    }
  }

  using StackedMeasurement =
      std::tuple<Eigen::VectorXd, Eigen::VectorXd, Eigen::MatrixXd, Eigen::MatrixXd>;

  std::optional<StackedMeasurement> MakeStackedMeasurement(
      const std::vector<Measurement>& measurements,
      const std::vector<size_t>& cell_indices,
      const PhdHypothesis& hypothesis) const {
    constexpr Eigen::Index measurement_size = MotionModel::measurement_size;
    const Eigen::Index count = static_cast<Eigen::Index>(cell_indices.size());
    const Eigen::Index stacked_size = count * measurement_size;

    Eigen::VectorXd stacked_measurement(stacked_size);
    Eigen::VectorXd stacked_mean(stacked_size);
    Eigen::MatrixXd stacked_innovation =
        Eigen::MatrixXd::Zero(stacked_size, stacked_size);
    Eigen::MatrixXd stacked_measurement_noise =
        Eigen::MatrixXd::Zero(stacked_size, stacked_size);

    const Eigen::MatrixXd predicted_measurement_covariance =
        MotionModel::GetObservationMatrix() * hypothesis.predicted_covariance *
        MotionModel::GetObservationMatrix().transpose();

    for (Eigen::Index i = 0; i < count; ++i) {
      const auto& measurement = measurements[cell_indices[static_cast<size_t>(i)]];
      const Eigen::Index offset = i * measurement_size;
      stacked_measurement.segment(offset, measurement_size) = measurement.value;
      const auto& predicted_state = hypothesis.predicted_state;
      stacked_mean.segment(offset, measurement_size) =
          MotionModel::GetObservationMatrix() * predicted_state;

      Eigen::MatrixXd measurement_noise = measurement.covariance;
      if (measurement_noise.rows() != measurement_size ||
          measurement_noise.cols() != measurement_size ||
          !measurement_noise.allFinite()) {
        measurement_noise =
            Eigen::MatrixXd::Identity(measurement_size, measurement_size) *
            1.0e-9;
      }
      for (Eigen::Index j = 0; j < count; ++j) {
        const Eigen::Index column_offset = j * measurement_size;
        stacked_innovation.block(offset, column_offset, measurement_size,
                                 measurement_size) =
            predicted_measurement_covariance;
      }
      stacked_innovation.block(offset, offset, measurement_size,
                               measurement_size) =
          predicted_measurement_covariance + measurement_noise;
      stacked_measurement_noise.block(offset, offset, measurement_size,
                                      measurement_size) = measurement_noise;
    }

    if (!stacked_measurement.allFinite() ||
        !stacked_mean.allFinite() ||
        !stacked_innovation.allFinite()) {
      return std::nullopt;
    }
    return StackedMeasurement{stacked_measurement, stacked_mean,
                              stacked_innovation, stacked_measurement_noise};
  }

  static double NormPdfDynamic(const Eigen::VectorXd& value,
                               const Eigen::VectorXd& mean,
                               const Eigen::MatrixXd& covariance) {
    if (value.size() != mean.size() ||
        covariance.rows() != covariance.cols() ||
        covariance.rows() != value.size() ||
        !value.allFinite() || !mean.allFinite() || !covariance.allFinite()) {
      return 0.0;
    }

    Eigen::LLT<Eigen::MatrixXd> factorization(covariance);
    if (factorization.info() != Eigen::Success) {
      return 0.0;
    }

    const Eigen::VectorXd difference = value - mean;
    const Eigen::VectorXd solved = factorization.solve(difference);
    const double log_determinant =
        2.0 * factorization.matrixL().toDenseMatrix().diagonal().array().log().sum();
    const double exponent =
        -0.5 * (static_cast<double>(value.size()) * std::log(2.0 * std::numbers::pi) +
                log_determinant + difference.dot(solved));
    return std::exp(exponent);
  }

  double max_distance_ = 2.0;  ///< [m] Maximum distance for merging hypotheses based on their
                               ///< Mahalanobis distance
  std::vector<std::unique_ptr<Partitioner>> partitioners_;
  std::vector<std::vector<uint32_t>> partition_indices_;  ///< [N/A] Indices of the partitioned
                                                          ///< subsets of hypotheses, used for
                                                          ///< tracking the association between
                                                          ///< hypotheses and their corresponding
                                                          ///< partitions.
  double gamma_ = 1.0;  ///< [-] Mean number of measurements generated by an extended target
};
};  //  namespace mot

#endif  //  PHD_INCLUDE_GGIW_PHD_HPP_
