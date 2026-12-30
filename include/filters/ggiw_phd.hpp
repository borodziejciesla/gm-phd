#ifndef PHD_INCLUDE_GGIW_PHD_HPP_
#define PHD_INCLUDE_GGIW_PHD_HPP_

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <execution>
#include <limits>
#include <memory>
#include <mutex>
#include <numbers>
#include <numeric>
#include <optional>
#include <random>
#include <ranges>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "calibrated_object.hpp"
#include "distance_partitioner.hpp"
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
  using typename Base::MeasurementVector;
  using typename Base::Object;
  using typename Base::PhdHypothesis;

 protected:
  using ExtentState = InverseWishartExtent<MotionModel::measurement_size>;
  using ExtentMatrix = typename ExtentState::Matrix;
  using Partitioner = PartitionerBase<MotionModel::measurement_size>;
  using PartitionerDstance = DistancePartitioner<MotionModel::measurement_size>;

 public:
  /**
   * @brief Construct a new GGIW PHD object
   */
  GgiwPhd() : Base() {
    // Set calibrations
    this->RegisterCalibration("pd", this->pd_, 0.0, 1.0);
    this->RegisterCalibration("ps", this->ps_, 0.0, 1.0);
    this->RegisterCalibration("kappa", this->kappa_, 0.0, std::numeric_limits<double>::max());
    this->RegisterCalibration("truncation_threshold", this->truncation_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("merging_threshold", this->merging_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("extraction_threshold", this->extraction_threshold_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("max_distance", this->max_distance_, 0.0,
                              std::numeric_limits<double>::max());
    this->RegisterCalibration("gamma", this->gamma_, 0.0, std::numeric_limits<double>::max());
    this->RegisterCalibration("extent_prior_mean", this->extent_prior_mean_);
    this->RegisterCalibration("extent_prior_degrees_of_freedom",
                              this->extent_prior_degrees_of_freedom_, 0.0,
                              std::numeric_limits<double>::max());

    // Create partitioners for merging hypotheses
    this->partitioners_.emplace_back(std::make_unique<PartitionerDstance>());
  }

  /** @brief Copy construction is disabled. @param other Filter that would be copied. */
  GgiwPhd(const GgiwPhd& other) = delete;
  /** @brief Move construction is disabled. @param other Filter that would be moved. */
  GgiwPhd(GgiwPhd&& other) = delete;
  /**
   * @brief Copy assignment is disabled.
   * @param other Filter that would be copied.
   * @return Reference to this filter.
   */
  GgiwPhd& operator=(const GgiwPhd& other) = delete;
  /**
   * @brief Move assignment is disabled.
   * @param other Filter that would be moved.
   * @return Reference to this filter.
   */
  GgiwPhd& operator=(GgiwPhd&& other) = delete;
  /** @brief Destroy the filter. */
  virtual ~GgiwPhd(void) = default;

 protected:
  double GetMissedDetectionProbability(void) const override {
    return 1.0 - (1.0 - std::exp(-gamma_)) * this->pd_;
  }

  bool PruneLowWeightHypothesesBeforeMerging(void) const override { return false; }

  /**
   * @brief Update the hypotheses based on the measurements
   *
   * The measurement update step consists of updating the weights, states and covariances of
   * existing hypotheses based on the predicted values and the probability of detection. The updated
   * hypotheses are appended to the working list of hypotheses.
   *
   * @param measurements Measurements to apply to the working hypotheses.
   */
  void MakeMeasurementUpdate(const std::vector<Measurement>& measurements) {
    InitializeExtents();
    MakePartitioning(measurements);
    if (measurements.empty() || partition_indices_.empty()) {
      return;
    }

    auto measurement_hypotheses = MakeMeasurementHypotheses(measurements);
    this->working_hypotheses_.insert(this->working_hypotheses_.end(),
                                     measurement_hypotheses.begin(), measurement_hypotheses.end());
  }

  /**
   * @brief Merge the extent states of hypotheses into the merged hypothesis.
   * @param[out] merged_hypothesis Hypothesis whose extent state is updated.
   * @param[in] hypotheses Hypotheses contributing to the merged extent.
   */
  void MergeAdditionalHypothesisState(PhdHypothesis& merged_hypothesis,
                                      const std::vector<PhdHypothesis>& hypotheses) override {
    constexpr double dimension = static_cast<double>(MotionModel::measurement_size);
    double total_weight = 0.0;
    double degrees_of_freedom = 0.0;
    ExtentMatrix mean_extent = ExtentMatrix::Zero();
    for (const auto& hypothesis : hypotheses) {
      if (!hypothesis.extent.has_value()) {
        continue;
      }
      const auto& extent = *hypothesis.extent;
      const double denominator = extent.degrees_of_freedom - dimension - 1.0;
      if (!(denominator > 0.0)) {
        continue;
      }
      const double weight = hypothesis.weight;
      mean_extent.noalias() += weight * extent.scale_matrix / denominator;
      degrees_of_freedom += weight * extent.degrees_of_freedom;
      total_weight += weight;
    }

    if (!(total_weight > 0.0)) {
      merged_hypothesis.extent.reset();
      return;
    }
    mean_extent /= total_weight;
    degrees_of_freedom /= total_weight;
    merged_hypothesis.extent =
        ExtentState{mean_extent * (degrees_of_freedom - dimension - 1.0), degrees_of_freedom};
  }

  /**
   * @brief Populate an object's extent from its hypothesis when valid.
   * @param[out] object Object whose extent state is populated.
   * @param[in] hypothesis Hypothesis providing the extent estimate.
   */
  void PopulateAdditionalObjectState(Object& object,
                                     const PhdHypothesis& hypothesis) const override {
    if constexpr (MotionModel::measurement_size == 2u) {
      if (!hypothesis.extent.has_value()) {
        return;
      }
      const auto& extent = *hypothesis.extent;
      const double denominator =
          extent.degrees_of_freedom - static_cast<double>(MotionModel::measurement_size) - 1.0;
      if (!(denominator > 0.0)) {
        return;
      }

      const Eigen::Matrix2d covariance = extent.scale_matrix / denominator;
      Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> solver(covariance);
      if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite() ||
          !solver.eigenvectors().allFinite() || !(solver.eigenvalues()(0) > 0.0) ||
          !(solver.eigenvalues()(1) > 0.0)) {
        return;
      }

      const double variance_ratio = solver.eigenvalues()(0) / solver.eigenvalues()(1);
      double lower_ratio = 0.0;
      double upper_ratio = 1.0;
      for (size_t iteration = 0u; iteration < 48u; ++iteration) {
        const double ratio = 0.5 * (lower_ratio + upper_ratio);
        const double predicted_ratio = ratio * ratio * (1.0 + ratio / 3.0) / (ratio + 1.0 / 3.0);
        if (predicted_ratio < variance_ratio) {
          lower_ratio = ratio;
        } else {
          upper_ratio = ratio;
        }
      }

      const double axis_ratio = 0.5 * (lower_ratio + upper_ratio);
      const double major_variance_factor = (1.0 / 3.0 + axis_ratio) / (1.0 + axis_ratio);
      const double half_length = std::sqrt(solver.eigenvalues()(1) / major_variance_factor);
      const auto major_axis = solver.eigenvectors().col(1);
      const double orientation = std::atan2(major_axis(1), major_axis(0));
      if (!std::isfinite(half_length) || !std::isfinite(orientation)) {
        return;
      }

      object.extent =
          mot::ObjectExtent{covariance, 2.0 * half_length, 2.0 * half_length * axis_ratio,
                            orientation, extent.degrees_of_freedom};
    }
  }

  /**
   * @brief Rotate the extent state stored in a hypothesis.
   * @param[in,out] hypothesis Hypothesis whose extent is transformed.
   * @param[in] yaw Rotation angle in radians.
   */
  void TransformAdditionalHypothesisState(PhdHypothesis& hypothesis, const double yaw) override {
    if constexpr (MotionModel::measurement_size == 2u) {
      if (!hypothesis.extent.has_value()) {
        return;
      }
      const double cosine = std::cos(yaw);
      const double sine = std::sin(yaw);
      Eigen::Matrix2d rotation;
      rotation << cosine, sine, -sine, cosine;
      hypothesis.extent->scale_matrix =
          rotation * hypothesis.extent->scale_matrix * rotation.transpose();
    }
  }

  /**
   * @brief Rotate an object's extent covariance and orientation.
   * @param[in,out] object Object whose extent is transformed.
   * @param[in] yaw Rotation angle in radians.
   */
  void TransformAdditionalObjectState(Object& object, const double yaw) override {
    if (!object.extent.has_value()) {
      return;
    }
    const double cosine = std::cos(yaw);
    const double sine = std::sin(yaw);
    Eigen::Matrix2d rotation;
    rotation << cosine, sine, -sine, cosine;
    object.extent->covariance = rotation * object.extent->covariance * rotation.transpose();
    object.extent->orientation -= yaw;
    object.extent->orientation = std::remainder(object.extent->orientation, 2.0 * std::numbers::pi);
  }

 private:
  struct ExtentMeasurementUpdate {
    ExtentMatrix scatter;
    double measurement_count;
  };

  struct WeightedHypothesis {
    PhdHypothesis hypothesis;
    double log_weight;
  };

  /**
   * @brief Build measurement hypotheses for every non-empty partition cell.
   * @param measurements Measurements grouped by the current partitioning.
   * @return The updated hypotheses generated from all non-empty cells.
   */
  std::vector<PhdHypothesis> MakeMeasurementHypotheses(
      const std::vector<Measurement>& measurements) {
    std::vector<PhdHypothesis> measurement_hypotheses;
    for (const auto& partition : partition_indices_) {
      if (partition.empty()) {
        continue;
      }

      const uint32_t partition_count = *std::max_element(partition.begin(), partition.end());
      for (uint32_t cell = 1u; cell <= partition_count; ++cell) {
        const auto cell_indices = GetCellIndices(partition, cell);
        if (cell_indices.empty()) {
          continue;
        }

        auto cell_hypotheses = MakeCellMeasurementHypotheses(measurements, cell_indices);
        measurement_hypotheses.insert(measurement_hypotheses.end(), cell_hypotheses.begin(),
                                      cell_hypotheses.end());
      }
    }
    return measurement_hypotheses;
  }

  /**
   * @brief Return the measurement indices assigned to a partition cell.
   * @param partition Cell identifier for each measurement.
   * @param cell Cell identifier whose measurements are selected.
   * @return Indices of measurements assigned to @p cell.
   */
  static std::vector<size_t> GetCellIndices(const std::vector<uint32_t>& partition,
                                            const uint32_t cell) {
    std::vector<size_t> cell_indices;
    cell_indices.reserve(partition.size());
    for (size_t i = 0u; i < partition.size(); ++i) {
      if (partition[i] == cell) {
        cell_indices.push_back(i);
      }
    }
    return cell_indices;
  }

  /**
   * @brief Update and normalize the hypotheses associated with one cell.
   * @param measurements Measurements used to update the hypotheses.
   * @param cell_indices Indices of measurements belonging to this cell.
   * @return Updated hypotheses normalized by the cell's detection weight.
   */
  std::vector<PhdHypothesis> MakeCellMeasurementHypotheses(
      const std::vector<Measurement>& measurements, const std::vector<size_t>& cell_indices) {
    const auto extent_update = MakeExtentMeasurementUpdate(measurements, cell_indices);
    std::vector<WeightedHypothesis> weighted_hypotheses;
    weighted_hypotheses.reserve(this->working_hypotheses_.size());
    double max_log_weight = -std::numeric_limits<double>::infinity();

    for (const auto& hypothesis : this->working_hypotheses_) {
      auto updated_hypothesis =
          MakeHypothesisMeasurementUpdate(measurements, cell_indices, hypothesis, extent_update);
      if (!updated_hypothesis.has_value()) {
        continue;
      }
      max_log_weight = std::max(max_log_weight, updated_hypothesis->log_weight);
      weighted_hypotheses.push_back(std::move(*updated_hypothesis));
    }

    if (weighted_hypotheses.empty()) {
      return {};
    }

    const bool include_clutter = cell_indices.size() == 1u;
    const double log_scale = include_clutter ? std::max(max_log_weight, 0.0) : max_log_weight;
    double normalization_denominator = 0.0;
    for (const auto& hypothesis : weighted_hypotheses) {
      normalization_denominator += std::exp(hypothesis.log_weight - log_scale);
    }
    if (include_clutter) {
      normalization_denominator += std::exp(-log_scale);
    }
    if (!(normalization_denominator > 0.0) || !std::isfinite(normalization_denominator)) {
      return {};
    }

    std::vector<PhdHypothesis> cell_hypotheses;
    cell_hypotheses.reserve(weighted_hypotheses.size());
    for (auto& weighted_hypothesis : weighted_hypotheses) {
      weighted_hypothesis.hypothesis.weight =
          std::exp(weighted_hypothesis.log_weight - log_scale) / normalization_denominator;
      if (weighted_hypothesis.hypothesis.weight > 0.0 &&
          std::isfinite(weighted_hypothesis.hypothesis.weight)) {
        cell_hypotheses.push_back(std::move(weighted_hypothesis.hypothesis));
      }
    }
    return cell_hypotheses;
  }

  /**
   * @brief Apply one cell's measurements to a hypothesis; reject invalid updates.
   * @param measurements Measurements used to update the hypothesis.
   * @param cell_indices Indices of measurements belonging to this cell.
   * @param hypothesis Predicted hypothesis to update.
   * @param extent_update Optional extent statistics for this cell.
   * @return The updated hypothesis, or no value if the update is invalid.
   */
  std::optional<WeightedHypothesis> MakeHypothesisMeasurementUpdate(
      const std::vector<Measurement>& measurements, const std::vector<size_t>& cell_indices,
      const PhdHypothesis& hypothesis,
      const std::optional<ExtentMeasurementUpdate>& extent_update) const {
    const auto stacked = MakeStackedMeasurement(measurements, cell_indices, hypothesis);
    if (!stacked.has_value()) {
      return std::nullopt;
    }

    const auto& [stacked_measurement, stacked_mean, stacked_innovation, stacked_measurement_noise] =
        *stacked;
    const auto log_likelihood =
        LogNormPdfDynamic(stacked_measurement, stacked_mean, stacked_innovation);
    if (!log_likelihood.has_value()) {
      return std::nullopt;
    }

    const auto log_detection_term =
        MakeLogDetectionTerm(*log_likelihood, cell_indices.size(), hypothesis.predicted_weight);
    if (!log_detection_term.has_value()) {
      return std::nullopt;
    }

    const Eigen::MatrixXd observation = MakeStackedObservation(cell_indices.size());
    const auto gain = MakeKalmanGain(hypothesis, stacked_innovation, observation);
    if (!gain.has_value()) {
      return std::nullopt;
    }

    PhdHypothesis updated_hypothesis = hypothesis;
    updated_hypothesis.state =
        hypothesis.predicted_state + *gain * (stacked_measurement - stacked_mean);

    const Eigen::MatrixXd residual_projection =
        Eigen::MatrixXd::Identity(MotionModel::state_size, MotionModel::state_size) -
        *gain * observation;
    updated_hypothesis.covariance =
        residual_projection * hypothesis.predicted_covariance * residual_projection.transpose() +
        *gain * stacked_measurement_noise * gain->transpose();
    if (!updated_hypothesis.state.allFinite() || !updated_hypothesis.covariance.allFinite()) {
      return std::nullopt;
    }
    if (extent_update.has_value()) {
      ApplyExtentUpdate(updated_hypothesis, *extent_update);
    }
    return WeightedHypothesis{std::move(updated_hypothesis), *log_detection_term};
  }

  /**
   * @brief Compute the log measurement detection weight including clutter correction.
   * @param log_likelihood Log likelihood of the stacked measurements.
   * @param measurement_count Number of measurements in the cell.
   * @param predicted_weight Predicted weight of the hypothesis.
   * @return The finite log detection weight, or no value if invalid.
   */
  std::optional<double> MakeLogDetectionTerm(const double log_likelihood,
                                             const size_t measurement_count,
                                             const double predicted_weight) const {
    if (!(gamma_ > 0.0) || !std::isfinite(gamma_) || !(this->pd_ > 0.0) ||
        !std::isfinite(this->pd_) || !(predicted_weight > 0.0) ||
        !std::isfinite(predicted_weight) || !std::isfinite(log_likelihood)) {
      return std::nullopt;
    }
    const double log_gamma_factor =
        static_cast<double>(measurement_count) * std::log(gamma_) - gamma_;
    if (!std::isfinite(log_gamma_factor)) {
      return std::nullopt;
    }

    if (!(this->kappa_ > 0.0) || !std::isfinite(this->kappa_)) {
      return std::nullopt;
    }
    const double log_clutter_factor =
        static_cast<double>(measurement_count) * std::log(this->kappa_);
    if (!std::isfinite(log_clutter_factor)) {
      return std::nullopt;
    }

    const double log_detection_term = log_gamma_factor + std::log(this->pd_) + log_likelihood -
                                      log_clutter_factor + std::log(predicted_weight);
    if (!std::isfinite(log_detection_term)) {
      return std::nullopt;
    }
    return log_detection_term;
  }

  /**
   * @brief Stack the observation matrix once for each measurement in a cell.
   * @param measurement_count Number of measurements in the cell.
   * @return Observation matrix with one block per measurement.
   */
  static Eigen::MatrixXd MakeStackedObservation(const size_t measurement_count) {
    Eigen::MatrixXd observation = Eigen::MatrixXd::Zero(
        static_cast<Eigen::Index>(MotionModel::measurement_size * measurement_count),
        MotionModel::state_size);
    for (size_t i = 0u; i < measurement_count; ++i) {
      const auto& H = MotionModel::GetObservationMatrix();
      observation.block(static_cast<Eigen::Index>(i * MotionModel::measurement_size), 0,
                        MotionModel::measurement_size, MotionModel::state_size) = H;
    }
    return observation;
  }

  /**
   * @brief Compute the Kalman gain, returning no value for an invalid innovation.
   * @param hypothesis Predicted hypothesis providing the covariance.
   * @param innovation Innovation covariance of the stacked measurements.
   * @param observation Stacked observation matrix.
   * @return The Kalman gain, or no value if the innovation or gain is invalid.
   */
  static std::optional<Eigen::MatrixXd> MakeKalmanGain(const PhdHypothesis& hypothesis,
                                                       const Eigen::MatrixXd& innovation,
                                                       const Eigen::MatrixXd& observation) {
    Eigen::LDLT<Eigen::MatrixXd> innovation_ldlt(innovation);
    if (innovation_ldlt.info() != Eigen::Success || !innovation_ldlt.isPositive() ||
        !innovation.allFinite()) {
      return std::nullopt;
    }
    Eigen::MatrixXd innovation_inverse =
        innovation_ldlt.solve(Eigen::MatrixXd::Identity(innovation.rows(), innovation.cols()));
    if (!innovation_inverse.allFinite()) {
      return std::nullopt;
    }

    Eigen::MatrixXd gain =
        hypothesis.predicted_covariance * observation.transpose() * innovation_inverse;
    if (!gain.allFinite()) {
      return std::nullopt;
    }
    return gain;
  }

  /**
   * @brief Initialize missing hypothesis extents from the configured prior.
   *
   * Updates working hypotheses in place and throws if the extent prior is invalid.
   */
  void InitializeExtents() {
    constexpr double dimension = static_cast<double>(MotionModel::measurement_size);
    if (!(extent_prior_degrees_of_freedom_ > dimension + 1.0) || !(extent_prior_mean_ > 0.0) ||
        !std::isfinite(extent_prior_mean_) || !std::isfinite(extent_prior_degrees_of_freedom_)) {
      throw std::invalid_argument("GGIW extent prior parameters are invalid");
    }

    for (auto& hypothesis : this->working_hypotheses_) {
      if (!hypothesis.extent.has_value()) {
        hypothesis.extent =
            ExtentState{extent_prior_mean_ * (extent_prior_degrees_of_freedom_ - dimension - 1.0) *
                            ExtentMatrix::Identity(),
                        extent_prior_degrees_of_freedom_};
      }
    }
  }

  /**
   * @brief Compute extent statistics from the measurements in one cell.
   * @param[in] measurements Measurements used to estimate the cell extent.
   * @param[in] cell_indices Indices of measurements belonging to the cell.
   * @return The scatter and count update, or no value when fewer than two
   *         measurements are available.
   *
   * @throws std::invalid_argument If a selected measurement is non-finite.
   * @throws std::runtime_error If the scatter eigendecomposition fails.
   */
  std::optional<ExtentMeasurementUpdate> MakeExtentMeasurementUpdate(
      const std::vector<Measurement>& measurements, const std::vector<size_t>& cell_indices) const {
    if (cell_indices.size() < 2u) {
      return std::nullopt;
    }

    MeasurementVector mean = MeasurementVector::Zero();
    ExtentMatrix mean_noise = ExtentMatrix::Zero();
    for (const size_t index : cell_indices) {
      const auto& measurement = measurements.at(index);
      if (!measurement.value.allFinite() || !measurement.covariance.allFinite()) {
        throw std::invalid_argument("GGIW extent update received a non-finite measurement");
      }
      mean += measurement.value;
      mean_noise += measurement.covariance;
    }
    const double count = static_cast<double>(cell_indices.size());
    mean /= count;
    mean_noise /= count;

    ExtentMatrix scatter = ExtentMatrix::Zero();
    for (const size_t index : cell_indices) {
      const auto residual = measurements.at(index).value - mean;
      scatter.noalias() += residual * residual.transpose();
    }
    scatter -= static_cast<double>(cell_indices.size() - 1u) * mean_noise;
    scatter = 0.5 * (scatter + scatter.transpose());

    Eigen::SelfAdjointEigenSolver<ExtentMatrix> solver(scatter);
    if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite() ||
        !solver.eigenvectors().allFinite()) {
      throw std::runtime_error("Failed to compute GGIW extent measurement scatter");
    }
    const ExtentMatrix corrected_scatter = solver.eigenvectors() *
                                           solver.eigenvalues().cwiseMax(0.0).asDiagonal() *
                                           solver.eigenvectors().transpose();

    return ExtentMeasurementUpdate{corrected_scatter, count};
  }

  /**
   * @brief Apply extent statistics to a hypothesis in place.
   * @param[in,out] hypothesis Hypothesis whose extent is updated.
   * @param[in] update Extent scatter and measurement count to apply.
   *
   * @throws std::logic_error If the hypothesis extent was not initialized.
   */
  void ApplyExtentUpdate(PhdHypothesis& hypothesis, const ExtentMeasurementUpdate& update) const {
    if (!hypothesis.extent.has_value()) {
      throw std::logic_error("GGIW extent was not initialized before measurement update");
    }
    hypothesis.extent->scale_matrix += update.scatter;
    hypothesis.extent->degrees_of_freedom += update.measurement_count;
  }

  /**
   * @brief Rebuild the measurement partitions using the configured partitioners.
   * @param[in] measurements Measurements to partition.
   *
   * Replaces the stored partition indices in place.
   */
  void MakePartitioning(const std::vector<Measurement>& measurements) {
    partition_indices_.clear();

    for (const auto& partitioner : partitioners_) {
      const auto calibration = partitioner->SetCalibrations("max_distance", max_distance_);
      if (!calibration) {
        throw std::logic_error("Failed to configure distance partitioner: " + calibration.error());
      }
      const auto& indices = partitioner->Partition(measurements);
      partition_indices_.push_back(indices);
    }
  }

  using StackedMeasurement =
      std::tuple<Eigen::VectorXd, Eigen::VectorXd, Eigen::MatrixXd, Eigen::MatrixXd>;

  /**
   * @brief Build stacked measurement, mean, innovation, and noise values for a cell.
   * @param[in] measurements Measurements to stack.
   * @param[in] cell_indices Indices of measurements belonging to the cell.
   * @param[in] hypothesis Hypothesis providing the predicted state and covariance.
   * @return The stacked values, or no value if the resulting measurement or
   *         covariance contains non-finite values.
   */
  std::optional<StackedMeasurement> MakeStackedMeasurement(
      const std::vector<Measurement>& measurements, const std::vector<size_t>& cell_indices,
      const PhdHypothesis& hypothesis) const {
    constexpr Eigen::Index measurement_size = MotionModel::measurement_size;
    const Eigen::Index count = static_cast<Eigen::Index>(cell_indices.size());
    const Eigen::Index stacked_size = count * measurement_size;

    Eigen::VectorXd stacked_measurement(stacked_size);
    Eigen::VectorXd stacked_mean(stacked_size);
    Eigen::MatrixXd stacked_innovation = Eigen::MatrixXd::Zero(stacked_size, stacked_size);
    Eigen::MatrixXd stacked_measurement_noise = Eigen::MatrixXd::Zero(stacked_size, stacked_size);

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
          measurement_noise.cols() != measurement_size || !measurement_noise.allFinite()) {
        measurement_noise = Eigen::MatrixXd::Identity(measurement_size, measurement_size) * 1.0e-9;
      }
      for (Eigen::Index j = 0; j < count; ++j) {
        const Eigen::Index column_offset = j * measurement_size;
        stacked_innovation.block(offset, column_offset, measurement_size, measurement_size) =
            predicted_measurement_covariance;
      }
      stacked_innovation.block(offset, offset, measurement_size, measurement_size) =
          predicted_measurement_covariance + measurement_noise;
      stacked_measurement_noise.block(offset, offset, measurement_size, measurement_size) =
          measurement_noise;
    }

    if (!stacked_measurement.allFinite() || !stacked_mean.allFinite() ||
        !stacked_innovation.allFinite()) {
      return std::nullopt;
    }
    return StackedMeasurement{stacked_measurement, stacked_mean, stacked_innovation,
                              stacked_measurement_noise};
  }

  /**
   * @brief Evaluate the log-density of a multivariate normal distribution.
   * @param[in] value Measurement vector at which to evaluate the density.
   * @param[in] mean Mean of the distribution.
   * @param[in] covariance Covariance matrix of the distribution.
   * @return The log-density, or no value if the inputs or factorization are invalid.
   */
  static std::optional<double> LogNormPdfDynamic(const Eigen::VectorXd& value,
                                                 const Eigen::VectorXd& mean,
                                                 const Eigen::MatrixXd& covariance) {
    if (value.size() != mean.size() || covariance.rows() != covariance.cols() ||
        covariance.rows() != value.size() || !value.allFinite() || !mean.allFinite() ||
        !covariance.allFinite()) {
      return std::nullopt;
    }

    Eigen::LLT<Eigen::MatrixXd> factorization(covariance);
    if (factorization.info() != Eigen::Success) {
      return std::nullopt;
    }

    const Eigen::VectorXd difference = value - mean;
    const Eigen::VectorXd solved = factorization.solve(difference);
    if (!solved.allFinite()) {
      return std::nullopt;
    }
    const double log_determinant =
        2.0 * factorization.matrixL().toDenseMatrix().diagonal().array().log().sum();
    const double exponent =
        -0.5 * (static_cast<double>(value.size()) * std::log(2.0 * std::numbers::pi) +
                log_determinant + difference.dot(solved));
    if (!std::isfinite(exponent)) {
      return std::nullopt;
    }
    return exponent;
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
  double extent_prior_mean_ = 0.5;  ///< [m^2] Prior expected measurement spread per axis
  double extent_prior_degrees_of_freedom_ = static_cast<double>(MotionModel::measurement_size + 3u);
};
};  //  namespace mot

#endif  //  PHD_INCLUDE_GGIW_PHD_HPP_
