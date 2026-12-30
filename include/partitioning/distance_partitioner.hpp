#ifndef PHD_INCLUDE_DISTANCE_PARTITIONER_HPP_
#define PHD_INCLUDE_DISTANCE_PARTITIONER_HPP_

#include <algorithm>

#include "partitioner_base.hpp"

namespace mot {
/**
 * @brief Partitioner that groups hypotheses based on their spatial distance.
 *
 * This partitioner implements a simple distance-based grouping algorithm, where hypotheses that are
 * spatially close to each other are grouped into the same partition. The distance metric used is
 * typically the Euclidean distance between the states of the hypotheses.
 */
template <size_t MeasurementSize>
class DistancePartitioner : public PartitionerBase<MeasurementSize> {
  using Base = PartitionerBase<MeasurementSize>;

 public:
  using Measurement = typename Base::Measurement;

  /**
   * @brief Constructor for the DistancePartitioner class.
   *
   * @param max_distance - The maximum distance threshold for grouping hypotheses.
   */
  DistancePartitioner() : PartitionerBase<MeasurementSize>() {
    this->RegisterCalibration("max_distance", this->max_distance_, 0.0,
                              std::numeric_limits<double>::max());
  }

  /**
   * @brief Partitions a set of hypotheses based on their spatial distance.
   *
   * @param measurements - A vector of measurements to be partitioned.
   * @return A vector of vectors containing the partitioned subsets of hypotheses.
   */
  const std::vector<uint32_t>& Partition(const std::vector<Measurement>& measurements) override {
    this->CalculateDistanceMatrix(measurements);

    // Initialize partition indices and count
    this->ResetPartitioner(measurements.size());

    // Partitioning logic based on distance
    for (auto i = 0u; i < measurements.size(); i++) {
      if (this->partition_indices_[i] == 0u) {
        this->partition_indices_[i] = cell_id_;
        findNeighbors(i, cell_id_);
        ++cell_id_;
        ++this->partition_count_;
      }
    }

    return this->partition_indices_;
  }

 private:
  void findNeighbors(const size_t i, const uint32_t cell_id) {
    for (auto j = 0u; j < this->distance_matrix_.size(); ++j) {
      if ((i != j) && (this->distance_matrix_[i][j] <= this->max_distance_) &&
          (this->partition_indices_[j] == 0u)) {
        this->partition_indices_[j] = cell_id;
        findNeighbors(j, cell_id);
      }
    }
  }

  void ResetPartitioner(const size_t num_measurements) {
    this->partition_indices_.clear();
    this->partition_indices_.resize(num_measurements);
    std::fill(this->partition_indices_.begin(), this->partition_indices_.end(), 0u);
    this->partition_count_ = 0u;
    cell_id_ = 1u;
  }

  double max_distance_ = 2.0;  ///< [N/A] The maximum distance threshold for grouping hypotheses.
  uint32_t cell_id_ = 1u;  ///< [N/A] The current cell ID used for partitioning hypotheses based on
                           ///< their spatial distance.
  std::vector<uint32_t>
      cell_number_;  ///< [N/A] A vector to store the cell numbers for each measurement
};
}  // namespace mot

#endif  // PHD_INCLUDE_DISTANCE_PARTITIONER_HPP_