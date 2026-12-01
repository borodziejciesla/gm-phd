#ifndef PHD_INCLUDE_PARTITIONER_BASE_HPP_
#define PHD_INCLUDE_PARTITIONER_BASE_HPP_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "calibrated_object.hpp"
#include "value_with_covariance.hpp"

namespace mot {
/**
 * @brief Base class for partitioning algorithms used in multi-object tracking.
 *
 * The PartitionerBase class provides a common interface for partitioning algorithms that are used
 * in multi-object tracking. Partitioning algorithms are responsible for dividing a set of
 * hypotheses into smaller subsets based on certain criteria, such as spatial proximity or
 * measurement association. The PartitionerBase class defines the basic structure and methods that
 * all partitioning algorithms should implement, allowing for flexibility and extensibility in the
 * design of multi-object tracking systems. Derived classes should implement the specific
 * partitioning logic based on the chosen criteria, while adhering to the interface defined by the
 * PartitionerBase class.
 * @tparam MeasurementSize - The size of the measurement vector used in the partitioning algorithm.
 * This should be a class that represents a potential target with its state, covariance and weight,
 * and should provide the necessary methods for accessing and manipulating these properties.
 */

template <size_t MeasurementSize>
class PartitionerBase : public CalibratedObject {
 public:
  using Measurement = ValueWithCovariance<MeasurementSize>;

 public:
  /**
   * @brief Constructor for the PartitionerBase class.
   *
   * This constructor initializes the partitioning algorithm and sets up any necessary data
   * structures or parameters. Derived classes can call this constructor to ensure that the base
   * class is properly initialized before implementing their specific partitioning logic.
   */
  PartitionerBase() : CalibratedObject() {}
  /**
   * @brief Virtual destructor for the PartitionerBase class.
   *
   * This destructor ensures that derived classes can be properly cleaned up when deleted through a
   * pointer to the base class. It is important to have a virtual destructor in base classes that
   * are intended to be inherited from, as it allows for proper resource management and prevents
   * memory leaks.
   */
  virtual ~PartitionerBase() = default;

  /**
   * @brief Pure virtual function to partition a set of hypotheses into smaller subsets.
   *
   * This function must be implemented by derived classes to provide the specific partitioning
   * logic based on the chosen criteria. The input is a vector of hypotheses, and the output is a
   * vector of vectors, where each inner vector represents a subset of hypotheses that have been
   * grouped together based on the partitioning criteria.
   *
   * @param measurements - A vector of measurements to be partitioned. Each measurement should be an
   * instance of the MeasurementType class, which represents a potential target with its state,
   * covariance, and weight.
   * @return A vector containing the indices of the partitioned subsets of hypotheses. Each index
   * corresponds to a subset of hypotheses that have been grouped together based on the partitioning
   * criteria. The size of the returned vector indicates the number of partitions created by the
   * partitioning algorithm.
   */
  virtual const std::vector<uint32_t>& Partition(const std::vector<Measurement>& measurements) = 0;

 protected:
  double CalculateDistance(const Measurement& a, const Measurement& b) const {
    // Calculate the Euclidean distance between two measurements
    const auto diff = a.value - b.value;
    return diff.norm();
  }

  void CalculateDistanceMatrix(const std::vector<Measurement>& measurements) {
    const auto num_measurements = measurements.size();
    distance_matrix_.resize(num_measurements, std::vector<double>(num_measurements, 0.0));

    for (size_t i = 0; i < num_measurements; ++i) {
      for (size_t j = i + 1; j < num_measurements; ++j) {
        const double distance = CalculateDistance(measurements[i], measurements[j]);
        distance_matrix_[i][j] = distance;
        distance_matrix_[j][i] = distance;  // Symmetric matrix
      }
    }
  }

  std::vector<uint32_t>
      partition_indices_;  ///< [N/A] Indices of the partitioned subsets of hypotheses, used for
                           ///< tracking the association between hypotheses and their
                           ///< corresponding partitions.
  uint32_t partition_count_ = 0;  ///< [N/A] Number of partitions created by the partitioning
                                  ///< algorithm, used for managing the partitioning process and
                                  ///< ensuring that the correct number of
                                  /// subsets is generated.
  std::vector<std::vector<double>>
      distance_matrix_;  ///< [N/A] A matrix to store the pairwise distances between measurements,
                         ///< used for calculating the spatial relationships between hypotheses and
                         ///< determining which hypotheses should be grouped together in the same
                         ///< partition.
};
}  //  namespace mot

#endif  // PHD_INCLUDE_PARTITIONER_BASE_HPP_