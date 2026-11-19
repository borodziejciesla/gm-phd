#ifndef PHD_INCLUDE_PARTITIONER_BASE_HPP_
#define PHD_INCLUDE_PARTITIONER_BASE_HPP_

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
 * @tparam HypothesisType - The type of hypothesis used in the partitioning algorithm. This should
 * be a class that represents a potential target with its state, covariance and weight, and should
 * provide the necessary methods for accessing and manipulating these properties.
 */

}  //  namespace mot

#endif  // PHD_INCLUDE_PARTITIONER_BASE_HPP_