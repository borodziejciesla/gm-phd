#ifndef MOT_INCLUDE_MOTION_MODEL_BASE_HPP_
#define MOT_INCLUDE_MOTION_MODEL_BASE_HPP_

#include <cstddef>

#include "helpers.hpp"
#include "hypothesis.hpp"

namespace mot {
// Shared compile-time dimensions and fixed-size types for static motion-model policies.
template <size_t StateSize, size_t MeasurementSize>
class MotionModelBase {
 public:
  static_assert(StateSize > 0u, "Motion models must have a non-empty state.");
  static_assert(MeasurementSize > 0u, "Motion models must have non-empty measurements.");

  static constexpr size_t state_size = StateSize;
  static constexpr size_t measurement_size = MeasurementSize;

  using StateVector = Vector<state_size>;
  using StateMatrix = Matrix<state_size>;
  using MeasurementVector = Vector<measurement_size>;
  using MeasurementMatrix = Matrix<measurement_size>;
  using Observer = ObservationMatrix<state_size, measurement_size>;
  using ModelHypothesis = Hypothesis<state_size, measurement_size>;
};
}  // namespace mot

#endif  // MOT_INCLUDE_MOTION_MODEL_BASE_HPP_
