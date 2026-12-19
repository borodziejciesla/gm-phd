#ifndef GM_PHD_INCLUDE_EXTENT_HPP_
#define GM_PHD_INCLUDE_EXTENT_HPP_

#include <cstddef>

#include <Eigen/Dense>

namespace mot {
template <size_t dimension>
struct InverseWishartExtent {
  using Matrix = Eigen::Matrix<double, dimension, dimension>;

  // Parameters of X ~ IW(degrees_of_freedom, scale_matrix).
  Matrix scale_matrix = Matrix::Identity();
  double degrees_of_freedom = static_cast<double>(dimension + 3u);
};

struct ObjectExtent {
  // Posterior expected measurement-source covariance and equivalent rectangle dimensions.
  Eigen::Matrix2d covariance = Eigen::Matrix2d::Zero();
  double length = 0.0;
  double width = 0.0;
  double orientation = 0.0;
  double degrees_of_freedom = 0.0;
};
}  // namespace mot

#endif  // GM_PHD_INCLUDE_EXTENT_HPP_
