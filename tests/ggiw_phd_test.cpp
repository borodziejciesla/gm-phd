#include <algorithm>
#include <array>
#include <cmath>

#include "ggiw_phd.hpp"

#include "birth_model_dummy.hpp"
#include "cv_gm_phd.hpp"
#include "gtest/gtest.h"

namespace {
using GgiwFilter = mot::GgiwPhd<gm_phd_example::CvMotionModel, mot::BirthModelDummy>;
using Measurement = GgiwFilter::Measurement;

Measurement MakeMeasurement(const double x, const double y) {
  Measurement measurement;
  measurement.value << x, y;
  measurement.covariance = decltype(measurement.covariance)::Identity();
  return measurement;
}
}  // namespace

TEST(GgiwPhdTests, ConstructorExposesGammaCalibration) {
  GgiwFilter filter;

  EXPECT_TRUE(filter.SetCalibrations("gamma", 2.0).has_value());
  EXPECT_DOUBLE_EQ(filter.GetCalibration<double>("gamma").value(), 2.0);
}

TEST(GgiwPhdTests, MissedDetectionProbabilityUsesMeasurementRate) {
  GgiwFilter filter;
  ASSERT_TRUE(filter.SetCalibrations("pd", 0.5, "gamma", 2.0).has_value());

  filter.Run(0.1, {});

  const double expected =
      0.5 * 0.8 * (1.0 - (1.0 - std::exp(-2.0)) * 0.5);
  EXPECT_NEAR(filter.GetWeightsSum(), expected, 1.0e-12);
}

TEST(GgiwPhdTests, HandlesEmptyMeasurements) {
  GgiwFilter filter;

  filter.Run(0.1, {});

  EXPECT_TRUE(filter.GetObjects().empty());
  EXPECT_TRUE(std::isfinite(filter.GetWeightsSum()));
}

TEST(GgiwPhdTests, UpdatesAClusterOfMeasurements) {
  GgiwFilter filter;
  filter.SetCalibrations("gamma", 2.0);
  filter.SetCalibrations("kappa", 1.0e-6);
  filter.SetCalibrations("max_distance", 10.0);

  const std::vector<Measurement> measurements = {
      MakeMeasurement(1.0, 1.0),
      MakeMeasurement(1.1, 0.9),
  };

  filter.Run(0.1, measurements);

  EXPECT_FALSE(filter.GetObjects().empty());
  EXPECT_TRUE(std::isfinite(filter.GetWeightsSum()));
  EXPECT_GT(filter.GetWeightsSum(), 0.0);
}

TEST(GgiwPhdTests, RetainsLargeMeasurementClusters) {
  for (const size_t measurement_count : {20u, 30u, 40u}) {
    SCOPED_TRACE(measurement_count);
    GgiwFilter filter;
    std::vector<Measurement> measurements;
    measurements.reserve(measurement_count);
    for (size_t index = 0u; index < measurement_count; ++index) {
      measurements.push_back(MakeMeasurement(0.01 * static_cast<double>(index), 0.0));
    }

    filter.Run(0.1, measurements);

    EXPECT_FALSE(filter.GetObjects().empty());
    EXPECT_TRUE(std::isfinite(filter.GetWeightsSum()));
  }
}

TEST(GgiwPhdTests, ExtractedObjectsExposeUpdatedDimensions) {
  GgiwFilter filter;
  ASSERT_TRUE(filter.SetCalibrations("gamma", 8.0, "kappa", 1.0e-4, "max_distance", 5.0,
                                     "truncation_threshold", 1.0e-6,
                                     "extraction_threshold", 0.0));

  const std::vector<std::array<double, 2>> points = {
      {-1.0, -0.5}, {-1.0 / 3.0, -0.5}, {1.0 / 3.0, -0.5}, {1.0, -0.5},
      {1.0, 0.5},   {1.0 / 3.0, 0.5},   {-1.0 / 3.0, 0.5}, {-1.0, 0.5}};
  std::vector<Measurement> measurements;
  for (const auto& point : points) {
    auto measurement = MakeMeasurement(point[0], point[1]);
    measurement.covariance = 0.01 * decltype(measurement.covariance)::Identity();
    measurements.push_back(measurement);
  }

  filter.Run(0.1, measurements);

  const auto& objects = filter.GetObjects();
  ASSERT_FALSE(objects.empty());
  const auto has_updated_extent = std::any_of(
      objects.begin(), objects.end(), [](const auto& object) {
        return object.extent.has_value() && object.extent->degrees_of_freedom > 5.0 &&
               std::isfinite(object.extent->length) &&
               std::isfinite(object.extent->width) && object.extent->length > 0.0 &&
               object.extent->width > 0.0 &&
               object.extent->length > object.extent->width;
      });
  EXPECT_TRUE(has_updated_extent);

  const auto max_degrees_of_freedom = [](const auto& estimates) {
    double maximum = 0.0;
    for (const auto& object : estimates) {
      if (object.extent.has_value()) {
        maximum = std::max(maximum, object.extent->degrees_of_freedom);
      }
    }
    return maximum;
  };
  const double first_scan_dof = max_degrees_of_freedom(objects);

  filter.Run(0.2, measurements);

  EXPECT_GT(max_degrees_of_freedom(filter.GetObjects()), first_scan_dof);
}
