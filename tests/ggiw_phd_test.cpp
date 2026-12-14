#include "ggiw_phd.hpp"

#include "birth_model_dummy.hpp"
#include "cv_motion_model.hpp"
#include "gtest/gtest.h"

namespace {
using GgiwFilter = mot::GgiwPhd<mot::CvMotionModel, mot::BirthModelDummy>;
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
