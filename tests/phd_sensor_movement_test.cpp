#include <numbers>

#include "birth_model_dummy.hpp"
#include "cv_gm_phd.hpp"
#include "gtest/gtest.h"
#include "phd.hpp"

namespace {
using TestPhd = mot::Phd<gm_phd_example::CvMotionModel, mot::BirthModelDummy>;

class SensorMovementTestPhd : public TestPhd {
 public:
  using StateVector = TestPhd::StateVector;
  using StateMatrix = TestPhd::StateMatrix;
  using PhdHypothesis = TestPhd::PhdHypothesis;
  using Measurement = TestPhd::Measurement;
  using Object = TestPhd::Object;

  void AddEstimate(const StateVector& state, const StateMatrix& covariance) {
    PhdHypothesis hypothesis;
    hypothesis.state = state;
    hypothesis.covariance = covariance;
    this->working_hypotheses_.push_back(hypothesis);
    Object object;
    object.value = state;
    object.covariance = covariance;
    this->objects_.push_back(object);
  }

  const PhdHypothesis& GetEstimate() const { return this->working_hypotheses_.front(); }

 protected:
  void MakeMeasurementUpdate(const std::vector<Measurement>&) override {}
};
}  // namespace

TEST(PhdSensorMovementTests, TransformsStateAndPropagatesStateAndSensorCovariance) {
  SensorMovementTestPhd phd;
  SensorMovementTestPhd::StateVector state;
  state << 12.0, 4.0, 5.0, 6.0;

  SensorMovementTestPhd::StateMatrix covariance = SensorMovementTestPhd::StateMatrix::Zero();
  covariance.diagonal() << 1.0, 4.0, 9.0, 16.0;
  phd.AddEstimate(state, covariance);

  mot::SensorPoseVector sensor_pose_delta;
  sensor_pose_delta << 10.0, 2.0, std::numbers::pi / 2.0;
  mot::SensorPoseMatrix sensor_pose_delta_covariance = mot::SensorPoseMatrix::Zero();
  sensor_pose_delta_covariance.diagonal() << 0.1, 0.2, 0.01;

  phd.MoveSensor(sensor_pose_delta, sensor_pose_delta_covariance);

  const auto& estimate = phd.GetEstimate();
  EXPECT_NEAR(estimate.state(0), 3.0, 1e-12);
  EXPECT_NEAR(estimate.state(1), 6.0, 1e-12);
  EXPECT_NEAR(estimate.state(2), -2.0, 1e-12);
  EXPECT_NEAR(estimate.state(3), -4.0, 1e-12);

  EXPECT_NEAR(estimate.covariance(0, 0), 9.24, 1e-12);
  EXPECT_NEAR(estimate.covariance(1, 1), 16.16, 1e-12);
  EXPECT_NEAR(estimate.covariance(2, 2), 1.19, 1e-12);
  EXPECT_NEAR(estimate.covariance(3, 3), 4.36, 1e-12);
  EXPECT_NEAR(estimate.covariance(0, 2), 0.06, 1e-12);

  const auto& object = phd.GetObjects().front();
  EXPECT_NEAR(object.value(0), estimate.state(0), 1e-12);
  EXPECT_NEAR(object.value(1), estimate.state(1), 1e-12);
  EXPECT_NEAR(object.value(2), estimate.state(2), 1e-12);
  EXPECT_NEAR(object.value(3), estimate.state(3), 1e-12);
  EXPECT_TRUE(object.covariance.isApprox(estimate.covariance, 1e-12));
}
