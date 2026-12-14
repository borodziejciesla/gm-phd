#include "distnce_partitioner.hpp"

#include "gtest/gtest.h"

namespace {
using TestMeasurement = mot::ValueWithCovariance<2u>;
using TestPartitioner = mot::DistancePartitioner<2u>;

TestMeasurement MakeMeasurement(const double x, const double y) {
  TestMeasurement measurement;
  measurement.value << x, y;
  return measurement;
}
}  // namespace

TEST(DistancePartitionerTests, GroupsMeasurementsByInclusiveEuclideanDistance) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 1.0).has_value());

  const std::vector<TestMeasurement> measurements = {
      MakeMeasurement(0.0, 0.0), MakeMeasurement(0.6, 0.8), MakeMeasurement(1.2, 1.6),
      MakeMeasurement(10.0, 0.0)};

  EXPECT_EQ(partitioner.Partition(measurements), (std::vector<uint32_t>{1u, 1u, 1u, 2u}));
}

TEST(DistancePartitionerTests, PlacesAllMeasurementsInOneCluster) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 10.0).has_value());

  const std::vector<TestMeasurement> measurements = {
      MakeMeasurement(0.0, 0.0), MakeMeasurement(3.0, 4.0), MakeMeasurement(6.0, 0.0)};

  EXPECT_EQ(partitioner.Partition(measurements), (std::vector<uint32_t>{1u, 1u, 1u}));
}

TEST(DistancePartitionerTests, ProducesMultipleIndependentClusters) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 1.0).has_value());

  const std::vector<TestMeasurement> measurements = {
      MakeMeasurement(0.0, 0.0),  MakeMeasurement(0.5, 0.0), MakeMeasurement(10.0, 0.0),
      MakeMeasurement(10.5, 0.0), MakeMeasurement(20.0, 0.0)};

  EXPECT_EQ(partitioner.Partition(measurements),
            (std::vector<uint32_t>{1u, 1u, 2u, 2u, 3u}));
}

TEST(DistancePartitionerTests, RecalculatesPartitionsForEachInput) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 1.0).has_value());

  const std::vector<TestMeasurement> nearby_measurements = {MakeMeasurement(0.0, 0.0),
                                                             MakeMeasurement(0.5, 0.0)};
  const auto nearby_partitions = partitioner.Partition(nearby_measurements);
  EXPECT_EQ(nearby_partitions, (std::vector<uint32_t>{1u, 1u}));

  const std::vector<TestMeasurement> distant_measurements = {MakeMeasurement(0.0, 0.0),
                                                              MakeMeasurement(5.0, 0.0)};
  EXPECT_EQ(partitioner.Partition(distant_measurements), (std::vector<uint32_t>{1u, 2u}));
}

TEST(DistancePartitionerTests, ResizesDistanceMatrixWhenMeasurementCountGrows) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 1.0).has_value());

  EXPECT_EQ(partitioner.Partition({MakeMeasurement(0.0, 0.0), MakeMeasurement(5.0, 0.0)}),
            (std::vector<uint32_t>{1u, 2u}));
  EXPECT_EQ(partitioner.Partition({MakeMeasurement(0.0, 0.0), MakeMeasurement(5.0, 0.0),
                                   MakeMeasurement(10.0, 0.0), MakeMeasurement(15.0, 0.0)}),
            (std::vector<uint32_t>{1u, 2u, 3u, 4u}));
}

TEST(DistancePartitionerTests, HandlesEmptyAndSingleMeasurementInputs) {
  TestPartitioner partitioner;
  ASSERT_TRUE(partitioner.SetCalibrations("max_distance", 1.0).has_value());

  EXPECT_TRUE(partitioner.Partition({}).empty());
  EXPECT_EQ(partitioner.Partition({MakeMeasurement(2.0, 3.0)}),
            (std::vector<uint32_t>{1u}));
}
