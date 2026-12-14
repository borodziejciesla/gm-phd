#include <algorithm>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "birth_model_base.hpp"
#include "cv_motion_model.hpp"
#include "ggiw_phd.hpp"
#include "matplotlibcpp.hpp"
#include "ospa.hpp"

namespace {
namespace plt = matplotlibcpp;

using MotionModel = mot::CvMotionModel;
using Measurement = mot::ValueWithCovariance<MotionModel::measurement_size>;

constexpr size_t scan_count = 250u;
constexpr double dt = 0.1;
constexpr double simulation_duration = static_cast<double>(scan_count) * dt;
constexpr double ospa_cutoff = 10.0;
constexpr double ospa_order = 2.0;

class MeasurementBirthModel : public mot::BirthModelBase<MotionModel> {
 protected:
  ModelHypothesis PredictBirthHypothesisFromMeasurement(
      const Measurement& measurement) override {
    ModelHypothesis hypothesis;
    hypothesis.weight = 0.02;
    hypothesis.state(0) = measurement.value(0);
    hypothesis.state(2) = measurement.value(1);
    hypothesis.covariance.diagonal() << 1.0, 4.0, 1.0, 4.0;
    return hypothesis;
  }

  ModelHypothesis PredictBirthHypothesis() override { return {}; }
  size_t PredictBirthHypothesesCount() override { return 0u; }
};

using Filter = mot::GgiwPhd<MotionModel, MeasurementBirthModel>;

struct ExtendedObject {
  size_t first_scan;
  size_t last_scan;
  double x;
  double y;
  double vx;
  double vy;
  double semi_axis_x;
  double semi_axis_y;
};

struct ScanData {
  std::vector<Measurement> measurements;
  std::vector<Measurement> truth;
};

struct ExperimentResult {
  std::vector<std::vector<Filter::Object>> estimates;
  std::vector<std::vector<Measurement>> truth;
  std::vector<std::vector<Measurement>> measurements;
  std::vector<double> object_counts;
  std::vector<double> truth_object_counts;
  std::vector<double> weights_sum;
  std::vector<double> ospa_scores;
};

const std::vector<ExtendedObject>& GetExtendedObjects() {
  static const std::vector<ExtendedObject> objects = {
      {0u, 249u, -10.0, -8.0, 1.2, 0.85, 1.0, 0.55},
      {0u, 249u, 10.0, 8.0, -1.2, -1.07, 0.75, 0.9},
      {35u, 220u, -15.0, 18.0, 1.2, 0.0, 0.85, 0.65},
      {35u, 220u, 15.0, 23.0, -1.2, -0.4, 0.65, 1.0},
      {25u, 160u, -18.0, 20.0, 0.4, -0.4, 0.8, 0.6},
      {90u, 249u, 18.0, -20.0, -0.35, 0.35, 0.7, 0.75},
  };
  return objects;
}

ScanData GenerateMeasurements(const size_t scan, std::mt19937& random_engine) {
  constexpr size_t points_per_object = 8u;
  constexpr double sensor_noise_stddev = 0.2;
  std::normal_distribution<double> unit_normal(0.0, 1.0);
  ScanData scan_data;
  scan_data.measurements.reserve(GetExtendedObjects().size() * points_per_object);
  scan_data.truth.reserve(GetExtendedObjects().size());

  for (const auto& object : GetExtendedObjects()) {
    if (scan < object.first_scan || scan > object.last_scan) {
      continue;
    }
    const double elapsed =
        static_cast<double>(scan - object.first_scan) * dt;
    const double center_x = object.x + object.vx * elapsed;
    const double center_y = object.y + object.vy * elapsed;
    Measurement truth;
    truth.value << center_x, center_y;
    scan_data.truth.push_back(truth);

    for (size_t point = 0u; point < points_per_object; ++point) {
      Measurement measurement;
      measurement.value << center_x + object.semi_axis_x * unit_normal(random_engine) +
                               sensor_noise_stddev * unit_normal(random_engine),
          center_y + object.semi_axis_y * unit_normal(random_engine) +
              sensor_noise_stddev * unit_normal(random_engine);
      measurement.covariance =
          sensor_noise_stddev * sensor_noise_stddev *
          decltype(measurement.covariance)::Identity();
      scan_data.measurements.push_back(measurement);
    }
  }
  return scan_data;
}

void PlotSeries(const std::vector<double>& x, const std::vector<double>& y,
                const std::string& label, const std::string& color,
                const std::string& marker = "", const std::string& line_style = "none") {
  std::map<std::string, std::string> style = {
      {"label", label}, {"color", color}, {"linestyle", line_style}};
  if (!marker.empty()) {
    style["marker"] = marker;
  }
  if (!plt::plot(x, y, style)) {
    throw std::runtime_error("Failed to add plot series: " + label);
  }
}

void SavePlot(const std::filesystem::path& output_path) {
  plt::legend();
  plt::save(output_path.string());
  std::cout << "Saved plot: " << output_path << '\n';
  plt::show();
  plt::close();
}

void SavePlots(const ExperimentResult& result) {
  const auto output_directory = std::filesystem::current_path() / "fig" / "ggiw";
  std::filesystem::create_directories(output_directory);

  std::vector<double> estimate_x;
  std::vector<double> estimate_y;
  std::vector<double> estimate_time;
  std::vector<double> truth_x;
  std::vector<double> truth_y;
  std::vector<double> truth_path_x;
  std::vector<double> truth_path_y;
  std::vector<double> truth_path_time;
  std::vector<double> measurement_x;
  std::vector<double> measurement_y;
  std::vector<double> measurement_time;
  std::vector<double> scan_times;
  scan_times.reserve(scan_count);
  const double separator = std::numeric_limits<double>::quiet_NaN();

  for (const auto& object : GetExtendedObjects()) {
    for (size_t scan = object.first_scan; scan <= object.last_scan; ++scan) {
      const double elapsed =
          static_cast<double>(scan - object.first_scan) * dt;
      truth_path_x.push_back(object.x + object.vx * elapsed);
      truth_path_y.push_back(object.y + object.vy * elapsed);
      truth_path_time.push_back(static_cast<double>(scan + 1u) * dt);
    }
    truth_path_x.push_back(separator);
    truth_path_y.push_back(separator);
    truth_path_time.push_back(separator);
  }

  for (size_t scan = 0u; scan < scan_count; ++scan) {
    const double time = static_cast<double>(scan + 1u) * dt;
    scan_times.push_back(time);
    for (const auto& object : result.estimates.at(scan)) {
      estimate_x.push_back(object.value(0));
      estimate_y.push_back(object.value(2));
      estimate_time.push_back(time);
    }
    for (const auto& object : result.truth.at(scan)) {
      truth_x.push_back(object.value(0));
      truth_y.push_back(object.value(1));
    }
    for (const auto& measurement : result.measurements.at(scan)) {
      measurement_x.push_back(measurement.value(0));
      measurement_y.push_back(measurement.value(1));
      measurement_time.push_back(time);
    }
  }

  plt::figure_size(1200, 780);
  plt::title("GGIW-PHD extended-object estimates and measurements");
  plt::xlabel("X [m]");
  plt::ylabel("Y [m]");
  PlotSeries(truth_path_x, truth_path_y, "Ground-truth paths", "red", "", "-");
  PlotSeries(estimate_x, estimate_y, "Estimated object centers", "blue", "+");
  PlotSeries(truth_x, truth_y, "Ground-truth centers", "red", "o");
  PlotSeries(measurement_x, measurement_y, "Extended-object measurements", "green", ".");
  SavePlot(output_directory / "positions_xy.png");

  plt::figure_size(1200, 780);
  plt::title("X coordinate over time");
  plt::xlabel("Time [s]");
  plt::ylabel("X [m]");
  PlotSeries(estimate_time, estimate_x, "Estimated centers", "blue", "+");
  PlotSeries(truth_path_time, truth_path_x, "Ground truth", "red", "", "-");
  PlotSeries(measurement_time, measurement_x, "Measurements", "green", ".");
  SavePlot(output_directory / "x_vs_time.png");

  plt::figure_size(1200, 780);
  plt::title("Y coordinate over time");
  plt::xlabel("Time [s]");
  plt::ylabel("Y [m]");
  PlotSeries(estimate_time, estimate_y, "Estimated centers", "blue", "+");
  PlotSeries(truth_path_time, truth_path_y, "Ground truth", "red", "", "-");
  PlotSeries(measurement_time, measurement_y, "Measurements", "green", ".");
  SavePlot(output_directory / "y_vs_time.png");

  plt::figure_size(1200, 780);
  plt::title("Extracted object count vs ground truth");
  plt::xlabel("Time [s]");
  plt::ylabel("Object count [-]");
  PlotSeries(scan_times, result.object_counts, "Estimated objects", "blue", "o");
  PlotSeries(scan_times, result.truth_object_counts, "Ground truth", "red", "", "-");
  SavePlot(output_directory / "object_count.png");

  plt::figure_size(1200, 780);
  plt::title("PHD weight sum vs ground-truth object count");
  plt::xlabel("Time [s]");
  plt::ylabel("Expected object count [-]");
  PlotSeries(scan_times, result.truth_object_counts, "Ground truth", "red", "", "--");
  PlotSeries(scan_times, result.weights_sum, "PHD weight sum", "blue", "o", "-");
  SavePlot(output_directory / "phd_weight_sum.png");

  plt::figure_size(1200, 780);
  plt::title("OSPA distance (c=10 m, p=2)");
  plt::xlabel("Time [s]");
  plt::ylabel("OSPA [m]");
  PlotSeries(scan_times, result.ospa_scores, "OSPA", "blue", "", "-");
  SavePlot(output_directory / "ospa.png");
}

}  // namespace

int main() {
  Filter filter;
  const auto calibration = filter.SetCalibrations(
      "pd", 0.9, "ps", 0.98, "kappa", 1.0e-3, "gamma", 8.0,
      "max_distance", 3.5, "truncation_threshold", 1.0e-4,
      "merging_threshold", 8.0, "extraction_threshold", 0.5);
  if (!calibration) {
    throw std::runtime_error("Failed to configure GGIW-PHD: " + calibration.error());
  }

  std::mt19937 random_engine(20261214u);
  ExperimentResult result;
  result.estimates.reserve(scan_count);
  result.truth.reserve(scan_count);
  result.measurements.reserve(scan_count);
  result.object_counts.reserve(scan_count);
  result.truth_object_counts.reserve(scan_count);
  result.weights_sum.reserve(scan_count);
  result.ospa_scores.reserve(scan_count);

  std::cout << "Running GGIW-PHD for " << simulation_duration << " s with "
            << GetExtendedObjects().size()
            << " scheduled extended objects (up to 8 detections per active object/scan)\n";
  for (size_t scan = 0u; scan < scan_count; ++scan) {
    auto scan_data = GenerateMeasurements(scan, random_engine);
    filter.Run(static_cast<double>(scan + 1u) * dt, scan_data.measurements);

    result.estimates.push_back(filter.GetObjects());
    result.truth.push_back(scan_data.truth);
    result.measurements.push_back(scan_data.measurements);
    result.object_counts.push_back(static_cast<double>(filter.GetObjects().size()));
    result.truth_object_counts.push_back(static_cast<double>(scan_data.truth.size()));
    result.weights_sum.push_back(filter.GetWeightsSum());

    std::vector<mot::OspaPosition> estimated_positions;
    estimated_positions.reserve(filter.GetObjects().size());
    for (const auto& object : filter.GetObjects()) {
      estimated_positions.push_back({object.value(0), object.value(2)});
    }
    std::vector<mot::OspaPosition> true_positions;
    true_positions.reserve(scan_data.truth.size());
    for (const auto& object : scan_data.truth) {
      true_positions.push_back({object.value(0), object.value(1)});
    }
    result.ospa_scores.push_back(
        mot::OspaDistance(estimated_positions, true_positions, ospa_cutoff, ospa_order));

    std::cout << "scan " << scan + 1u << ": " << scan_data.measurements.size()
              << " measurements, " << filter.GetObjects().size()
              << " extracted objects, OSPA " << result.ospa_scores.back() << " m\n";
  }

  const double mean_ospa =
      std::accumulate(result.ospa_scores.begin(), result.ospa_scores.end(), 0.0) /
      static_cast<double>(result.ospa_scores.size());
  std::cout << "Mean OSPA: " << mean_ospa << " m\n";
  SavePlots(result);
  return 0;
}
