#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "cv_gm_phd.hpp"
#include "filter_factory.hpp"
#include "matplotlibcpp.hpp"
#include "ospa.hpp"

namespace plt = matplotlibcpp;

namespace {
constexpr size_t scan_count = 240u;
constexpr double dt = 0.1;
constexpr double clutter_limit = 20.0;
constexpr double measurement_noise_std = 0.3;
constexpr double ospa_cutoff = 10.0;
constexpr double ospa_order = 2.0;
constexpr unsigned int random_seed = 20261201u;

using Filter = gm_phd_example::GmPhdCv;
using Measurements = std::vector<Filter::Measurement>;
using Point = std::array<double, 2u>;

struct SensorPose {
  double x;
  double y;
  double yaw;
};

struct Simulation {
  std::vector<SensorPose> sensor_poses;
  std::vector<Measurements> measurements;
  std::vector<std::vector<Point>> truth;
  std::vector<std::vector<Point>> target_detections;
  std::vector<std::vector<Point>> clutter;
};

struct ExperimentResult {
  std::vector<std::vector<Filter::Object>> objects_by_scan;
  std::vector<int> object_count;
  std::vector<int> truth_object_count;
  std::vector<double> detection_count;
  std::vector<double> processing_time_ms;
  std::vector<double> weights_sum;
  std::vector<double> ospa_scores;
};

struct EstimatedTrajectory {
  std::vector<double> time;
  std::vector<double> x;
  std::vector<double> y;
  size_t last_scan;
};

Point SensorToGlobal(const Point& point, const SensorPose& pose) {
  const auto cos_yaw = std::cos(pose.yaw);
  const auto sin_yaw = std::sin(pose.yaw);
  return {pose.x + cos_yaw * point[0] - sin_yaw * point[1],
          pose.y + sin_yaw * point[0] + cos_yaw * point[1]};
}

Point GlobalToSensor(const Point& point, const SensorPose& pose) {
  const auto dx = point[0] - pose.x;
  const auto dy = point[1] - pose.y;
  const auto cos_yaw = std::cos(pose.yaw);
  const auto sin_yaw = std::sin(pose.yaw);
  return {cos_yaw * dx + sin_yaw * dy, -sin_yaw * dx + cos_yaw * dy};
}

SensorPose GetSensorPose(const double time) {
  constexpr double forward_speed = 0.3;
  constexpr double lateral_amplitude = 4.0;
  constexpr double lateral_frequency = 0.08;
  const auto x = forward_speed * time;
  const auto y = lateral_amplitude * std::sin(lateral_frequency * time);
  const auto velocity_y =
      lateral_amplitude * lateral_frequency * std::cos(lateral_frequency * time);
  return {x, y, std::atan2(velocity_y, forward_speed)};
}

Simulation GenerateSimulation() {
  struct Target {
    Point initial_position;
    Point velocity;
  };
  constexpr std::array<Target, 3u> targets = {Target{{-14.0, -9.0}, {0.9, 0.2}},
                                              Target{{16.0, 11.0}, {-0.55, -0.1}},
                                              Target{{-6.0, 15.0}, {0.25, -0.55}}};

  std::mt19937 random_engine(random_seed);
  std::normal_distribution<double> measurement_noise(0.0, measurement_noise_std);
  std::uniform_real_distribution<double> clutter_position(-clutter_limit, clutter_limit);
  std::poisson_distribution<size_t> clutter_count(6.0);
  const auto draw = [&random_engine](auto& distribution) { return distribution(random_engine); };

  Simulation simulation;
  simulation.sensor_poses.reserve(scan_count);
  simulation.measurements.resize(scan_count);
  simulation.truth.resize(scan_count);
  simulation.target_detections.resize(scan_count);
  simulation.clutter.resize(scan_count);

  for (size_t scan = 0u; scan < scan_count; ++scan) {
    const auto time = static_cast<double>(scan + 1u) * dt;
    const auto pose = GetSensorPose(time);
    simulation.sensor_poses.push_back(pose);

    for (const auto& target : targets) {
      const Point global_position = {target.initial_position[0] + target.velocity[0] * time,
                                     target.initial_position[1] + target.velocity[1] * time};
      simulation.truth[scan].push_back(global_position);

      const auto local_position = GlobalToSensor(global_position, pose);
      Filter::Measurement measurement;
      measurement.value << local_position[0] + draw(measurement_noise),
          local_position[1] + draw(measurement_noise);
      measurement.covariance = 0.09 * Filter::MeasurementMatrix::Identity();
      simulation.measurements[scan].push_back(measurement);
      simulation.target_detections[scan].push_back(
          SensorToGlobal({measurement.value(0u), measurement.value(1u)}, pose));
    }

    for (size_t index = 0u; index < draw(clutter_count); ++index) {
      Filter::Measurement measurement;
      measurement.value << draw(clutter_position), draw(clutter_position);
      measurement.covariance = 0.09 * Filter::MeasurementMatrix::Identity();
      simulation.measurements[scan].push_back(measurement);
      simulation.clutter[scan].push_back(
          SensorToGlobal({measurement.value(0u), measurement.value(1u)}, pose));
    }
  }
  return simulation;
}

Filter::Object ObjectToGlobal(const Filter::Object& object, const SensorPose& pose) {
  Filter::Object global_object = object;
  const auto cos_yaw = std::cos(pose.yaw);
  const auto sin_yaw = std::sin(pose.yaw);
  const auto local_x = object.value(0u);
  const auto local_vx = object.value(1u);
  const auto local_y = object.value(2u);
  const auto local_vy = object.value(3u);

  global_object.value(0u) = pose.x + cos_yaw * local_x - sin_yaw * local_y;
  global_object.value(1u) = cos_yaw * local_vx - sin_yaw * local_vy;
  global_object.value(2u) = pose.y + sin_yaw * local_x + cos_yaw * local_y;
  global_object.value(3u) = sin_yaw * local_vx + cos_yaw * local_vy;

  Filter::StateMatrix rotation = Filter::StateMatrix::Zero();
  rotation(0u, 0u) = cos_yaw;
  rotation(0u, 2u) = -sin_yaw;
  rotation(1u, 1u) = cos_yaw;
  rotation(1u, 3u) = -sin_yaw;
  rotation(2u, 0u) = sin_yaw;
  rotation(2u, 2u) = cos_yaw;
  rotation(3u, 1u) = sin_yaw;
  rotation(3u, 3u) = cos_yaw;
  global_object.covariance = rotation * object.covariance * rotation.transpose();
  return global_object;
}

ExperimentResult RunExperiment(const Simulation& simulation) {
  auto filter =
      mot::FilterFactory<gm_phd_example::CvMotionModel, gm_phd_example::CvBirthModel>::CreateFilter(
          mot::FilterType::GM_PHD);
  constexpr double clutter_intensity = 6.0 / (4.0 * clutter_limit * clutter_limit);
  const auto calibration = filter->SetCalibrations(
      "pd", 1.0, "ps", 0.95, "kappa", clutter_intensity, "truncation_threshold", 0.01,
      "merging_threshold", 4.0, "extraction_threshold", 0.5);
  if (!calibration) {
    throw std::runtime_error("Failed to set filter calibrations: " + calibration.error());
  }

  ExperimentResult result;
  result.objects_by_scan.reserve(scan_count);
  result.object_count.reserve(scan_count);
  result.truth_object_count.reserve(scan_count);
  result.detection_count.reserve(scan_count);
  result.processing_time_ms.reserve(scan_count);
  result.weights_sum.reserve(scan_count);
  result.ospa_scores.reserve(scan_count);
  const auto no_pose_uncertainty = mot::SensorPoseMatrix::Zero();

  for (size_t scan = 0u; scan < scan_count; ++scan) {
    const auto& current_pose = simulation.sensor_poses[scan];
    if (scan > 0u) {
      const auto& previous_pose = simulation.sensor_poses[scan - 1u];
      const auto global_dx = current_pose.x - previous_pose.x;
      const auto global_dy = current_pose.y - previous_pose.y;
      const auto cos_yaw = std::cos(previous_pose.yaw);
      const auto sin_yaw = std::sin(previous_pose.yaw);
      const auto yaw_delta = std::atan2(std::sin(current_pose.yaw - previous_pose.yaw),
                                        std::cos(current_pose.yaw - previous_pose.yaw));

      mot::SensorPoseVector sensor_pose_delta;
      sensor_pose_delta << cos_yaw * global_dx + sin_yaw * global_dy,
          -sin_yaw * global_dx + cos_yaw * global_dy, yaw_delta;
      filter->MoveSensor(sensor_pose_delta, no_pose_uncertainty);
    }

    const auto run_start = std::chrono::steady_clock::now();
    filter->Run(static_cast<double>(scan + 1u) * dt, simulation.measurements[scan]);
    const auto run_duration = std::chrono::steady_clock::now() - run_start;
    result.processing_time_ms.push_back(
        std::chrono::duration<double, std::milli>(run_duration).count());

    std::vector<Filter::Object> global_objects;
    global_objects.reserve(filter->GetObjects().size());
    std::vector<mot::OspaPosition> estimated_positions;
    estimated_positions.reserve(filter->GetObjects().size());
    for (const auto& object : filter->GetObjects()) {
      global_objects.push_back(ObjectToGlobal(object, current_pose));
      estimated_positions.push_back(
          {global_objects.back().value(0u), global_objects.back().value(2u)});
    }

    std::vector<mot::OspaPosition> truth_positions;
    truth_positions.reserve(simulation.truth[scan].size());
    for (const auto& point : simulation.truth[scan]) {
      truth_positions.push_back({point[0], point[1]});
    }

    result.objects_by_scan.push_back(std::move(global_objects));
    result.object_count.push_back(static_cast<int>(filter->GetObjects().size()));
    result.truth_object_count.push_back(static_cast<int>(truth_positions.size()));
    result.detection_count.push_back(static_cast<double>(simulation.measurements[scan].size()));
    result.weights_sum.push_back(filter->GetWeightsSum());
    result.ospa_scores.push_back(
        mot::OspaDistance(estimated_positions, truth_positions, ospa_cutoff, ospa_order));
  }
  return result;
}

std::vector<EstimatedTrajectory> BuildEstimatedTrajectories(
    const std::vector<std::vector<Filter::Object>>& objects_by_scan) {
  constexpr size_t max_missed_scans = 2u;
  constexpr double max_link_distance = 3.5;
  struct Candidate {
    double distance;
    size_t trajectory;
    size_t object;
  };

  std::vector<EstimatedTrajectory> trajectories;
  for (size_t scan = 0u; scan < objects_by_scan.size(); ++scan) {
    std::vector<Candidate> candidates;
    for (size_t trajectory = 0u; trajectory < trajectories.size(); ++trajectory) {
      const auto& previous = trajectories[trajectory];
      if (scan - previous.last_scan > max_missed_scans) {
        continue;
      }
      for (size_t object = 0u; object < objects_by_scan[scan].size(); ++object) {
        const auto& estimate = objects_by_scan[scan][object];
        const auto distance = std::hypot(estimate.value(0u) - previous.x.back(),
                                         estimate.value(2u) - previous.y.back());
        if (distance <= max_link_distance) {
          candidates.push_back({distance, trajectory, object});
        }
      }
    }
    std::sort(candidates.begin(), candidates.end(), [](const Candidate& lhs, const Candidate& rhs) {
      return lhs.distance < rhs.distance;
    });

    std::vector<bool> matched_trajectories(trajectories.size(), false);
    std::vector<bool> matched_objects(objects_by_scan[scan].size(), false);
    for (const auto& candidate : candidates) {
      if (matched_trajectories[candidate.trajectory] || matched_objects[candidate.object]) {
        continue;
      }
      auto& trajectory = trajectories[candidate.trajectory];
      const auto& estimate = objects_by_scan[scan][candidate.object];
      trajectory.time.push_back(static_cast<double>(scan + 1u) * dt);
      trajectory.x.push_back(estimate.value(0u));
      trajectory.y.push_back(estimate.value(2u));
      trajectory.last_scan = scan;
      matched_trajectories[candidate.trajectory] = true;
      matched_objects[candidate.object] = true;
    }

    for (size_t object = 0u; object < objects_by_scan[scan].size(); ++object) {
      if (matched_objects[object]) {
        continue;
      }
      const auto& estimate = objects_by_scan[scan][object];
      trajectories.push_back({{static_cast<double>(scan + 1u) * dt},
                              {estimate.value(0u)},
                              {estimate.value(2u)},
                              scan});
    }
  }
  return trajectories;
}

void AppendSeparated(const std::vector<EstimatedTrajectory>& trajectories, std::vector<double>& x,
                     std::vector<double>& y, std::vector<double>* time = nullptr) {
  const auto separator = std::numeric_limits<double>::quiet_NaN();
  for (const auto& trajectory : trajectories) {
    x.insert(x.end(), trajectory.x.begin(), trajectory.x.end());
    y.insert(y.end(), trajectory.y.begin(), trajectory.y.end());
    if (time != nullptr) {
      time->insert(time->end(), trajectory.time.begin(), trajectory.time.end());
      time->push_back(separator);
    }
    x.push_back(separator);
    y.push_back(separator);
  }
}

void PlotSeries(const std::vector<double>& x, const std::vector<double>& y,
                const std::string& label, const std::string& color, const std::string& marker = "",
                const std::string& line_style = "none") {
  std::map<std::string, std::string> style = {
      {"label", label}, {"color", color}, {"linestyle", line_style}};
  if (!marker.empty()) {
    style["marker"] = marker;
  }
  if (!plt::plot(x, y, style)) {
    throw std::runtime_error("Failed to add plot series: " + label);
  }
}

void SaveAndShow(const std::filesystem::path& output_path) {
  plt::legend();
  auto* pyplot = PyImport_ImportModule("matplotlib.pyplot");
  if (pyplot == nullptr) {
    PyErr_Print();
    throw std::runtime_error("Failed to load matplotlib.pyplot");
  }
  const auto path_string = output_path.string();
  auto* result = PyObject_CallMethod(pyplot, "savefig", "s", path_string.c_str());
  Py_DECREF(pyplot);
  if (result == nullptr) {
    PyErr_Print();
    throw std::runtime_error("Failed to save plot to " + path_string);
  }
  Py_DECREF(result);
  std::cout << "Saved plot: " << path_string << '\n';
  plt::show();
  plt::close();
}

void SavePlots(const Simulation& simulation, const ExperimentResult& result) {
  const auto output_directory = std::filesystem::current_path() / "fig" / "moving_sensor";
  std::filesystem::create_directories(output_directory);

  const auto estimated_trajectories = BuildEstimatedTrajectories(result.objects_by_scan);
  std::vector<double> estimated_x;
  std::vector<double> estimated_y;
  std::vector<double> estimated_time;
  AppendSeparated(estimated_trajectories, estimated_x, estimated_y, &estimated_time);

  std::vector<double> truth_x;
  std::vector<double> truth_y;
  std::vector<double> truth_time;
  for (size_t target = 0u; target < simulation.truth.front().size(); ++target) {
    for (size_t scan = 0u; scan < scan_count; ++scan) {
      truth_x.push_back(simulation.truth[scan][target][0]);
      truth_y.push_back(simulation.truth[scan][target][1]);
      truth_time.push_back(static_cast<double>(scan + 1u) * dt);
    }
    truth_x.push_back(std::numeric_limits<double>::quiet_NaN());
    truth_y.push_back(std::numeric_limits<double>::quiet_NaN());
    truth_time.push_back(std::numeric_limits<double>::quiet_NaN());
  }

  std::vector<double> detection_x;
  std::vector<double> detection_y;
  std::vector<double> detection_time;
  std::vector<double> clutter_x;
  std::vector<double> clutter_y;
  std::vector<double> host_x;
  std::vector<double> host_y;
  std::vector<double> host_time;
  for (size_t scan = 0u; scan < scan_count; ++scan) {
    const auto time = static_cast<double>(scan + 1u) * dt;
    for (const auto& point : simulation.target_detections[scan]) {
      detection_x.push_back(point[0]);
      detection_y.push_back(point[1]);
      detection_time.push_back(time);
    }
    for (const auto& point : simulation.clutter[scan]) {
      clutter_x.push_back(point[0]);
      clutter_y.push_back(point[1]);
    }
    host_x.push_back(simulation.sensor_poses[scan].x);
    host_y.push_back(simulation.sensor_poses[scan].y);
    host_time.push_back(time);
  }

  plt::figure_size(1200, 780);
  plt::title("Moving sensor: global trajectories and detections");
  plt::xlabel("Global X [m]");
  plt::ylabel("Global Y [m]");
  PlotSeries(estimated_x, estimated_y, "Estimated object trajectories", "blue", "+", "-");
  PlotSeries(truth_x, truth_y, "Ground truth trajectories", "red", "", "-");
  PlotSeries(detection_x, detection_y, "Target detections", "green", ".");
  PlotSeries(clutter_x, clutter_y, "Clutter detections", "magenta", "x");
  PlotSeries(host_x, host_y, "Host / sensor path", "black", "", "--");
  SaveAndShow(output_directory / "positions_xy.png");

  plt::figure_size(1200, 780);
  plt::title("Global X coordinate over time");
  plt::xlabel("Time [s]");
  plt::ylabel("Global X [m]");
  PlotSeries(estimated_time, estimated_x, "Estimated trajectories", "blue", "+", "-");
  PlotSeries(truth_time, truth_x, "Ground truth", "red", "", "-");
  PlotSeries(detection_time, detection_x, "Target detections", "green", ".");
  PlotSeries(host_time, host_x, "Host / sensor", "black", "", "--");
  SaveAndShow(output_directory / "x_vs_time.png");

  plt::figure_size(1200, 780);
  plt::title("Global Y coordinate over time");
  plt::xlabel("Time [s]");
  plt::ylabel("Global Y [m]");
  PlotSeries(estimated_time, estimated_y, "Estimated trajectories", "blue", "+", "-");
  PlotSeries(truth_time, truth_y, "Ground truth", "red", "", "-");
  PlotSeries(detection_time, detection_y, "Target detections", "green", ".");
  PlotSeries(host_time, host_y, "Host / sensor", "black", "", "--");
  SaveAndShow(output_directory / "y_vs_time.png");

  std::vector<double> scan_times;
  std::vector<double> scan_indices;
  scan_times.reserve(scan_count);
  scan_indices.reserve(scan_count);
  for (size_t scan = 0u; scan < scan_count; ++scan) {
    scan_times.push_back(static_cast<double>(scan + 1u) * dt);
    scan_indices.push_back(static_cast<double>(scan + 1u));
  }

  plt::figure_size(1200, 780);
  plt::title("Extracted object count vs ground truth");
  plt::xlabel("Time [s]");
  plt::ylabel("Object count [-]");
  PlotSeries(scan_times,
             std::vector<double>(result.object_count.begin(), result.object_count.end()),
             "Estimated objects", "blue", ".");
  PlotSeries(
      scan_times,
      std::vector<double>(result.truth_object_count.begin(), result.truth_object_count.end()),
      "Ground truth", "red", "", "-");
  SaveAndShow(output_directory / "object_count.png");

  plt::figure_size(1200, 780);
  plt::title("PHD weight sum vs ground truth object count");
  plt::xlabel("Time [s]");
  plt::ylabel("Expected object count [-]");
  PlotSeries(
      scan_times,
      std::vector<double>(result.truth_object_count.begin(), result.truth_object_count.end()),
      "Ground truth object count", "red", "", "--");
  PlotSeries(scan_times, result.weights_sum, "PHD weight sum", "blue", "o", "-");
  SaveAndShow(output_directory / "phd_weight_sum.png");

  plt::figure_size(1200, 780);
  plt::title("OSPA distance (c=10 m, p=2)");
  plt::xlabel("Time [s]");
  plt::ylabel("OSPA [m]");
  PlotSeries(scan_times, result.ospa_scores, "OSPA", "blue", "", "-");
  SaveAndShow(output_directory / "ospa.png");

  const std::vector<double> estimated_object_counts(result.object_count.begin(),
                                                    result.object_count.end());
  plt::figure_size(1200, 780);
  plt::title("GM-PHD execution time per scan (moving sensor)");
  plt::xlabel("Scan index [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(scan_indices, result.processing_time_ms, "Run time", "darkorange", ".", "-");
  SaveAndShow(output_directory / "runtime_per_scan.png");

  plt::figure_size(1200, 780);
  plt::title("GM-PHD execution time vs extracted object count");
  plt::xlabel("Extracted object count [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(estimated_object_counts, result.processing_time_ms, "Run time", "royalblue", ".");
  SaveAndShow(output_directory / "runtime_vs_objects.png");

  plt::figure_size(1200, 780);
  plt::title("GM-PHD execution time vs detections (moving sensor)");
  plt::xlabel("Total detections per scan [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(result.detection_count, result.processing_time_ms, "Run time", "seagreen", ".");
  SaveAndShow(output_directory / "runtime_vs_detections.png");
}
}  // namespace

int main() {
  const auto simulation = GenerateSimulation();
  const auto result = RunExperiment(simulation);
  const auto mean_ospa =
      std::accumulate(result.ospa_scores.begin(), result.ospa_scores.end(), 0.0) /
      result.ospa_scores.size();
  const double mean_run_time_ms =
      std::accumulate(result.processing_time_ms.begin(), result.processing_time_ms.end(), 0.0) /
      static_cast<double>(result.processing_time_ms.size());
  std::cout << "Moving-sensor run with " << scan_count << " scans\n"
            << "Mean OSPA (c=" << ospa_cutoff << " m, p=" << ospa_order << "): " << mean_ospa
            << " m\n"
            << "Mean filter Run time: " << mean_run_time_ms << " ms\n";
  SavePlots(simulation, result);
  return 0;
}
