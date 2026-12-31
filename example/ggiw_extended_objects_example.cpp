#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "birth_model_base.hpp"
#include "cv_gm_phd.hpp"
#include "ggiw_phd.hpp"
#include "matplotlibcpp.hpp"
#include "ospa.hpp"

namespace {
namespace plt = matplotlibcpp;

using MotionModel = gm_phd_example::CvMotionModel;
using Measurement = mot::ValueWithCovariance<MotionModel::measurement_size>;
using MeasurementBirthModel = gm_phd_example::CvBirthModel;

constexpr size_t scan_count = 250u;
constexpr size_t tuning_scan_count = 250u;
constexpr double dt = 0.1;
constexpr double simulation_duration = static_cast<double>(scan_count) * dt;
constexpr double ospa_cutoff = 10.0;
constexpr double ospa_order = 2.0;
constexpr double clutter_area_min = -20.0;
constexpr double clutter_area_max = 30.0;
constexpr double expected_clutter_count = 8.0;
constexpr double sensor_noise_stddev = 0.1;

// class MeasurementBirthModel : public gm_phd_example::BirthModelBase<MotionModel> {
//  protected:
//   ModelHypothesis PredictBirthHypothesisFromMeasurement(const Measurement& measurement) override
//   {
//     ModelHypothesis hypothesis;
//     hypothesis.weight = 0.02;
//     hypothesis.state(0) = measurement.value(0);
//     hypothesis.state(2) = measurement.value(1);
//     hypothesis.covariance.diagonal() << 1.0, 4.0, 1.0, 4.0;
//     return hypothesis;
//   }

//   ModelHypothesis PredictBirthHypothesis() override { return {}; }
//   size_t PredictBirthHypothesesCount() override { return 0u; }
// };

using Filter = mot::GgiwPhd<MotionModel, MeasurementBirthModel>;

struct FilterParameters {
  double pd = 0.9;
  double ps = 0.98;
  double kappa = expected_clutter_count /
                 ((clutter_area_max - clutter_area_min) * (clutter_area_max - clutter_area_min));
  double gamma = 8.0;
  double max_distance = 3.5;
  double truncation_threshold = 1.0e-4;
  double merging_threshold = 8.0;
  double extraction_threshold = 0.5;
};

struct ExtendedObject {
  size_t first_scan;
  size_t last_scan;
  double x;
  double y;
  double vx;
  double vy;
  double half_width;
  double half_height;
};

struct Rectangle {
  double center_x;
  double center_y;
  double half_width;
  double half_height;
  double angle;
};

struct ExtentEstimate {
  double center_x;
  double center_y;
  double half_length;
  double half_width;
  double angle;
};

std::array<std::array<double, 2>, 5> GetRectangleCorners(const Rectangle& rectangle) {
  const std::array<std::array<double, 2>, 5> local_corners = {{
      {-rectangle.half_width, -rectangle.half_height},
      {rectangle.half_width, -rectangle.half_height},
      {rectangle.half_width, rectangle.half_height},
      {-rectangle.half_width, rectangle.half_height},
      {-rectangle.half_width, -rectangle.half_height},
  }};
  const double cosine = std::cos(rectangle.angle);
  const double sine = std::sin(rectangle.angle);
  std::array<std::array<double, 2>, 5> corners;
  for (size_t corner = 0u; corner < corners.size(); ++corner) {
    const auto& local = local_corners[corner];
    corners[corner] = {rectangle.center_x + local[0] * cosine - local[1] * sine,
                       rectangle.center_y + local[0] * sine + local[1] * cosine};
  }
  return corners;
}

bool RectanglesOverlap(const Rectangle& first, const Rectangle& second) {
  const auto separated_on_axes_of = [&first, &second](const Rectangle& rectangle) {
    const double cosine = std::cos(rectangle.angle);
    const double sine = std::sin(rectangle.angle);
    const double center_delta_x = second.center_x - first.center_x;
    const double center_delta_y = second.center_y - first.center_y;
    const auto separates = [&](const double axis_x, const double axis_y) {
      const double first_radius =
          first.half_width *
              std::abs(std::cos(first.angle) * axis_x + std::sin(first.angle) * axis_y) +
          first.half_height *
              std::abs(-std::sin(first.angle) * axis_x + std::cos(first.angle) * axis_y);
      const double second_radius =
          second.half_width *
              std::abs(std::cos(second.angle) * axis_x + std::sin(second.angle) * axis_y) +
          second.half_height *
              std::abs(-std::sin(second.angle) * axis_x + std::cos(second.angle) * axis_y);
      return std::abs(center_delta_x * axis_x + center_delta_y * axis_y) >=
             first_radius + second_radius;
    };
    return separates(cosine, sine) || separates(-sine, cosine);
  };
  return !separated_on_axes_of(first) && !separated_on_axes_of(second);
}

struct ScanData {
  std::vector<Measurement> measurements;
  std::vector<Measurement> clutter;
  std::vector<Measurement> truth;
  std::vector<Rectangle> rectangles;
};

struct Simulation {
  std::vector<ScanData> scans;
};

struct ExperimentResult {
  std::vector<std::vector<Filter::Object>> estimates;
  std::vector<std::vector<Measurement>> truth;
  std::vector<std::vector<Measurement>> measurements;
  std::vector<std::vector<Measurement>> clutter;
  std::vector<std::vector<Rectangle>> rectangles;
  std::vector<std::vector<ExtentEstimate>> extent_estimates;
  std::vector<double> object_counts;
  std::vector<double> truth_object_counts;
  std::vector<double> detection_counts;
  std::vector<double> processing_time_ms;
  std::vector<double> weights_sum;
  std::vector<double> ospa_scores;
  double mean_ospa = 0.0;
};

const std::vector<ExtendedObject>& GetExtendedObjects() {
  static const std::vector<ExtendedObject> objects = {
      {0u, 249u, -10.0, -8.0, 1.2, 0.85, 1.0, 0.55},
      {0u, 249u, 10.0, 12.0, -1.2, -1.07, 0.9, 0.75},
      {35u, 220u, -15.0, 18.0, 1.2, 0.0, 0.85, 0.65},
      {35u, 220u, 15.0, 28.0, -1.2, -0.4, 1.0, 0.65},
      {25u, 160u, -18.0, 20.0, 0.4, -0.4, 0.8, 0.6},
      {90u, 249u, 18.0, -20.0, -0.35, 0.35, 0.75, 0.7},
  };
  return objects;
}

ScanData GenerateMeasurements(const size_t scan, std::mt19937& random_engine) {
  constexpr size_t points_per_object = 8u;
  std::normal_distribution<double> unit_normal(0.0, 1.0);
  std::uniform_real_distribution<double> unit_uniform(0.0, 1.0);
  std::uniform_real_distribution<double> clutter_position(clutter_area_min, clutter_area_max);
  std::poisson_distribution<size_t> clutter_count(expected_clutter_count);
  ScanData scan_data;
  scan_data.measurements.reserve(GetExtendedObjects().size() * points_per_object);
  scan_data.clutter.reserve(static_cast<size_t>(expected_clutter_count * 2.0));
  scan_data.truth.reserve(GetExtendedObjects().size());
  scan_data.rectangles.reserve(GetExtendedObjects().size());

  for (const auto& object : GetExtendedObjects()) {
    if (scan < object.first_scan || scan > object.last_scan) {
      continue;
    }
    const double elapsed = static_cast<double>(scan - object.first_scan) * dt;
    const double center_x = object.x + object.vx * elapsed;
    const double center_y = object.y + object.vy * elapsed;
    const double angle = std::atan2(object.vy, object.vx);
    const Rectangle rectangle{center_x, center_y, object.half_width, object.half_height, angle};
    for (const auto& other : scan_data.rectangles) {
      if (RectanglesOverlap(rectangle, other)) {
        throw std::runtime_error("Active ground-truth rectangles overlap at scan " +
                                 std::to_string(scan + 1u));
      }
    }
    scan_data.rectangles.push_back(rectangle);

    Measurement truth;
    truth.value << center_x, center_y;
    scan_data.truth.push_back(truth);

    const double perimeter = 4.0 * (object.half_width + object.half_height);
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    for (size_t point = 0u; point < points_per_object; ++point) {
      double distance = unit_uniform(random_engine) * perimeter;
      double boundary_x = 0.0;
      double boundary_y = 0.0;
      if (distance < 2.0 * object.half_width) {
        boundary_x = -object.half_width + distance;
        boundary_y = -object.half_height;
      } else {
        distance -= 2.0 * object.half_width;
        if (distance < 2.0 * object.half_height) {
          boundary_x = object.half_width;
          boundary_y = -object.half_height + distance;
        } else {
          distance -= 2.0 * object.half_height;
          if (distance < 2.0 * object.half_width) {
            boundary_x = object.half_width - distance;
            boundary_y = object.half_height;
          } else {
            distance -= 2.0 * object.half_width;
            boundary_x = -object.half_width;
            boundary_y = object.half_height - distance;
          }
        }
      }

      Measurement measurement;
      measurement.value << center_x + boundary_x * cosine - boundary_y * sine +
                               sensor_noise_stddev * unit_normal(random_engine),
          center_y + boundary_x * sine + boundary_y * cosine +
              sensor_noise_stddev * unit_normal(random_engine);
      measurement.covariance =
          sensor_noise_stddev * sensor_noise_stddev * decltype(measurement.covariance)::Identity();
      scan_data.measurements.push_back(measurement);
    }
  }

  for (size_t index = 0u; index < clutter_count(random_engine); ++index) {
    Measurement measurement;
    measurement.value << clutter_position(random_engine), clutter_position(random_engine);
    measurement.covariance =
        sensor_noise_stddev * sensor_noise_stddev * decltype(measurement.covariance)::Identity();
    scan_data.clutter.push_back(measurement);
    scan_data.measurements.push_back(measurement);
  }
  return scan_data;
}

Simulation GenerateSimulation(const unsigned int seed) {
  std::mt19937 random_engine(seed);
  Simulation simulation;
  simulation.scans.reserve(scan_count);
  for (size_t scan = 0u; scan < scan_count; ++scan) {
    simulation.scans.push_back(GenerateMeasurements(scan, random_engine));
  }
  return simulation;
}

ExperimentResult RunExperiment(const Simulation& simulation, const FilterParameters& parameters,
                               const bool print_scan_metrics = false,
                               const size_t scans_to_run = scan_count) {
  if (scans_to_run == 0u || scans_to_run > simulation.scans.size()) {
    throw std::invalid_argument("Experiment scan count is outside the simulation range");
  }

  Filter filter;
  const auto calibration = filter.SetCalibrations(
      "pd", parameters.pd, "ps", parameters.ps, "kappa", parameters.kappa, "gamma",
      parameters.gamma, "max_distance", parameters.max_distance, "truncation_threshold",
      parameters.truncation_threshold, "merging_threshold", parameters.merging_threshold,
      "extraction_threshold", parameters.extraction_threshold);
  if (!calibration) {
    throw std::runtime_error("Failed to configure GGIW-PHD: " + calibration.error());
  }

  ExperimentResult result;
  result.estimates.reserve(scans_to_run);
  result.truth.reserve(scans_to_run);
  result.measurements.reserve(scans_to_run);
  result.clutter.reserve(scans_to_run);
  result.rectangles.reserve(scans_to_run);
  result.extent_estimates.reserve(scans_to_run);
  result.object_counts.reserve(scans_to_run);
  result.truth_object_counts.reserve(scans_to_run);
  result.detection_counts.reserve(scans_to_run);
  result.processing_time_ms.reserve(scans_to_run);
  result.weights_sum.reserve(scans_to_run);
  result.ospa_scores.reserve(scans_to_run);

  for (size_t scan = 0u; scan < scans_to_run; ++scan) {
    const auto& scan_data = simulation.scans.at(scan);
    const auto run_start = std::chrono::steady_clock::now();
    filter.Run(static_cast<double>(scan + 1u) * dt, scan_data.measurements);
    const auto run_duration = std::chrono::steady_clock::now() - run_start;
    result.processing_time_ms.push_back(
        std::chrono::duration<double, std::milli>(run_duration).count());

    const auto& objects = filter.GetObjects();
    result.estimates.push_back(objects);
    result.truth.push_back(scan_data.truth);
    result.measurements.push_back(scan_data.measurements);
    result.clutter.push_back(scan_data.clutter);
    result.rectangles.push_back(scan_data.rectangles);
    std::vector<ExtentEstimate> extent_estimates;
    for (const auto& object : objects) {
      if (!object.extent.has_value()) {
        continue;
      }
      const auto& extent = *object.extent;
      extent_estimates.push_back({object.value(0), object.value(2), 0.5 * extent.length,
                                  0.5 * extent.width, extent.orientation});
    }
    result.extent_estimates.push_back(std::move(extent_estimates));
    result.object_counts.push_back(static_cast<double>(objects.size()));
    result.truth_object_counts.push_back(static_cast<double>(scan_data.truth.size()));
    result.detection_counts.push_back(static_cast<double>(scan_data.measurements.size()));
    result.weights_sum.push_back(filter.GetWeightsSum());

    std::vector<mot::OspaPosition> estimated_positions;
    estimated_positions.reserve(objects.size());
    for (const auto& object : objects) {
      estimated_positions.push_back({object.value(0), object.value(2)});
    }
    std::vector<mot::OspaPosition> true_positions;
    true_positions.reserve(scan_data.truth.size());
    for (const auto& object : scan_data.truth) {
      true_positions.push_back({object.value(0), object.value(1)});
    }
    result.ospa_scores.push_back(
        mot::OspaDistance(estimated_positions, true_positions, ospa_cutoff, ospa_order));

    if (print_scan_metrics) {
      std::cout << "scan " << scan + 1u << ": " << scan_data.measurements.size()
                << " measurements, " << objects.size() << " extracted objects, OSPA "
                << result.ospa_scores.back() << " m, " << result.extent_estimates.back().size()
                << " extent estimates, Filter Run " << result.processing_time_ms.back() << " ms\n";
    }
  }

  result.mean_ospa = std::accumulate(result.ospa_scores.begin(), result.ospa_scores.end(), 0.0) /
                     static_cast<double>(result.ospa_scores.size());
  return result;
}

double EvaluateParameters(const FilterParameters& parameters,
                          const std::vector<Simulation>& simulations, const size_t scans_to_run) {
  if (simulations.empty()) {
    throw std::invalid_argument("Cannot tune GGIW-PHD with no simulations");
  }
  double total_ospa = 0.0;
  for (const auto& simulation : simulations) {
    total_ospa += RunExperiment(simulation, parameters, false, scans_to_run).mean_ospa;
  }
  return total_ospa / static_cast<double>(simulations.size());
}

FilterParameters TuneParameters(const std::vector<Simulation>& simulations) {
  FilterParameters best;
  double best_score = EvaluateParameters(best, simulations, tuning_scan_count);
  std::cout << "Initial mean OSPA: " << best_score << " m\n";

  const auto tune_parameter = [&](const std::string& name, double FilterParameters::*parameter,
                                  const std::initializer_list<double> candidates) {
    auto parameter_best = best;
    auto parameter_best_score = best_score;
    for (const auto value : candidates) {
      auto candidate = best;
      candidate.*parameter = value;
      const double score = EvaluateParameters(candidate, simulations, tuning_scan_count);
      std::cout << "  " << name << '=' << value << " -> mean OSPA " << score << " m\n";
      if (score < parameter_best_score) {
        parameter_best = candidate;
        parameter_best_score = score;
      }
    }
    best = parameter_best;
    best_score = parameter_best_score;
    std::cout << "  Selected " << name << '=' << best.*parameter << " (mean OSPA " << best_score
              << " m)\n";
  };

  tune_parameter("ps", &FilterParameters::ps, {0.9, 0.99});
  tune_parameter("kappa", &FilterParameters::kappa, {0.002, 0.01});
  tune_parameter("gamma", &FilterParameters::gamma, {1.0, 10.0});
  tune_parameter("max_distance", &FilterParameters::max_distance, {1.0, 2.0});
  tune_parameter("truncation_threshold", &FilterParameters::truncation_threshold, {1.0e-5, 1.0e-3});
  tune_parameter("merging_threshold", &FilterParameters::merging_threshold, {4.0, 8.0});
  tune_parameter("extraction_threshold", &FilterParameters::extraction_threshold,
                 {0.25, 0.5, 0.75});
  std::cout << "Selected mean OSPA on tuning window: " << best_score << " m\n";
  return best;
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

void SavePlot(const std::filesystem::path& output_path) {
  plt::legend();
  plt::save(output_path.string());
  std::cout << "Saved plot: " << output_path << '\n';
  plt::show();
  plt::close();
}

std::string ToPythonString(const std::string& value) {
  std::string result = "'";
  for (const char character : value) {
    if (character == '\\' || character == '\'') {
      result += '\\';
    }
    if (character == '\n') {
      result += "\\n";
    } else {
      result += character;
    }
  }
  result += '\'';
  return result;
}

void SaveAnimation(const ExperimentResult& result, const std::filesystem::path& output_path) {
  std::ostringstream script;
  script << std::setprecision(17);
  script << "import matplotlib.pyplot as plt\n"
            "import matplotlib.animation as animation\n"
            "import matplotlib.patches as patches\n"
            "import numpy as np\n"
            "frames = [\n";

  double min_x = std::numeric_limits<double>::infinity();
  double max_x = -std::numeric_limits<double>::infinity();
  double min_y = std::numeric_limits<double>::infinity();
  double max_y = -std::numeric_limits<double>::infinity();
  constexpr size_t frame_step = 2u;
  const auto append_frame = [&](const size_t scan) {
    script << "  (" << scan + 1u << ", [";
    for (const auto& rectangle : result.rectangles.at(scan)) {
      script << '(' << rectangle.center_x << ", " << rectangle.center_y << ", "
             << rectangle.half_width << ", " << rectangle.half_height << ", " << rectangle.angle
             << "), ";
      for (const auto& corner : GetRectangleCorners(rectangle)) {
        min_x = std::min(min_x, corner[0]);
        max_x = std::max(max_x, corner[0]);
        min_y = std::min(min_y, corner[1]);
        max_y = std::max(max_y, corner[1]);
      }
    }
    script << "], [";
    for (const auto& measurement : result.measurements.at(scan)) {
      script << '(' << measurement.value(0) << ", " << measurement.value(1) << "), ";
    }
    script << "], [";
    for (const auto& estimate : result.estimates.at(scan)) {
      script << '(' << estimate.value(0) << ", " << estimate.value(2) << "), ";
    }
    script << "], [";
    for (const auto& extent : result.extent_estimates.at(scan)) {
      script << '(' << extent.center_x << ", " << extent.center_y << ", " << extent.half_length
             << ", " << extent.half_width << ", " << extent.angle << "), ";
      const auto corners = GetRectangleCorners(
          {extent.center_x, extent.center_y, extent.half_length, extent.half_width, extent.angle});
      for (const auto& corner : corners) {
        min_x = std::min(min_x, corner[0]);
        max_x = std::max(max_x, corner[0]);
        min_y = std::min(min_y, corner[1]);
        max_y = std::max(max_y, corner[1]);
      }
    }
    script << "]),\n";
  };
  for (size_t scan = 0u; scan < scan_count; scan += frame_step) {
    append_frame(scan);
  }
  if ((scan_count - 1u) % frame_step != 0u) {
    append_frame(scan_count - 1u);
  }
  const double padding = 2.0;
  script << "]\n"
            "fig, ax = plt.subplots(figsize=(10, 7))\n"
            "ax.set_xlim("
         << min_x - padding << ", " << max_x + padding
         << ")\n"
            "ax.set_ylim("
         << min_y - padding << ", " << max_y + padding
         << ")\n"
            "ax.set_aspect('equal', adjustable='box')\n"
            "ax.set_xlabel('X [m]')\n"
            "ax.set_ylabel('Y [m]')\n"
            "detections = ax.scatter([], [], s=15, color='forestgreen', alpha=0.65, "
            "label='Detections')\n"
            "estimates = ax.scatter([], [], s=55, marker='+', linewidths=1.8, color='royalblue', "
            "label='GGIW-PHD estimated centers')\n"
            "ax.legend(handles=[patches.Patch(facecolor='none', edgecolor='darkorange', "
            "label='Ground-truth rectangles'), patches.Patch(facecolor='none', "
            "edgecolor='royalblue', linestyle='--', label='Estimated extents'), detections, "
            "estimates], loc='upper right')\n"
            "scan_label = ax.text(0.02, 0.97, '', transform=ax.transAxes, va='top')\n"
            "rectangle_patches = []\n"
            "def update(frame_index):\n"
            "    scan, rectangles, measured, estimated, estimated_extents = "
            "frames[frame_index]\n"
            "    for patch in rectangle_patches:\n"
            "        patch.remove()\n"
            "    rectangle_patches.clear()\n"
            "    for x, y, half_width, half_height, angle in rectangles:\n"
            "        cosine, sine = np.cos(angle), np.sin(angle)\n"
            "        local_corners = [(-half_width, -half_height), (half_width, -half_height), "
            "(half_width, half_height), (-half_width, half_height)]\n"
            "        corners = [(x + dx * cosine - dy * sine, y + dx * sine + dy * cosine) "
            "for dx, dy in local_corners]\n"
            "        patch = patches.Polygon(corners, closed=True, fill=False, "
            "edgecolor='darkorange', linewidth=1.6)\n"
            "        ax.add_patch(patch)\n"
            "        rectangle_patches.append(patch)\n"
            "    for x, y, half_length, half_width, angle in estimated_extents:\n"
            "        cosine, sine = np.cos(angle), np.sin(angle)\n"
            "        local_corners = [(-half_length, -half_width), (half_length, -half_width), "
            "(half_length, half_width), (-half_length, half_width)]\n"
            "        corners = [(x + dx * cosine - dy * sine, y + dx * sine + dy * cosine) "
            "for dx, dy in local_corners]\n"
            "        patch = patches.Polygon(corners, closed=True, fill=False, "
            "edgecolor='royalblue', linestyle='--', linewidth=1.3)\n"
            "        ax.add_patch(patch)\n"
            "        rectangle_patches.append(patch)\n"
            "    detections.set_offsets(np.asarray(measured).reshape((-1, 2)))\n"
            "    estimates.set_offsets(np.asarray(estimated).reshape((-1, 2)))\n"
            "    scan_label.set_text(f'Scan {scan}/"
         << scan_count << ", t={scan * " << dt
         << ":.1f} s')\n"
            "    return [detections, estimates, scan_label, *rectangle_patches]\n"
            "movie = animation.FuncAnimation(fig, update, frames=len(frames), interval=100, "
            "blit=False)\n"
            "movie.save("
         << ToPythonString(output_path.string())
         << ", writer=animation.PillowWriter(fps=10))\n"
            "plt.close(fig)\n";

  if (PyRun_SimpleString(script.str().c_str()) != 0) {
    PyErr_Print();
    throw std::runtime_error("Failed to save animation to " + output_path.string());
  }
  std::cout << "Saved animation: " << output_path << '\n';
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
  std::vector<double> clutter_x;
  std::vector<double> clutter_y;
  std::vector<double> scan_times;
  std::vector<double> scan_indices;
  scan_times.reserve(scan_count);
  scan_indices.reserve(scan_count);
  const double separator = std::numeric_limits<double>::quiet_NaN();

  for (const auto& object : GetExtendedObjects()) {
    for (size_t scan = object.first_scan; scan <= object.last_scan; ++scan) {
      const double elapsed = static_cast<double>(scan - object.first_scan) * dt;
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
    scan_indices.push_back(static_cast<double>(scan + 1u));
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
    for (const auto& measurement : result.clutter.at(scan)) {
      clutter_x.push_back(measurement.value(0));
      clutter_y.push_back(measurement.value(1));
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
  PlotSeries(clutter_x, clutter_y, "Clutter detections", "magenta", "x");
  bool rectangle_label_added = false;
  for (size_t scan = 0u; scan < scan_count; scan += 20u) {
    for (const auto& rectangle : result.rectangles.at(scan)) {
      const auto corners = GetRectangleCorners(rectangle);
      std::vector<double> rectangle_x;
      std::vector<double> rectangle_y;
      rectangle_x.reserve(corners.size());
      rectangle_y.reserve(corners.size());
      for (const auto& corner : corners) {
        rectangle_x.push_back(corner[0]);
        rectangle_y.push_back(corner[1]);
      }
      PlotSeries(rectangle_x, rectangle_y,
                 rectangle_label_added ? "" : "Ground-truth rectangles (every 20 scans)",
                 "darkorange", "", "-");
      rectangle_label_added = true;
    }
  }
  bool extent_label_added = false;
  for (size_t scan = 0u; scan < scan_count; scan += 20u) {
    for (const auto& extent : result.extent_estimates.at(scan)) {
      const auto corners = GetRectangleCorners(
          {extent.center_x, extent.center_y, extent.half_length, extent.half_width, extent.angle});
      std::vector<double> extent_x;
      std::vector<double> extent_y;
      extent_x.reserve(corners.size());
      extent_y.reserve(corners.size());
      for (const auto& corner : corners) {
        extent_x.push_back(corner[0]);
        extent_y.push_back(corner[1]);
      }
      PlotSeries(extent_x, extent_y, extent_label_added ? "" : "Estimated extents (every 20 scans)",
                 "royalblue", "", "--");
      extent_label_added = true;
    }
  }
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

  plt::figure_size(1200, 780);
  plt::title("GGIW-PHD execution time per scan");
  plt::xlabel("Scan index [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(scan_indices, result.processing_time_ms, "Run time", "darkorange", ".", "-");
  SavePlot(output_directory / "runtime_per_scan.png");

  plt::figure_size(1200, 780);
  plt::title("GGIW-PHD execution time vs extracted object count");
  plt::xlabel("Extracted object count [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(result.object_counts, result.processing_time_ms, "Run time", "royalblue", ".");
  SavePlot(output_directory / "runtime_vs_objects.png");

  plt::figure_size(1200, 780);
  plt::title("GGIW-PHD execution time vs detections");
  plt::xlabel("Total detections per scan [-]");
  plt::ylabel("Filter Run time [ms]");
  PlotSeries(result.detection_counts, result.processing_time_ms, "Run time", "seagreen", ".");
  SavePlot(output_directory / "runtime_vs_detections.png");

  std::vector<double> estimated_mean_lengths;
  std::vector<double> estimated_mean_widths;
  std::vector<double> truth_mean_lengths;
  std::vector<double> truth_mean_widths;
  estimated_mean_lengths.reserve(scan_count);
  estimated_mean_widths.reserve(scan_count);
  truth_mean_lengths.reserve(scan_count);
  truth_mean_widths.reserve(scan_count);
  for (size_t scan = 0u; scan < scan_count; ++scan) {
    const auto& extents = result.extent_estimates.at(scan);
    if (extents.empty()) {
      estimated_mean_lengths.push_back(separator);
      estimated_mean_widths.push_back(separator);
    } else {
      double length_sum = 0.0;
      double width_sum = 0.0;
      for (const auto& extent : extents) {
        length_sum += 2.0 * extent.half_length;
        width_sum += 2.0 * extent.half_width;
      }
      estimated_mean_lengths.push_back(length_sum / static_cast<double>(extents.size()));
      estimated_mean_widths.push_back(width_sum / static_cast<double>(extents.size()));
    }

    const auto& rectangles = result.rectangles.at(scan);
    double length_sum = 0.0;
    double width_sum = 0.0;
    for (const auto& rectangle : rectangles) {
      length_sum += 2.0 * rectangle.half_width;
      width_sum += 2.0 * rectangle.half_height;
    }
    truth_mean_lengths.push_back(length_sum / static_cast<double>(rectangles.size()));
    truth_mean_widths.push_back(width_sum / static_cast<double>(rectangles.size()));
  }

  plt::figure_size(1200, 780);
  plt::title("Mean estimated object dimensions");
  plt::xlabel("Time [s]");
  plt::ylabel("Dimension [m]");
  PlotSeries(scan_times, truth_mean_lengths, "Ground-truth length", "darkorange", "", "--");
  PlotSeries(scan_times, truth_mean_widths, "Ground-truth width", "red", "", "--");
  PlotSeries(scan_times, estimated_mean_lengths, "Estimated length", "royalblue", "", "-");
  PlotSeries(scan_times, estimated_mean_widths, "Estimated width", "cyan", "", "-");
  SavePlot(output_directory / "extent_dimensions.png");

  SaveAnimation(result, output_directory / "extended_objects.gif");
}

}  // namespace

int main() {
  constexpr unsigned int random_seed = 20261214u;
  std::vector<Simulation> simulations;
  simulations.reserve(1u);
  simulations.push_back(GenerateSimulation(random_seed));
  std::cout << "Running GGIW-PHD for " << simulation_duration << " s with "
            << GetExtendedObjects().size()
            << " scheduled extended objects (up to 8 detections per active object/scan)\n";
  std::cout << "Tuning parameters on the first " << tuning_scan_count << " scans (seed "
            << random_seed << ")\n";
  const auto best_parameters = TuneParameters(simulations);
  const auto best_result = RunExperiment(simulations.front(), best_parameters, true);
  const double mean_run_time_ms = std::accumulate(best_result.processing_time_ms.begin(),
                                                  best_result.processing_time_ms.end(), 0.0) /
                                  static_cast<double>(best_result.processing_time_ms.size());
  std::cout << "Selected parameters: pd=" << best_parameters.pd << ", ps=" << best_parameters.ps
            << ", kappa=" << best_parameters.kappa << ", gamma=" << best_parameters.gamma
            << ", max_distance=" << best_parameters.max_distance
            << ", truncation_threshold=" << best_parameters.truncation_threshold
            << ", merging_threshold=" << best_parameters.merging_threshold
            << ", extraction_threshold=" << best_parameters.extraction_threshold << '\n'
            << "Mean OSPA on selected plot run (c=" << ospa_cutoff << " m, p=" << ospa_order
            << "): " << best_result.mean_ospa << " m\n"
            << "Mean filter Run time: " << mean_run_time_ms << " ms\n";
  SavePlots(best_result);
  return 0;
}
