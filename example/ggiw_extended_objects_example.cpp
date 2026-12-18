#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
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
    corners[corner] = {
        rectangle.center_x + local[0] * cosine - local[1] * sine,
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
          first.half_width * std::abs(std::cos(first.angle) * axis_x +
                                      std::sin(first.angle) * axis_y) +
          first.half_height * std::abs(-std::sin(first.angle) * axis_x +
                                       std::cos(first.angle) * axis_y);
      const double second_radius =
          second.half_width * std::abs(std::cos(second.angle) * axis_x +
                                       std::sin(second.angle) * axis_y) +
          second.half_height * std::abs(-std::sin(second.angle) * axis_x +
                                        std::cos(second.angle) * axis_y);
      return std::abs(center_delta_x * axis_x + center_delta_y * axis_y) >=
             first_radius + second_radius;
    };
    return separates(cosine, sine) || separates(-sine, cosine);
  };
  return !separated_on_axes_of(first) && !separated_on_axes_of(second);
}

struct ScanData {
  std::vector<Measurement> measurements;
  std::vector<Measurement> truth;
  std::vector<Rectangle> rectangles;
};

struct ExperimentResult {
  std::vector<std::vector<Filter::Object>> estimates;
  std::vector<std::vector<Measurement>> truth;
  std::vector<std::vector<Measurement>> measurements;
  std::vector<std::vector<Rectangle>> rectangles;
  std::vector<double> object_counts;
  std::vector<double> truth_object_counts;
  std::vector<double> weights_sum;
  std::vector<double> ospa_scores;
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
  constexpr double sensor_noise_stddev = 0.2;
  std::normal_distribution<double> unit_normal(0.0, 1.0);
  std::uniform_real_distribution<double> unit_uniform(0.0, 1.0);
  ScanData scan_data;
  scan_data.measurements.reserve(GetExtendedObjects().size() * points_per_object);
  scan_data.truth.reserve(GetExtendedObjects().size());
  scan_data.rectangles.reserve(GetExtendedObjects().size());

  for (const auto& object : GetExtendedObjects()) {
    if (scan < object.first_scan || scan > object.last_scan) {
      continue;
    }
    const double elapsed =
        static_cast<double>(scan - object.first_scan) * dt;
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
      measurement.value
          << center_x + boundary_x * cosine - boundary_y * sine +
                 sensor_noise_stddev * unit_normal(random_engine),
          center_y + boundary_x * sine + boundary_y * cosine +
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
             << rectangle.half_width << ", " << rectangle.half_height << ", "
             << rectangle.angle << "), ";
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
            "label='Ground-truth rectangles'), detections, estimates], loc='upper right')\n"
            "scan_label = ax.text(0.02, 0.97, '', transform=ax.transAxes, va='top')\n"
            "rectangle_patches = []\n"
            "def update(frame_index):\n"
            "    scan, rectangles, measured, estimated = frames[frame_index]\n"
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

  SaveAnimation(result, output_directory / "extended_objects.gif");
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
  result.rectangles.reserve(scan_count);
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
    result.rectangles.push_back(scan_data.rectangles);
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
