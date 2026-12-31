<div align="center">

# GM-PHD

### Gaussian Mixture Probability Hypothesis Density Filter in Modern C++

Multi-object tracking without explicit measurement-to-track association.

[![C++](https://img.shields.io/badge/C%2B%2B-26-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![CMake](https://img.shields.io/badge/CMake-%E2%89%A53.22-064F8C?logo=cmake&logoColor=white)](https://cmake.org/)
[![Eigen](https://img.shields.io/badge/Eigen-linear%20algebra-1D3557)](https://eigen.tuxfamily.org/)

[![CodeFactor](https://www.codefactor.io/repository/github/borodziejciesla/gm-phd/badge)](https://www.codefactor.io/repository/github/borodziejciesla/gm-phd)
[![codecov](https://codecov.io/gh/borodziejciesla/gm-phd/branch/main/graph/badge.svg?token=OYQ0DULV68)](https://codecov.io/gh/borodziejciesla/gm-phd)

</div>

## 1. Random Finite Set and PHD Filters

A conventional state estimator describes one target by a fixed-size state
vector. Multi-target tracking is different: the number of targets changes,
measurements may come from targets or clutter, and a measurement is not
assigned to a target in advance. A **Random Finite Set (RFS)** represents the
state as a set whose size and members are random.

The **Probability Hypothesis Density (PHD)** filter estimates the first-order
moment of this random set rather than enumerating every possible association
of measurements and targets. The integral of the PHD intensity over a region
is the expected number of objects in that region. A PHD filter can therefore
recursively estimate:

- the number of active targets;
- target position and velocity;
- position and velocity uncertainty; and
- target births and deaths.

The current example uses a constant-velocity (CV) motion model and generates a
random scene with a varying number of objects, dynamic births and deaths,
measurements, filtering, and plots. The simulation runs for 200 scans, and
every object is active for at least 60 scans. Ground-truth objects follow smooth
constant-turn-rate trajectories, while the filter retains its CV motion model.

![Comparison of measurement association in Kalman filtering and PHD filtering](fig/kf_phd.jpeg)

*In a conventional Kalman-filter tracking pipeline, measurements are usually
associated with existing tracks before the state update. PHD filtering instead
propagates and corrects a density of target hypotheses, avoiding the need to
enumerate an explicit measurement-to-track association at every scan.*

## 2. The Gaussian Mixture PHD Filter

### GM-PHD concept

The GM-PHD filter approximates the PHD intensity as a weighted mixture of
Gaussian components:

$$
v(x) = \sum_{i=1}^{J} w_i\,\mathcal{N}(x; m_i, P_i)
$$

Here, $w_i$ is the component weight, $m_i$ is its state mean, and $P_i$ is
its covariance. The sum of all component weights estimates the expected
number of objects. Each scan therefore updates a parametric mixture rather
than maintaining a separate estimate for every measurement association.

This implementation uses a constant-velocity (CV) state:

$$
\mathbf{x} = [x, v_x, y, v_y]^\mathsf{T},
\qquad
\mathbf{z} = [x, y]^\mathsf{T}
$$

The four-dimensional state represents position and velocity in the $x$ and
$y$ directions. Time-varying matrices are prepared for each prediction using
the time difference between scans.

### Prediction

The prediction step propagates every existing hypothesis from the previous
scan:

$$
\begin{aligned}
w_{k|k-1} &= p_s\,w_{k-1}, \\
\mathbf{m}_{k|k-1} &= F_k\,\mathbf{m}_{k-1}, \\
P_{k|k-1} &= F_k\,P_{k-1}\,F_k^\mathsf{T} + Q_k
\end{aligned}
$$

The survival probability is $p_s$, $F_k$ is the CV transition matrix, and $Q_k$
models process uncertainty. Existing components lose weight according to the
survival probability, while their state means and covariances are propagated
forward.

Birth hypotheses are handled separately. In the example, a birth hypothesis
is created from every measurement:

- the measured $x$ and $y$ initialize the position;
- velocity components are initialized with covariance $\frac{1}{3}$;
- the birth weight is only $0.001$.

The low birth weight limits the influence of isolated clutter measurements.
The birth model is part of the implementation interface and can be replaced
by a model that generates births independently or over a predefined region.

### Measurement correction

The missed-detection term is first applied to all predicted hypotheses:

$$
w_{i,k|k-1}^{\text{miss}} = (1-p_d)\,w_{i,k|k-1}
$$

For every measurement, the filter then calculates a measurement-updated
Gaussian component using a Kalman gain:

$$
\begin{aligned}
\widetilde{w}_{i,k}(z) &=
    p_d\,w_{i,k|k-1}\,\ell_{i,k}(z), \\
w_{i,k}(z) &=
    \frac{\widetilde{w}_{i,k}(z)}
         {\sum_j \widetilde{w}_{j,k}(z) + \kappa}
\end{aligned}
$$

Here:

- $p_d$ is the probability of detection;
- $\kappa$ is the clutter intensity; and
- $\ell_{i,k}(z)$ is the Gaussian probability density of measurement $z$
  given predicted hypothesis $i$.

The measurement update changes the component weight, mean, and covariance.
As a computational guard, this implementation skips measurement updates when
the two-dimensional position difference exceeds $5\,\mathrm{m}$.

### Pruning and extraction

Prediction and measurement updates can create many components. The
post-processing stage controls that growth:

1. **Pruning** removes components whose weight is below
   `truncation_threshold`.
2. **Merging** combines components that are close in Mahalanobis distance.
   The merged weight is accumulated, and the merged covariance includes both
   component covariance and the spread of component means.
3. **Extraction** returns the remaining components whose weight exceeds
   `extraction_threshold` as estimated objects.

The sum of all PHD hypothesis weights estimates expected cardinality. It is
not always equal to the number of extracted objects: weight sum is a
cardinality estimate, while extraction is a thresholded state estimate.

### GGIW-PHD for extended targets

An extended target can produce several measurements in one scan. A full
**Gamma-Gaussian-Inverse-Wishart (GGIW)** mixture models each target component
with a Gamma distribution for its measurement rate, a Gaussian distribution
for its kinematic state, and an inverse-Wishart distribution for its spatial
extent. The measurement rate models how many detections a target generates;
the extent distribution describes the size and shape inferred from those
detections.

The measurement set must be partitioned into non-empty cells, each treated as
a possible group of measurements from one target. This lets the update handle
clusters rather than assuming one measurement per target. In this repository,
`GgiwPhd` uses the distance partitioner (`max_distance`) to group neighboring
measurements, stacks each cell for a Gaussian state update, and weights the
result using the shared measurement-rate parameter $\gamma$ (calibration
`gamma`), detection probability, and clutter intensity.

**Implementation scope:** this is a partial GGIW implementation. Each
hypothesis stores its Gaussian kinematic state and inverse-Wishart extent
parameters; the extent is updated from the measurement-cell scatter, with
measurement noise removed. The measurement rate $\gamma$ remains shared across
hypotheses, and the extent update is an approximation for the example's
perimeter-sampled rectangles rather than a complete random-matrix GGIW
derivation. Extracted GGIW objects expose extent covariance, length, width,
orientation, and degrees of freedom directly from the filter.

## 3. Implementation and Interface

### Project layout

```text
include/gm_phd.hpp        GM-PHD filter implementation
include/birth_model_base.hpp
include/motion_model/motion_model_base.hpp common motion-model dimensions and types
include/ospa.hpp          OSPA metric
example/cv_motion_model.hpp constant-velocity example model (inline implementation)
example/example.cpp       simulation and visualization
tests/                    unit tests
```

The core filter is a C++ template parameterized by a motion model and a birth
model. Eigen provides matrix operations; standard C++ parallel algorithms
and oneTBB accelerate the independent prediction and update operations.

### Configuration

The filter uses named calibration parameters:

```cpp
#include "cv_gm_phd.hpp"

auto filter = mot::FilterFactory<gm_phd_example::CvMotionModel,
                                 gm_phd_example::CvBirthModel>::CreateFilter(
    mot::FilterType::GM_PHD);
filter->SetCalibrations(
    "pd", 0.9,
    "ps", 0.95,
    "kappa", 0.01,
    "truncation_threshold", 0.01,
    "merging_threshold", 4.0,
    "gating_threshold", 9.21,
    "extraction_threshold", 0.5);
```

| Parameter | Meaning |
|---|---|
| `pd` | Probability of detection |
| `ps` | Probability of target survival |
| `kappa` | Clutter intensity |
| `truncation_threshold` | Weight threshold for pruning |
| `merging_threshold` | Mahalanobis threshold for merging |
| `gating_threshold` | GM-PHD Mahalanobis-squared threshold for associating measurements (default 9.21, 99% for 2D measurements) |
| `extraction_threshold` | Minimum weight for object extraction |

`SetCalibrations()` accepts name/value pairs and returns `std::expected`. An
unknown name or a value of the wrong type produces an error.

### Main interface

Each scan is processed by `Run`:

```cpp
using Measurement = mot::ValueWithCovariance<2>;

std::vector<Measurement> measurements;
filter->Run(timestamp, measurements);
const auto& objects = filter->GetObjects();
```

- `timestamp` is the current scan time and determines the prediction interval;
- `measurements` is a vector of two-dimensional position measurements with
  covariances;
- `GetObjects()` returns the current threshold-extracted objects, each with
  a state vector and covariance;
- `GetWeightsSum()` returns the sum of the current PHD hypothesis weights.

A custom motion model must provide:

- transition and observation matrices;
- state and measurement prediction;
- predicted covariance and innovation covariance;
- Kalman gain and posterior covariance.

A custom birth model derives from `BirthModelBase` and implements
measurement-conditioned birth generation and the optional fixed birth count.

### Example configuration

The visualization example generates 100 scans with a 0.1 s interval. Objects
follow constant-turn-rate trajectories, but the filter uses a constant-
velocity model. Each scan contains noisy target detections and an average of
eight uniformly distributed clutter measurements in
$[-20,20]\times[-20,20]$.

The example uses:

- detection probability $p_d=1.0$, because no missed target detections are
  generated;
- measurement noise covariance $0.09I$;
- filter observation covariance $0.36I$;
- a fixed random seed for reproducibility.

The intentionally larger observation covariance produces smoother tracks at
the cost of slightly larger position errors.

## 4. Results and the OSPA Metric

### OSPA

The **Optimal Subpattern Assignment (OSPA)** metric compares an estimated
set with the ground-truth set at each scan. It first optimizes the assignment
between matching sets and then includes cardinality differences.

For cutoff $c$ and order $p$, OSPA is:

$$
\operatorname{OSPA}^{(c)}_p(X,Y)
=
\left[
\frac{1}{n}
\left(
\min_{\pi\in\Pi_n}
\sum_{i=1}^{m}
\min\!\left(c, d(x_i,y_{\pi(i)})\right)^p
+ c^p(n-m)
\right)
\right]^{1/p}
$$

Here, $n=\max(|X|,|Y|)$ is the larger cardinality, $m=\min(|X|,|Y|)$ is
the number of matched objects. Without loss of generality, take
$|X|=m\le n=|Y|$; $\Pi_n$ is the set of permutations of
$\{1,\ldots,n\}$, and each localization distance $d(x_i,y_{\pi(i)})$ is
capped at $c$.

- **Localization error:** lower is better for matched objects.
- **Cardinality error:** missing or extra objects contribute a cutoff penalty.
- **Order $p$:** with $p=2$, larger errors have more influence than small
  errors.
- **Interpretation:** zero means perfect position and cardinality agreement;
  a higher value indicates position or count error.

The example uses $c=10\,\mathrm{m}$ and $p=2$ for each scan and reports the mean
OSPA over the complete run.

### Parameter tuning

Before plotting, the example evaluates filter configurations on 50
deterministic simulation runs. All candidates are evaluated on the same runs,
and each candidate is scored by mean OSPA across every scan and run.

The coordinate search tunes:

- survival probability `ps`;
- clutter intensity `kappa`;
- truncation threshold;
- merging threshold;
- extraction threshold.

$p_d$ remains fixed at $1.0$ because the simulator does not generate missed
target detections. This setup is a small reproducible example, not a held-out
validation or a general performance guarantee.

The initial mean OSPA was $1.18882\,\mathrm{m}$. Coordinate search selected:

| Parameter | Value |
|---|---:|
| `pd` | 1.0 |
| `ps` | 0.8 |
| `kappa` | 0.01 |
| `truncation_threshold` | 0.005 |
| `merging_threshold` | 4.0 |
| `extraction_threshold` | 0.5 |

The selected configuration achieved:

- mean OSPA $0.999403\,\mathrm{m}$ across the 50 tuning runs;
- mean OSPA $1.02158\,\mathrm{m}$ on the first run used for plotting.

### Results plots

#### Estimated trajectories and measurements

![Estimated trajectories, ground truth, target measurements, and clutter](fig/positions_xy.png)

The XY plot compares extracted tracks with ground truth, target
measurements, and clutter. It shows the motion approximation and occasional
loss or replacement of an estimated target.

#### Position over time

![X coordinate over time](fig/x_vs_time.png)

The X-coordinate plot compares estimated trajectories, ground truth, and
target measurements over the 100-scan sequence.

![Y coordinate over time](fig/y_vs_time.png)

The Y-coordinate plot shows the corresponding vertical motion and the
estimated tracks linked between scans.

#### Extracted versus true object count

![Estimated and true object counts](fig/object_count.png)

The extracted count follows the true cardinality in much of the run. Visible
disagreements coincide with targets appearing, disappearing, or being
missing from an extraction.

#### PHD weight sum versus true cardinality

![PHD weight sum and true object count](fig/phd_weight_sum.png)

The PHD weight sum is an estimate of expected cardinality. It can remain
close to the true count even when the threshold-extracted object list
contains a temporary cardinality error.

#### OSPA over time

![Per-scan OSPA distance](fig/ospa.png)

OSPA is low while object count and position agree with ground truth. Peaks
close to the 10 m cutoff occur when the estimate misses or adds objects;
before or after these transitions, typical localization errors are below
1 m.

![GGIW-PHD Run time by scan](fig/runtime_per_scan.png)

<!-- ![GGIW-PHD Run time vs extracted object count](fig/runtime_vs_objects.png) -->

<!-- ![GGIW-PHD Run time vs detections](fig/runtime_vs_detections.png) -->

### Experimental interpretation

The ground truth follows constant-turn-rate trajectories, while the filter
assumes constant velocity. The CV model is therefore a deliberate
approximation. OSPA depends on the random seed and selected calibration, so
the reported values describe this reproducible scene only.

### Moving sensor

The moving-sensor example runs a deterministic scene with three targets and a
host following a curved path. At each scan it converts the host pose change
into the previous sensor frame, calls `MoveSensor()`, and supplies detections
in the current sensor frame. The plots convert the host path, detections,
ground truth, and estimated object trajectories to the global frame.

Run it with:

```bash
./build/example/gm-phd_example_moving_sensor
```

It writes nine plots to `fig/moving_sensor/`: global XY trajectories and
detections, X and Y coordinates over time, extracted object count, PHD weight
sum, OSPA distance, and three filter Run-time plots. Timing covers `Run()`;
sensor-frame movement, simulation, and plotting are excluded.

![Moving sensor: global trajectories and detections](fig/moving_sensor/positions_xy.png)

The XY plot shows estimated and ground-truth object trajectories, target and
clutter detections, and the host/sensor path, all in global coordinates.

![Global X coordinate over time](fig/moving_sensor/x_vs_time.png)

![Global Y coordinate over time](fig/moving_sensor/y_vs_time.png)

![Extracted object count and ground truth](fig/moving_sensor/object_count.png)

![PHD weight sum and ground-truth object count](fig/moving_sensor/phd_weight_sum.png)

![OSPA distance](fig/moving_sensor/ospa.png)

![Moving-sensor GM-PHD Run time by scan](fig/moving_sensor/runtime_per_scan.png)

<!-- ![Moving-sensor GM-PHD Run time vs extracted object count](fig/moving_sensor/runtime_vs_objects.png) -->

<!-- ![Moving-sensor GM-PHD Run time vs detections](fig/moving_sensor/runtime_vs_detections.png) -->

### GGIW-PHD extended-object results

The GGIW-PHD example simulates 25 s (250 scans at 0.1 s), with six scheduled
objects and two to six active at a time. It uses a fixed random seed to tune
the filter on the first 100 scans, then plots the full run. Each active object
is a rectangle whose long axis follows its velocity vector and generates eight
detections sampled uniformly along its perimeter per scan, with $0.4\,\mathrm{m}$
Gaussian sensor noise. The trajectories are spaced so active object shapes
remain separate. A coordinate search selects `ps`, `kappa`, `gamma`,
`max_distance`, and the pruning, merging, and extraction thresholds by
minimizing mean OSPA ($c=10\,\mathrm{m}$, $p=2$) on that tuning window. The scene
also adds Poisson-distributed clutter with mean 8 detections per scan uniformly
distributed in a $50\,\mathrm{m}\times50\,\mathrm{m}$ area.

The filter returns each extracted object's extent covariance, length, width,
orientation, and inverse-Wishart degrees of freedom. The extent covariance is
updated from the measurement-cell scatter after subtracting measurement noise;
its eigenvectors and eigenvalues follow the random-matrix representation
surveyed in [Granström et al.](https://arxiv.org/abs/1604.00970). The displayed
rectangle dimensions map this covariance to the example's perimeter-sampling
model and are therefore sensitive to clutter and measurement association.

The OSPA score includes both localization and cardinality errors. The selected
parameters and scores are printed when the example runs. This is a reproducible
synthetic example, not a general performance guarantee. Per-scan timing measures
the `Run()` call only; simulation, parameter tuning, and plotting are excluded.

![GGIW-PHD estimated centers and extents, ground-truth paths, and measurements](fig/ggiw/positions_xy.png)

The XY view shows estimated centers, estimated extent outlines, trajectories,
measurements, and ground-truth rectangle outlines sampled every 20 scans. The
`extent_dimensions.png` plot compares mean estimated and ground-truth lengths
and widths:

![GGIW-PHD estimated and ground-truth object dimensions](fig/ggiw/extent_dimensions.png)

The generated animation shows the ground-truth and estimated
rectangles, per-scan detections, and estimated centers (one frame every two
scans):

![GGIW-PHD extended objects, estimated extents, detections, and centers](fig/ggiw/extended_objects.gif)

![GGIW-PHD X coordinate over time](fig/ggiw/x_vs_time.png)

![GGIW-PHD Y coordinate over time](fig/ggiw/y_vs_time.png)

![GGIW-PHD extracted object count and ground truth](fig/ggiw/object_count.png)

![GGIW-PHD weight sum and ground-truth object count](fig/ggiw/phd_weight_sum.png)

![GGIW-PHD OSPA distance](fig/ggiw/ospa.png)

![GGIW-PHD Run time by scan](fig/ggiw/runtime_per_scan.png)

<!-- ![GGIW-PHD Run time vs extracted object count](fig/ggiw/runtime_vs_objects.png) -->

<!-- ![GGIW-PHD Run time vs detections](fig/ggiw/runtime_vs_detections.png) -->

## Requirements

### Core library

- CMake 3.22 or newer;
- a C++26-capable compiler;
- Eigen3;
- oneTBB.

The optional visualization example additionally requires:

- Python 3;
- NumPy;
- Matplotlib;
- Pillow (to write the GGIW animation);
- Python development headers and libraries.

## Build and Run

Configure, build, and test the library:

```bash
git clone https://github.com/borodziejciesla/gm-phd.git
cd gm-phd

cmake -S . -B build \
  -DBUILD_TESTS=ON \
  -DBUILD_EXAMPLE=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
```

The Codecov workflow builds the tests with coverage instrumentation, runs them,
and uploads a Cobertura report. To generate the same report locally:

```bash
cmake -S . -B build-coverage \
  -DBUILD_TESTS=ON \
  -DBUILD_EXAMPLE=OFF \
  -DENABLE_COVERAGE=ON \
  -DCMAKE_BUILD_TYPE=Debug
cmake --build build-coverage -j
ctest --test-dir build-coverage --output-on-failure
gcovr --root . --object-directory build-coverage \
  --filter 'include/' --filter 'src/' \
  --exclude 'build-coverage/_deps/' \
  --xml-pretty --output build-coverage/coverage.xml --print-summary
```

Run the visualization example:

```bash
./build/example/gm-phd_example
```

The example tunes the 50-run configuration, prints scan metrics, and writes
the nine plots to `fig/`. It measures the duration of each `Run()` call in
milliseconds; the timing plots show the selected run and exclude simulation
generation, parameter tuning, and plotting.

![GM-PHD Run time by scan](fig/runtime_per_scan.png)

![GM-PHD Run time vs extracted object count](fig/runtime_vs_objects.png)

![GM-PHD Run time vs detections](fig/runtime_vs_detections.png)

The performance plots show filter execution time per scan and scatter plots
against the extracted-object count and total number of detections in each scan.

Run the GGIW-PHD extended-object example:

```bash
./build/example/gm-phd_example_ggiw
```

It simulates six scheduled moving objects over 25 seconds. The long-lived
tracks cover tens of metres and cross at two separate locations and times;
other objects enter and leave during the run, so two to six are active at a
time. Each active rectangle is aligned to its object's velocity and produces
eight perimeter-sampled measurements per scan, with $0.4\,\mathrm{m}$ Gaussian sensor
noise. Active rectangles are kept spatially separate. It prints extracted
object estimates and saves ten plots plus an animated GIF to `fig/ggiw/`.
The plots and GIF include the per-scan extent estimates. The GIF shows the
ground-truth and estimated rectangles, detections, and estimated centers, with
one frame every two scans. The example uses a fixed random seed so runs are
repeatable.

To build only the library and tests:

```bash
cmake -S . -B build -DBUILD_EXAMPLE=OFF -DBUILD_TESTS=ON
cmake --build build -j
```

## Minimal usage

The filter is configured with a motion model and a birth model:

```cpp
#include "birth_model_dummy.hpp"
#include "cv_motion_model.hpp"
#include "filter_factory.hpp"

auto filter = mot::FilterFactory<mot::CvMotionModel, mot::BirthModelDummy>::CreateFilter(
    mot::FilterType::GM_PHD);
filter->SetCalibrations(
    "pd", 0.9,                    // probability of detection
    "ps", 0.95,                   // probability of survival
    "kappa", 0.01,                // clutter intensity
    "truncation_threshold", 0.01,
    "merging_threshold", 4.0);

filter->Run(timestamp, measurements);
const auto& objects = filter->GetObjects();
```

The CV model uses a four-dimensional state:

```text
[ x, vx, y, vy ]
```

Measurements contain position only:

```text
[ x, y ]
```

`Run(timestamp, measurements)` uses the scan's measurements for both the
measurement update and measurement-conditioned birth hypotheses.

## Project layout

```text
include/
  gm_phd.hpp              GM-PHD filter implementation
  birth_model_base.hpp    birth model interface
  motion_model/
    motion_model_base.hpp common motion-model dimensions and types
example/
  cv_motion_model.hpp     constant-velocity example model and inline implementation
  cv_gm_phd.hpp           CV motion and birth models for the GM-PHD example
  example.cpp             dynamic multi-object simulation and visualization
  moving_sensor_example.cpp moving-host simulation and global-frame plots
  ggiw_extended_objects_example.cpp multi-detection extended-object simulation
tests/
  *_test.cpp              unit tests
fig/
  *.png                   example plots
  ggiw/                   extended-object GGIW-PHD plots
  moving_sensor/          moving-sensor example plots
```

## Algorithm

For every measurement scan, the filter performs:

1. prediction of existing hypotheses using the motion model,
2. prediction of birth hypotheses,
3. measurement update,
4. pruning and merging of Gaussian components,
5. extraction of object states.

The implementation uses Eigen for matrix operations and oneTBB for the
parallel algorithms used by the filter.

## References

- Zachary Prihoda, Arec Jamgochian, Ben Moore, Bernard Lange,
  *Probability Hypothesis Density Filter Implementation and Application*.
- Karl Granström, Christian Lundquist, Umut Orguner,
  *A Gaussian Mixture PHD Filter for Extended Target Tracking*.
- Karl Granström, Christian Lundquist, Umut Orguner,
  *Extended Target Tracking Using a Gaussian Mixture PHD Filter*.
- Wenling Li, Yingmin Jia, Junping Du,
  *Gaussian Mixture PHD Filter for Multiple Maneuvering Extended Targets Tracking*.

This project is a research and experimentation implementation. Interfaces
and calibration names may change as additional motion and birth models are
added.
