# Changelog

All notable changes to GWSeries are documented here. The format follows
[Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/) and the package
adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Changed

- **Breaking:** `minimum_frequency`, `maximum_frequency` and `time_samples` are now `fmin`,
  `fmax` and `ntimes`, as accessors and as keywords.
- **Breaking:** `apply_window` and `apply_window!` are now `taper` and `taper!`.
- `step` accepts a `FrequencySeries` and returns the bin spacing.

### Removed

- **Breaking:** the accessors `sampling_interval`, `sampling_frequency` and `frequency_spacing`.
  Use `step`, `samplingperiod` and `samplingrate`. The constructor keywords are unchanged.

## [0.3.1] - 2026-12-18

### Added

- `SpectralGrid(f::AbstractRange; start, reference, time_samples)` wraps the range `f` itself,
  and `SpectralGrid(g::SpectralGrid; ...)` rebuilds `g` over the same range, so
  `SpectralGrid(g) == g` and each keyword replaces only its own record (#117).
- ForwardDiff and Mooncake rules for the physical inverse real FFT, so `irfft` and
  `to_timedomain` on frequency series are differentiable (#117).

## [0.3.0] - 2026-12-13

### Added

- Positional constructors `TimeSeries(data, range, channel(s); reference_time)` and
  `FrequencySeries(data, range, channel(s); reference_time, start_time, time_samples)` (#109).
- Univariate series: `channel = :H1` or `x[Var = At(:H1)]` gives a vector series, and
  `grid_metadata` reports `channel` for it (#107).
- `reference_time` with relative time grids; `epoch` is the accessor
  `reference_time + start_time` (#104).
- `GWSeries.fft_period` for the FFT period `N * dt` (#109).
- AbstractFFTs plan API: `plan_rfft`, `plan_irfft`, `inv`, `*` and `mul!` on series (#108).

### Changed

- **Breaking:** series use TimeseriesBase `𝑡` / `𝑓` / `Var` dimensions (#105).
- **Breaking:** `duration` is TimeseriesBase's span `(N - 1) * dt`; `duration`,
  `samplingrate` and `samplingperiod` are re-exported from TimeseriesBase (#109).

### Downstream breaking changes

These ship with GWSeries 0.3.0 (GWDetectors 0.3.0, GWInference 0.2.0); neither package keeps its own changelog.

- GWDetectors `project_fd(!)`: `start_time` and `reference_time` replace `epoch`, and the GMST
  keyword formerly called `reference_time` is now `gmst_time`. Old calls that pass
  `reference_time=` for the GMST time are not rejected: the value is read as the grid reference.
- GWInference `DetectorSignal`: `start_time` and `reference_time` fields replace `epoch`.

### Fixed

- Positional constructors with a grid and a mismatched storage shape raise a
  `DimensionMismatch` instead of recursing; `TimeSeries(vector, grid, (:H1,))` gives a matrix
  series, as the range forms do.
- `TimeGrid` rejects non-finite coordinates and non-positive steps; grids with different
  references (or spectra with different phase references) are no longer `==`.
- Positional range forms reject ranges shorter than two samples, whose spacing is undefined.
- The removed `epoch=` keyword raises an `ArgumentError` that points to the migration guide.
- A plan applied to a series of the other dimensionality raises a `DimensionMismatch`.
- Broadcasting a single-sample spectrum or series checks the reference, spacing and phase
  reference; `reference_time(x, t)` checks that the absolute start is preserved.

### Removed

- **Breaking:** the absolute `epoch =` constructor keyword; use `start_time` and
  `reference_time` (#104).
- **Breaking:** `plan_to_*` and `transform`; use the AbstractFFTs plan API (#108).
- **Breaking:** the TimeseriesTools `powerspectrum` / `energyspectrum` adapters (#109).
