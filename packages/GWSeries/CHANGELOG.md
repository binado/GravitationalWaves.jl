# Changelog

All notable changes to GWSeries are documented here. The format follows
[Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/) and the package
adheres to [Semantic Versioning](https://semver.org/).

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

### Removed

- **Breaking:** the absolute `epoch =` constructor keyword; use `start_time` and
  `reference_time` (#104).
- **Breaking:** `plan_to_*` and `transform`; use the AbstractFFTs plan API (#108).
- **Breaking:** the TimeseriesTools `powerspectrum` / `energyspectrum` adapters (#109).
