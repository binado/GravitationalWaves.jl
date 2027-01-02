# LALWaveforms

Frequency- and time-domain compact-binary waveforms from LALSimulation via direct `ccall`, using [bilby](https://bilby-dev.github.io/bilby/) parameter names and units.

## Setup

See [Installation](../../README.md#installation) and [LAL setup](../../README.md#lal-setup) to point `LALWAVEFORMS_LIBDIR` (or `LALWaveforms.set_libdir!`) at the directory containing `liblal` and `liblalsimulation`. The package loads before LAL is configured; libraries load lazily when you construct an `LALWaveformGenerator`.

## Usage

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; fmin = 20.0)
f = 0.0:0.25:1024.0   # DC-aligned bands such as 20.0:0.25:1024.0 also work
params = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3)

h = polarizations(f, params, generator)  # (frequency, polarization) matrix
polarizations!(h, f, params, generator)  # overwrites h
```

Parameters are a `NamedTuple` with bilby's names (keys that do not describe the source are ignored) or a `CBCParameters`. Invalid masses, distances and spins, and spins the approximant does not support, throw `ArgumentError` before the waveform call. LAL itself judges tides and eccentricity and reports a `LALError`. Grids and `dt` are checked on every evaluation.

## Domain and options

- The default constructor picks LAL's native domain (preferring frequency when both exist). Pass `LALWaveformGenerator{FrequencyDomain}("IMRPhenomT")` or `LALWaveformGenerator{TimeDomain}("TaylorF2")` to request conversion, or wrap in `FourierTransformed` with an FFT backend such as `FFTW`.
- For time-domain models, call `polarizations(params, LALWaveformGenerator("IMRPhenomT"); dt = 1/4096)` to receive `(; t, h)` on LAL's native span (explicit time grids and `fmax` are not supported).
- Optional `lambda_1` / `lambda_2` (or `Tides` in `CBCParameters`) specify nonnegative tidal deformabilities. Constructor `lal_dict` accepts string or symbol keys with float, `Int32`, or string values.
- For native frequency-domain approximants, pass `cutoff = :default` to send `f_max = 0` to `XLALSimInspiralChooseFDWaveform` so LAL applies the approximant's intrinsic ending frequency (such as Schwarzschild ISCO or tidal contact frequency for `TaylorF2`) while still masking to `fmin ≤ f ≤ fmax`.

## Tests

From the repository root (see [Tests](../../README.md#tests) for fixture details):

```sh
just test-pkg LALWaveforms
```

## License

GPL-2.0-or-later; see [LICENSE](LICENSE).
