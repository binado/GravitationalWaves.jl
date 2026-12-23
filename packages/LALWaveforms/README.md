# LALWaveforms

Frequency- and time-domain compact-binary waveforms from LALSimulation via direct `ccall`, using [bilby](https://bilby-dev.github.io/bilby/) parameter names and units.

## Setup

See [Installation](../../README.md#installation) and [LAL setup](../../README.md#lal-setup) to point `LALWAVEFORMS_LIBDIR` (or `LALWaveforms.set_libdir!`) at the directory containing `liblal` and `liblalsimulation`. The package loads before LAL is configured; libraries load lazily when you construct an `LALWaveformGenerator`.

## Usage

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; minimum_frequency = 20.0)
f = 0.0:0.25:1024.0   # DC-aligned bands such as 20.0:0.25:1024.0 also work
params = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3)

h = hphc(f, params, generator)  # FrequencySeries (:plus, :cross)
hphc!(h, params, generator)     # overwrites h

p = waveform_parameters(generator, params)  # check and convert once
hphc(f, p, generator)                       # same waveform on any valid grid
```

Parameters are a `NamedTuple` with bilby's names (keys that do not describe the source are ignored), a `CBCParameters`, or the result of `waveform_parameters` for the same generator. Invalid masses, distances and spins, and spins the approximant does not support, throw `ArgumentError` before the waveform call. LAL itself judges tides and eccentricity and reports a `LALError`. Grids and `dt` are checked on every evaluation.

## Domain and options

- The default constructor picks LAL's native domain (preferring frequency when both exist). Pass `LALWaveformGenerator{FrequencyDomain}("IMRPhenomT")` or `LALWaveformGenerator{TimeDomain}("TaylorF2")` to request conversion, or wrap in `FourierTransformed(generator)` with an FFT backend such as `FFTW`.
- For time-domain models, call `hphc(params, LALWaveformGenerator("IMRPhenomT"); dt = 1/4096)` to receive a `TimeSeries` on LAL's native span (explicit time grids and `maximum_frequency` are not supported).
- Optional `lambda_1` / `lambda_2` (or `Tides` in `CBCParameters`) specify nonnegative tidal deformabilities. Constructor `lal_dict` accepts string or symbol keys with float, `Int32`, or string values.

## Tests

From the repository root (see [Development and tests](../../README.md#development-and-tests) for Linux `LD_PRELOAD` and fixture details):

```sh
just test-pkg LALWaveforms
```

## License

GPL-2.0-or-later; see [LICENSE](LICENSE).
