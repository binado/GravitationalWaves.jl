# GravitationalWaves.jl

[![CI](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://binado.github.io/GravitationalWaves.jl/dev/)
[![code style: fatou](https://img.shields.io/badge/code_style-fatou-black)](https://github.com/jolars/fatou)

Composable Julia packages for gravitational-wave modeling — waveforms, detector projection, noise, matched filtering, inference, and populations. The repository is a Julia workspace where each package keeps its own dependencies, tests, version, and public API.

## Packages

| Package | Purpose | License |
|---------|---------|---------|
| [AbstractWaveforms](packages/AbstractWaveforms) | Shared waveform-generator interface and harmonic assembly | MIT |
| [FrequencyDomainWaveforms](packages/FrequencyDomainWaveforms) | Native differentiable TaylorF2, IMRPhenomD, IMRPhenomX, and NRTidalv3 waveforms | GPL-2.0-or-later |
| [TimeDomainWaveforms](packages/TimeDomainWaveforms) | Native differentiable IMRPhenomT and IMRPhenomTHM waveforms | GPL-2.0-or-later |
| [LALWaveforms](packages/LALWaveforms) | Direct `ccall` bindings to LALSimulation waveforms | GPL-2.0-or-later |
| [SurrogateWaveforms](packages/SurrogateWaveforms) | Differentiable NRSur7dq4 / NRSur7dq4v2 time-domain surrogates | MIT |
| [GWParameterConversion](packages/GWParameterConversion) | Dependency-free mass, spin, and frame conversions | GPL-2.0-or-later |
| [GWDetectors](packages/GWDetectors) | Differentiable detector geometry, antenna patterns, timing, and FD projection | MIT |
| [GWDistributions](packages/GWDistributions) | Population distributions for masses, spins, orientations, and redshifts | MIT |
| [GWSeries](packages/GWSeries) | DimensionalData-backed time/frequency series and physical AbstractFFTs plans | MIT |
| [GWNoise](packages/GWNoise) | PSD/ASD table loading and stationary Gaussian noise sampling | MIT |
| [GWMatchedFiltering](packages/GWMatchedFiltering) | Whitened FD inner products, SNRs, and Gaussian log-likelihood ratios | MIT |
| [GWInference](packages/GWInference) | Multi-detector signal models, likelihoods, Turing integration, and Fisher matrices | MIT |
| [AbstractWaveformsTests](packages/AbstractWaveformsTests) | Shared contract, reference, and gradient test suites for waveform backends | MIT |
| [SurrogatePyCallWaveforms](packages/SurrogatePyCallWaveforms) | Local-only PyCall adapter around upstream `gwsurrogate` | MIT |

## Quickstart

Generate a native frequency-domain waveform, project it onto Hanford, build a noise metric, and evaluate a Gaussian log-likelihood ratio:

```julia
using FrequencyDomainWaveforms, GWDetectors, GWNoise, GWMatchedFiltering, GWSeries
using Random, LinearAlgebra

f = 0.0:0.25:512.0
g = IMRPhenomD(; minimum_frequency = 20.0)
p = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)

pol = parent(hphc(f, p, g))
h = project_fd(pol, sky, detectors.H1; frequencies = f, start_time = 1126259460.0)

S = band_psd(TabulatedPSD(sensitivities.H1), f; fmin = 20.0)
noise = GaussianNoise(S, step(f))
metric = NoiseMetric(whitening_factor(noise), step(f))
data = h + rand(Xoshiro(42), noise)

dot(h, metric, data)              # complex noise-weighted inner product
log_likelihood_ratio(h, data, metric)
```

For repeated evaluations, reuse `noise` and `metric` and write into existing buffers with `hphc!`, `project_fd!`, `whiten!`, and `rand!`. Swap `IMRPhenomD()` for `LALWaveformGenerator("IMRPhenomD")` to call LALSimulation, or wrap any generator in `FourierTransformed` (with an FFT backend such as `FFTW`) to switch domains.

## Installation

Until the packages are registered in General, install them by subdirectory together with any unregistered runtime dependencies:

```julia
using Pkg

repo = "https://github.com/binado/GravitationalWaves.jl"
Pkg.add([
    PackageSpec(url = repo, subdir = "packages/GWParameterConversion"),
    PackageSpec(url = repo, subdir = "packages/AbstractWaveforms"),
    PackageSpec(url = repo, subdir = "packages/FrequencyDomainWaveforms"),
    PackageSpec(url = repo, subdir = "packages/GWSeries"),
    PackageSpec(url = repo, subdir = "packages/GWDetectors"),
])
```

For `LALWaveforms`, substitute `packages/LALWaveforms` for `packages/FrequencyDomainWaveforms`. For population distributions:

```julia
Pkg.add([
    PackageSpec(name = "Distributions"),
    PackageSpec(url = "https://github.com/binado/Hubble.jl"),
    PackageSpec(url = repo, subdir = "packages/GWDistributions"),
])
```

## LAL setup

`LALWaveforms` does not bundle LAL. Point it at the directory holding `liblal` and `liblalsimulation` with either (the environment variable takes precedence):

- `LALWAVEFORMS_LIBDIR=/path/to/libs`
- `LALWaveforms.set_libdir!("/path/to/libs")` (saved as a preference), or `LALWaveforms.set_libdir_from_python!()` to detect it from `lalsuite` in the active Python environment.

Loading is lazy: creating an `LALWaveformGenerator` loads the libraries and reports how to configure them if they are missing.

## Development and tests

From the repository root, use `just` (see [justfile](justfile) for all recipes; set `JULIA='julia +1.12'` to pick a Julia version):

```sh
just instantiate                   # install workspace dependencies
just test                          # run Pkg.test() on every workspace member
just test-pkg GWDetectors          # test one package
just fixtures                      # generate local bilby/LAL/surrogate fixtures
just test-integration              # run local AD, SNR, and live reference suites
just fmt                           # format with Fatou (`just fmt-check` matches CI)
just lint                          # lint with Fatou (`just lint-fix` applies safe fixes)
just docs                          # build the documentation site into docs/build/1
```

Every package uses TestItems and accepts a single optional `test_args` tag selector:

| `test_args` | Selection |
|---|---|
| `[]` or `["default"]` | Items without `:integration` (CI suite) |
| `["integration"]` | Items with `:integration`, excluding `:reference` |
| `["reference"]` | All items tagged `:reference` |
| `["all"]` | Every item in the package |

Missing reference fixtures warn locally and fail when `CI=true`. On Linux, Julia loads `libopenlibm` globally, so LAL's math calls differ at the ulp level from glibc (up to ~1e-6 for `IMRPhenomT`). Prefix Julia with `LD_PRELOAD=/lib/x86_64-linux-gnu/libm.so.6` when comparing against Python references on Linux.

## License

The root [LICENSE](LICENSE) is GPL-2.0-or-later. Individual packages use either MIT or GPL-2.0-or-later as listed in the [Packages](#packages) table above; see each package's own `LICENSE` file for details.
