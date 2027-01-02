# GravitationalWaves.jl

[![CI](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://binado.github.io/GravitationalWaves.jl/dev/)
[![code style: fatou](https://img.shields.io/badge/code_style-fatou-black)](https://github.com/jolars/fatou)

Composable Julia packages for gravitational-wave modeling — waveforms, detector projection, noise, matched filtering, inference, and populations. The repository is a Julia workspace where each package keeps its own dependencies, tests, version, and public API.

## Packages

| Package | Purpose | License |
|---------|---------|---------|
| [AbstractWaveforms](packages/AbstractWaveforms) | Shared waveform-generator interface and harmonic assembly | MIT |
| [PhenomWaveforms](packages/PhenomWaveforms) | Native differentiable IMRPhenomD, IMRPhenomX, NRTidalv3, IMRPhenomT, TaylorF2, and TaylorT3 waveforms | GPL-2.0-or-later |
| [EOBWaveforms](packages/EOBWaveforms) | Native differentiable SEOBNRv5HM waveforms | GPL-3.0-or-later |
| [LALWaveforms](packages/LALWaveforms) | Direct `ccall` bindings to LALSimulation waveforms | GPL-2.0-or-later |
| [SurrogateWaveforms](packages/SurrogateWaveforms) | Differentiable NRSur7dq4 / NRSur7dq4v2 time-domain surrogates | MIT |
| [GWSourceParameters](packages/GWSourceParameters) | Lightweight mass, spin, and frame conversions | MIT |
| [GWDetectors](packages/GWDetectors) | Differentiable detector geometry, antenna patterns, timing, and FD projection | MIT |
| [GWDistributions](packages/GWDistributions) | Population distributions for masses, spins, orientations, and redshifts | MIT |
| [GWNoise](packages/GWNoise) | PSD/ASD table loading and stationary Gaussian noise sampling | MIT |
| [GWMatchedFiltering](packages/GWMatchedFiltering) | Whitened FD inner products, SNRs, and Gaussian log-likelihood ratios | MIT |
| [GWInference](packages/GWInference) | Gaussian likelihoods, Turing integration, and Fisher matrices for any callable signal model | MIT |
| [AbstractWaveformsTests](packages/AbstractWaveformsTests) | Shared contract, reference, and gradient test suites for waveform backends | MIT |
| [PythonWaveforms](packages/PythonWaveforms) | Local-only PythonCall adapters around upstream `gwsurrogate` and `pyseobnr` | MIT |

## Quickstart

Generate a native frequency-domain waveform, project it onto Hanford, build a noise metric, and evaluate a Gaussian log-likelihood ratio:

```julia
using PhenomWaveforms, GWDetectors, GWNoise, GWMatchedFiltering
using Random, LinearAlgebra

f = 20.0:0.25:512.0
g = IMRPhenomD(; fmin = 20.0)
p = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)

pol = polarizations(f, p, g)
h = project(pol, sky, detectors.H1; frequencies = f, start_time = 1126259460.0)

noise = GaussianNoise(InterpolatedPSD(sensitivities.H1), f)
metric = NoiseMetric(noise)
data = h + rand(Xoshiro(42), noise)

dot(h, metric, data)              # complex noise-weighted inner product
log_likelihood_ratio(h, data, metric)
```

For repeated evaluations, reuse `noise` and `metric` and write into existing buffers with `polarizations!`, `project!`, `whiten!`, and `rand!`. Swap `IMRPhenomD()` for `LALWaveformGenerator("IMRPhenomD")` to call LALSimulation, or wrap any generator in `FourierTransformed` (with an FFT backend such as `FFTW`) to switch domains.

## Installation

Until the packages are registered in General, install them by subdirectory together with any unregistered runtime dependencies:

```julia
using Pkg

repo = "https://github.com/binado/GravitationalWaves.jl"
Pkg.add([
    PackageSpec(url = repo, subdir = "packages/GWSourceParameters"),
    PackageSpec(url = repo, subdir = "packages/AbstractWaveforms"),
    PackageSpec(url = repo, subdir = "packages/PhenomWaveforms"),
    PackageSpec(url = repo, subdir = "packages/GWDetectors"),
])
```

For `LALWaveforms`, substitute `packages/LALWaveforms` for `packages/PhenomWaveforms`. For population distributions:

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

## Development

### Tests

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

Missing reference fixtures warn locally and fail when `CI=true`. On Linux, Julia loads `libopenlibm` globally, so LAL's math calls differ at the ulp level from glibc. The reference bounds allow for this, so no `LD_PRELOAD` is needed.

### MCP server

[.mcp.json](.mcp.json) registers [JuliaMCP.jl](https://github.com/julia-vscode/JuliaMCP.jl) for MCP clients such as Claude Code. Install it once per machine (Julia 1.12 or newer):

```julia
using Pkg
Pkg.Apps.add(url = "https://github.com/julia-vscode/JuliaMCP.jl")
```

The server runs with the `julia` on your `PATH`; set `JULIA_APPS_JULIA_CMD` to the path of another executable to override it. The first start precompiles and can exceed the client's startup timeout; reconnect once it finishes.

## License

The root [LICENSE](LICENSE) is GPL-2.0-or-later. Individual packages use MIT, GPL-2.0-or-later or GPL-3.0-or-later as listed in the [Packages](#packages) table above; see each package's own `LICENSE` file for details.
