# GravitationalWaves.jl

Composable Julia packages for gravitational-wave modeling — waveforms, detector projection,
noise, matched filtering, inference, and populations. The repository is a Julia workspace
where each package keeps its own dependencies, tests, version, and public API.

## Packages

| Package | Purpose | License |
|---|---|---|
| [AbstractWaveforms](api/abstract-waveforms.md) | Shared waveform-generator interface and harmonic assembly | MIT |
| [FrequencyDomainWaveforms](api/frequency-domain-waveforms.md) | Native differentiable TaylorF2, IMRPhenomD, IMRPhenomX, and NRTidalv3 waveforms | GPL-2.0-or-later |
| [TimeDomainWaveforms](api/time-domain-waveforms.md) | Native differentiable IMRPhenomT and IMRPhenomTHM waveforms | GPL-2.0-or-later |
| [LALWaveforms](api/lal-waveforms.md) | Direct `ccall` bindings to LALSimulation waveforms | GPL-2.0-or-later |
| [SurrogateWaveforms](api/surrogate-waveforms.md) | Differentiable NRSur7dq4 / NRSur7dq4v2 time-domain surrogates | MIT |
| [GWSeries](api/gw-series.md) | DimensionalData-backed time/frequency series and physical AbstractFFTs plans | MIT |
| [GWSourceParameters](api/gw-source-parameters.md) | Lightweight source conventions, checked binaries, and mass, spin, and frame conversions | MIT |
| [GWDetectors](api/gw-detectors.md) | Differentiable detector geometry, antenna patterns, timing, and FD projection | MIT |
| [GWNoise](api/gw-noise.md) | PSD/ASD table loading and stationary Gaussian noise sampling | MIT |
| [GWMatchedFiltering](api/gw-matched-filtering.md) | Whitened FD inner products, SNRs, and Gaussian log-likelihood ratios | MIT |
| [GWInference](api/gw-inference.md) | Multi-detector signal models, likelihoods, Turing integration, and Fisher matrices | MIT |
| [GWDistributions](api/gw-distributions.md) | Population distributions for masses, spins, orientations, and redshifts | MIT |

Two additional helper packages live outside the documentation API build:
`AbstractWaveformsTests` (shared contract, reference, and gradient test suites) and
`SurrogatePyCallWaveforms` (local-only PyCall adapter around upstream `gwsurrogate`).

## Quickstart

Generate a native frequency-domain waveform, project it onto Hanford, prepare a noise metric,
and evaluate a Gaussian log-likelihood ratio:

```@example quickstart
using FrequencyDomainWaveforms, GWDetectors, GWNoise, GWMatchedFiltering, GWSeries
using Random, LinearAlgebra

f = 0.0:0.25:512.0
g = IMRPhenomD(; fmin = 20.0)
# One joint sample: the waveform reads the source, the projection the sky position and time.
θ = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3,
    ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)

pol = parent(hphc(f, θ, g))
h = project(pol, θ, detectors.H1; frequencies = f, start_time = 1126259460.0)

S = band_psd(TabulatedPSD(sensitivities.H1), f; fmin = 20.0)
noise = GaussianNoise(S, step(f))
metric = NoiseMetric(whitening_factor(noise), step(f))
data = h + rand(Xoshiro(42), noise)

(; inner = dot(h, metric, data), logL = log_likelihood_ratio(h, data, metric))
```

## Where to go next

- [Getting Started](getting-started.md) covers subdirectory installation, LAL setup, and shared conventions.
- Examples plot [Frequency-domain waveforms](examples/fd-waveforms.md), [Time-domain waveforms](examples/td-waveforms.md), [Populations](examples/population.md), [Detector PSDs and noise](examples/noise-and-psd.md), and a GW150914-like [Fisher matrix](examples/fisher.md).
- Guides walk through [Waveforms](guides/waveforms.md), [Series and FFTs](guides/series.md), [Parameters and Coordinates](guides/parameters.md), [Detectors and Noise](guides/detectors-and-noise.md), [Matched Filtering and Inference](guides/inference.md), and [Populations](guides/populations.md).
- The [API Reference](api/abstract-waveforms.md) collects public docstrings per package.
- The [Developer Guide](developer.md) documents workspace commands, test tags, reference fixtures, and General registration order.
