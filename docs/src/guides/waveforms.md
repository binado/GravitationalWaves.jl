# Waveforms

All waveform backends implement the interface defined by
[AbstractWaveforms](../api/abstract-waveforms.md). A concrete `AbstractWaveformGenerator`
holds fixed model configuration and can be reused across parameter draws.

## Shared interface

Pass a uniform range or vector to `hphc`. The generator determines the units and output
series type (`FrequencySeries` or `TimeSeries`), always with channels `(:plus, :cross)`.

```@example waveforms
using AbstractWaveforms, FrequencyDomainWaveforms, TimeDomainWaveforms, FFTW

params = (
    mass_1 = 36.0, mass_2 = 29.0,
    luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3,
    a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π),
)

g = IMRPhenomD(; minimum_frequency = 20.0, reference_frequency = 50.0)
f = 0.0:0.25:1024.0
validate_parameters(f, params, g)
H = hphc(f, params, g)
hphc!(H, params, g)
size(H), domain(g)
```

Wrap any generator in `FourierTransformed` (with an `AbstractFFTs` backend such as `FFTW`)
to switch between frequency and time domains:

```@example waveforms
model = IMRPhenomT(; minimum_frequency = 20.0, reference_frequency = 30.0)
t = -0.5:1/4096:0.05
ht = hphc(t, params, model)

w = FourierTransformed(model; taper = (0.2, 0.0))
Hf = hphc(20.0:0.25:1024.0, params, w; time_samples = 8192)
size(ht), size(Hf)
```

Time-to-frequency transforms require an explicit FFT length `time_samples = N` (or one
recorded in a `SpectralGrid`) because a band alone does not determine `dt`. The model span
must fit in `N` samples at `dt = 1 / (N * step(f))`.

Every generator provides `approximant`, `reference_frequency`, `minimum_frequency`, and
`maximum_frequency`, plus capability queries `domain`, `supports_tides`, `spin_support`,
and `is_differentiable`.

## FrequencyDomainWaveforms

Pure-Julia, differentiable frequency-domain compact-binary waveforms with bilby parameter
names, units, and conventions.

| Generator | Model |
|---|---|
| `TaylorF2()` | Post-Newtonian stationary-phase inspiral, aligned spins |
| `IMRPhenomD()` | Aligned-spin inspiral-merger-ringdown (Husa et al. 2016, Khan et al. 2016) |
| `IMRPhenomXAS()` | Default aligned-spin quadrupole IMR (Pratten et al. 2020) |
| `IMRPhenomXP()` | Precessing binary black hole with co-precessing (2,2) mode |
| `IMRPhenomXPHM()` | Precessing binary black hole with (2,1), (2,2), (3,2), (3,3), and (4,4) modes |
| `IMRPhenomXAS_NRTidalv3()` | PhenomXAS with NRTidalv3 tides (Abac et al. 2023); optional `lambda_1`, `lambda_2` |

`hphc`, `hphc!`, `amplitude_phase`, and `amplitude_phase!` do **not** validate inputs — call
`validate_parameters` on the host first. All six models support ForwardDiff:

```@example waveforms
using ForwardDiff

loss(x) = sum(abs2, hphc(f, merge(params, (; mass_1 = x[1], mass_2 = x[2])), g)[:, 1])
ForwardDiff.gradient(loss, [36.0, 29.0])
```

The four aligned models also support Mooncake, Enzyme (forward and reverse mode, allocating
and in-place), and an optional Reactant CPU extension:

| Backend | Allocating (`hphc`, `amplitude_phase`) | In-place (`hphc!`, `amplitude_phase!`) |
|---|---|---|
| ForwardDiff, Mooncake | yes | not covered by AD tests |
| Enzyme (native, forward and reverse) | yes | yes |
| Enzyme with Reactant (compiled, CPU) | yes | yes |

```julia
using Enzyme, Reactant
Reactant.set_default_backend("cpu")

parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], a_1 = x[3], a_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, hphc(f, parameters(x), g))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

input = Reactant.to_rarray([28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1])
compiled = @allowscalar @compile derivative(input)
```

Compiled Reactant functions bake in the grid, generator, and untracked constants; out-of-range
inputs return `NaN`/`Inf` instead of throwing, so validate on the host before compiling and
calling.

## TimeDomainWaveforms

Native Julia implementations of `IMRPhenomT` and `IMRPhenomTHM` for aligned-spin binary
black holes. `IMRPhenomTHM` adds `(2, ±1)`, `(3, ±3)`, `(4, ±4)`, and `(5, ±5)` harmonics;
odd-`m` modes are skipped when normalized mass difference and absolute spin difference are
both below `1e-10`.

Use `hphc(params, g; dt)` for the model's native span, `spherical_modes(t, params, g)` for
individual modes, or `AbstractWaveforms.polarizations(t, params, g)` for irregular times.

## LALWaveforms

Direct `ccall` bindings to LALSimulation sharing the same interface. See
[LAL setup](../getting-started.md#lal-setup) for configuring `LALWAVEFORMS_LIBDIR`.

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; minimum_frequency = 20.0)
h = hphc(0.0:0.25:1024.0, params, generator)
```

For time-domain models, call `validate_parameters(params, generator; dt)` before
`hphc(params, generator; dt)` because LAL can crash on invalid masses.

## SurrogateWaveforms

Differentiable Julia ports of `NRSur7dq4` and `NRSur7dq4v2` from `gwsurrogate`, supporting
ForwardDiff and Mooncake. Set `GWSURROGATES_DATA_DIR` to a directory containing the HDF5
files to skip automatic downloading into Scratch.

```julia
using SurrogateWaveforms

sur = SurrogateWaveforms.load_coorbital(:NRSur7dq4)
dyn = SurrogateWaveforms.load_dynamics(:NRSur7dq4)
```

`gwsurrogate`'s C++ spline selects the wrong interval for an isolated point in the final
interval of a short knot window; `SurrogateWaveforms` intentionally uses the corrected
natural spline there. Model data come from Zenodo record
[10.5281/zenodo.22257361](https://doi.org/10.5281/zenodo.22257361) (CC-BY-4.0); cite the
record and Field et al., [JOSS 10(107), 7073](https://joss.theoj.org/papers/10.21105/joss.07073).
