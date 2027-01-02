# Waveforms

All waveform backends implement the interface defined by
[AbstractWaveforms](../api/abstract-waveforms.md). A concrete `AbstractWaveformGenerator`
holds fixed model configuration and can be reused across parameter draws.

## Shared interface

Pass a uniform range or vector to `polarizations`. The result is a `(length(x), 2)`
matrix with the plus and cross polarizations as columns, complex for a frequency-domain generator
and real for a time-domain one. Arrays carry no coordinates, so keep `f` or `t` next to them.

```@example waveforms
using AbstractWaveforms, PhenomWaveforms, FFTW

params = (
    mass_1 = 36.0, mass_2 = 29.0,
    luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3,
    chi_1 = 0.5, chi_2 = -0.3,
)

g = IMRPhenomD(; fmin = 20.0, fref = 50.0)
f = 0.0:0.25:1024.0
H = polarizations(f, params, g)
polarizations!(H, f, params, g)
size(H), domain(g)
```

### Parameters

Every generator accepts a `NamedTuple` with bilby's names or a `CBCParameters`, and gives the same
waveform for both. A `NamedTuple` may be a joint sample: keys that do not describe the source, such
as `ra` or `geocent_time`, are ignored. So are misspelled optional keys; `CBCParameters(θ)` detects
them. See [Samples to sources](parameters.md#Samples-to-sources) for this and for other coordinates.

Every call checks the source, the grid and the destination. It throws `ArgumentError` for values
the model does not support, such as in-plane spins in an aligned-spin model.

### Transform between domains

Wrap any generator in `FourierTransformed` (with an `AbstractFFTs` backend such as `FFTW`)
to switch between frequency and time domains:

```@example waveforms
model = IMRPhenomT(; fmin = 20.0, fref = 30.0)
t = -0.5:1/4096:0.05
ht = polarizations(t, params, model)

w = FourierTransformed(model; ntimes = 8192, taper = (0.2, 0.0))
Hf = polarizations(20.0:0.25:1024.0, params, w)
size(ht), size(Hf)
```

A time-domain model needs the FFT length `ntimes = N`, because a band alone does not determine
`dt`. The model span must fit in `N` samples at `dt = 1 / (N * step(f))`.

Every generator provides `approximant`, `fref`, `fmin`, and
`fmax`, plus capability queries `domain`, `supports_tides`, `spin_support`,
and `isdifferentiable`.

## PhenomWaveforms

Pure-Julia, differentiable phenomenological waveforms and `TaylorF2`, with bilby parameter names,
units, and conventions.

### Frequency-domain models

| Generator | Model |
|---|---|
| `TaylorF2()` | Post-Newtonian stationary-phase inspiral: phase to 4.5PN without spins and to 4PN with aligned spins, beyond LAL |
| `IMRPhenomD()` | Aligned-spin inspiral-merger-ringdown (Husa et al. 2016, Khan et al. 2016) |
| `IMRPhenomXAS()` | Default aligned-spin quadrupole IMR (Pratten et al. 2020) |
| `IMRPhenomXP()` | Precessing binary black hole with co-precessing (2,2) mode |
| `IMRPhenomXPHM()` | Precessing binary black hole with (2,1), (2,2), (3,2), (3,3), and (4,4) modes |
| `IMRPhenomXAS_NRTidalv3()` | PhenomXAS with NRTidalv3 tides (Abac et al. 2023); optional `lambda_1`, `lambda_2` |

`amplitude(f, params, g)` and `phase(f, params, g)` return the two parts of `amplitude_phase`
for the aligned-spin frequency-domain models. For `IMRPhenomD`, `chirp_time` gives the time in
seconds from a starting frequency to the model's merger-ringdown amplitude peak:

```@example waveforms
chirp_time(20.0, params, g)
```

Before writing any sample, evaluation throws `ArgumentError` when the end of the grid, the
configured `fmax` or the active model cutoff does not exceed the starting frequency. The
cutoff falls with the total mass (`TaylorF2` uses the Schwarzschild ISCO by default; pass
`cutoff = nothing` to disable it). A valid grid that lies above the cutoff or `fmax` gives
zeros.

All six support ForwardDiff:

```@example waveforms
using ForwardDiff

loss(x) = sum(abs2, polarizations(f, merge(params, (; mass_1 = x[1], mass_2 = x[2])), g)[:, 1])
ForwardDiff.gradient(loss, [36.0, 29.0])
```

The four aligned ones also support Mooncake, Enzyme (forward and reverse mode, allocating
and in-place), and an optional Reactant CPU extension:

| Backend | Allocating (`polarizations`, `amplitude_phase`) | In-place (`polarizations!`, `amplitude_phase!`) |
|---|---|---|
| ForwardDiff, Mooncake | yes | not covered by AD tests |
| Enzyme (native, forward and reverse) | yes | yes |
| Enzyme with Reactant (compiled, CPU) | yes | yes |

```julia
using Enzyme, Reactant
Reactant.set_default_backend("cpu")

parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], chi_1 = x[3], chi_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, polarizations(f, parameters(x), g))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

input = Reactant.to_rarray([28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1])
compiled = @allowscalar @compile derivative(input)
```

Compiled Reactant functions bake in the grid, generator, and untracked constants. Traced calls
skip the physical checks, because traced values are unknown while compiling: out-of-range inputs
can return `NaN`/`Inf` instead of throwing. Check concrete values with an ordinary
`polarizations(f, params, g)` on the host before compiling and calling.

### Time-domain models

Native Julia implementations of `IMRPhenomT` and `IMRPhenomTHM` for aligned-spin binary
black holes. `IMRPhenomTHM` adds `(2, ±1)`, `(3, ±3)`, `(4, ±4)`, and `(5, ±5)` harmonics;
odd-`m` modes are skipped when normalized mass difference and absolute spin difference are
both below `1e-10`.

Evaluation throws `ArgumentError` when the minimum or reference frequency of the generator lies
above the peak frequency of the binary.

Use `polarizations(params, g; dt)` for `(; t, h)` over the model's native span, `spherical_modes(t, params, g)` for
individual modes, or `AbstractWaveforms.raw_polarizations(t, params, g)` for irregular times.

`TaylorT3` is a post-Newtonian inspiral with the phase orders of `TaylorF2` and the
amplitude of the (2, ±2) modes to 4PN order (3.5PN for the spin terms), for low-frequency bands of light binaries. Its `fmax` keyword stops at the upper band edge. Times are
relative to the formal coalescence, and neither they nor the phase at `fref` depend on the band.
It ends at the ISCO frequency or where its frequency stops rising, at about `1700 / M` Hz for equal
masses without spins and a total mass of `M` solar masses.

## EOBWaveforms

Native Julia port of the effective-one-body waveform `SEOBNRv5HM` from `pyseobnr`, for aligned-spin
binary black holes. Each call computes the orbit once, with a
postadiabatic approximation of the early inspiral unless `postadiabatic = false`. The `modes` keyword selects the modes to
return by their positive-`m` labels, as in `PySEOBNRGenerator`, among `(2, 2)`, `(2, 1)`,
`(3, 3)`, `(3, 2)`, `(4, 4)`, `(4, 3)` and `(5, 5)`; each brings its negative-`m` partner. All but
`(5, 5)` are returned by default.

```julia
using EOBWaveforms

g = SEOBNRv5HM(; fmin = 20.0)
(; t, h) = polarizations(params, g; dt = 1 / 4096)
```

ForwardDiff and Mooncake (with `ChainRulesCore` loaded) give first derivatives. Higher ones are not
available. The package is GPL-3.0-or-later, like `pyseobnr`.

## LALWaveforms

Direct `ccall` bindings to LALSimulation sharing the same interface. See
[LAL setup](../getting-started.md#LAL-setup) for configuring `LALWAVEFORMS_LIBDIR`.

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; fmin = 20.0)
h = polarizations(0.0:0.25:1024.0, params, generator)
```

Every call checks the source before the waveform call, because LAL can crash on invalid masses.
In-plane spins on an approximant whose `spin_support` is `:aligned`, and any spin when it is
`:none`, throw `ArgumentError`. LAL itself decides on tides and eccentricity and reports a
`LALError`.

## SurrogateWaveforms

Differentiable Julia ports of `NRSur7dq4` and `NRSur7dq4v2` from `gwsurrogate`, supporting
ForwardDiff and Mooncake. Set `GWSURROGATES_DATA_DIR` to a directory containing the HDF5
files to skip automatic downloading into Scratch.

```julia
using SurrogateWaveforms

sur = NRSur7dq4(; fref = 25.0)
θ = (; mass_1 = 40.0, mass_2 = 20.0, a_1 = 0.6, a_2 = 0.5, tilt_1 = 0.9, tilt_2 = 2.0,
    phi_12 = 0.7, phi_jl = 1.1, luminosity_distance = 500.0, theta_jn = 0.6, phase = 0.4)
(; t, h) = polarizations(θ, sur; dt = 1 / 4096)
```

- The first call downloads and caches the model data; `path` selects another file. Every call reads
  the file again, so to build many generators, load the model once with
  `SurrogateWaveforms.PrecessingSurrogate` and pass it to `SurrogateWaveforms.PrecessingGenerator`.
- The generator takes the same parameters as the other backends, with
  `mass_ratio = mass_2 / mass_1 ≤ 1`, and converts them to the model's own conventions.
- Spins are defined at `fref`. Precessing spins need `fref > 0`;
  aligned spins also accept `fref = 0`, the start of the model.
- Modes of precessing binaries depend on `theta_jn` and `phase`, because bilby's spin angles refer
  to the total angular momentum and the line of sight. Only for aligned spins does one set of
  modes serve every viewing angle.
- Nonzero tides or eccentricity throw `ArgumentError`.
- The models are trained for `mass_1 / mass_2 ≤ 4` and spin magnitudes up to 0.8, and other binaries
  throw `ArgumentError`. Pass `extrapolate = true` to the generator to allow `mass_1 / mass_2 ≤ 6`
  and spin magnitudes up to 1, where the models are less accurate. Check that a prior stays inside
  the range you choose. The dimensionless kernels do not check it.

`SurrogateWaveforms` aims at a small mismatch with `gwsurrogate` in the noise of third-generation
detectors, not at equality sample by sample: it evolves the orbit with a more accurate integrator. The
package README lists the differences and the mismatches. Model data come from Zenodo record
[10.5281/zenodo.22257361](https://doi.org/10.5281/zenodo.22257361) (CC-BY-4.0); cite the
record and Field et al., [JOSS 10(107), 7073](https://joss.theoj.org/papers/10.21105/joss.07073).
