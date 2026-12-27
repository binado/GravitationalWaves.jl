# Waveforms

All waveform backends implement the interface defined by
[AbstractWaveforms](../api/abstract-waveforms.md). A concrete `AbstractWaveformGenerator`
holds fixed model configuration and can be reused across parameter draws.

## Shared interface

Pass a uniform range or vector to `hphc`. The result is a `(length(x), 2)`
matrix with the plus and cross polarizations as columns, complex for a frequency-domain generator
and real for a time-domain one. Arrays carry no coordinates, so keep `f` or `t` next to them.

```@example waveforms
using AbstractWaveforms, FrequencyDomainWaveforms, TimeDomainWaveforms, FFTW

params = (
    mass_1 = 36.0, mass_2 = 29.0,
    luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3,
    chi_1 = 0.5, chi_2 = -0.3,
)

g = IMRPhenomD(; fmin = 20.0, fref = 50.0)
f = 0.0:0.25:1024.0
H = hphc(f, params, g)
hphc!(H, f, params, g)
size(H), domain(g)
```

### Parameters

Every generator accepts the same three forms of parameters and gives the same waveform for each:

| Input | What a call does |
|---|---|
| `NamedTuple` with bilby's names | Selects the source keys, checks the binary, prepares it |
| `CBCParameters` | Prepares it |
| Result of `waveform_parameters(g, params)` | Uses it as it is |

A `NamedTuple` may be a joint sample: keys that do not describe the source, such as `ra` or
`geocent_time`, are ignored. So are misspelled optional keys; `CBCParameters(θ)` detects them.
See [Samples to sources](parameters.md#Samples-to-sources) for this and for other coordinates.

### Prepare once and reuse

Each call with a `NamedTuple` or `CBCParameters` checks the source and computes the model values
that do not depend on the grid. To evaluate one binary several times, do this once:

```@example waveforms
p = waveform_parameters(g, params)
H == hphc(f, p, g)
```

```@example waveforms
coarse = hphc(0.0:1.0:512.0, p, g)   # another grid
hphc!(H, f, p, g)                    # an existing matrix
waveform_parameters(g, p) === p
```

A prepared value belongs to the generator configuration that made it, because the reference
frequency can change the physical spins. Any other configuration throws `ArgumentError`. Prepare
again from the source for another generator or another draw.

Preparation throws `ArgumentError` for values the model does not support, such as in-plane spins
in an aligned-spin model. Grids, time steps and destinations are checked at every evaluation,
also for prepared values.

### Transform between domains

Wrap any generator in `FourierTransformed` (with an `AbstractFFTs` backend such as `FFTW`)
to switch between frequency and time domains:

```@example waveforms
model = IMRPhenomT(; fmin = 20.0, fref = 30.0)
t = -0.5:1/4096:0.05
ht = hphc(t, params, model)

w = FourierTransformed(model; ntimes = 8192, taper = (0.2, 0.0))
Hf = hphc(20.0:0.25:1024.0, params, w)
size(ht), size(Hf)
```

A time-domain model needs the FFT length `ntimes = N`, because a band alone does not determine
`dt`. The model span must fit in `N` samples at `dt = 1 / (N * step(f))`.

Every generator provides `approximant`, `fref`, `fmin`, and
`fmax`, plus capability queries `domain`, `supports_tides`, `spin_support`,
and `isdifferentiable`.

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

Before writing any sample, evaluation throws `ArgumentError` when the end of the grid, the
configured `fmax` or the model cutoff does not exceed the starting frequency. The
cutoff falls with the total mass; `TaylorF2` has none. A valid grid that lies above the cutoff
or `fmax` gives zeros.

All six models support ForwardDiff. Call `waveform_parameters` inside the differentiated function
if you use it, because a value prepared outside is a constant:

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

parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], chi_1 = x[3], chi_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, hphc(f, parameters(x), g))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

input = Reactant.to_rarray([28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1])
compiled = @allowscalar @compile derivative(input)
```

Compiled Reactant functions bake in the grid, generator, and untracked constants. Traced calls
skip the physical checks, because traced values are unknown while compiling: out-of-range inputs
can return `NaN`/`Inf` instead of throwing. Check concrete values with
`waveform_parameters(g, params)` on the host before compiling and calling.

## TimeDomainWaveforms

Native Julia implementations of `IMRPhenomT` and `IMRPhenomTHM` for aligned-spin binary
black holes. `IMRPhenomTHM` adds `(2, ±1)`, `(3, ±3)`, `(4, ±4)`, and `(5, ±5)` harmonics;
odd-`m` modes are skipped when normalized mass difference and absolute spin difference are
both below `1e-10`.

Preparation throws `ArgumentError` when the minimum or reference frequency of the generator lies
above the peak frequency of the binary.

Use `hphc(params, g; dt)` for `(; t, h)` over the model's native span, `spherical_modes(t, params, g)` for
individual modes, or `AbstractWaveforms.polarizations(t, params, g)` for irregular times.

## EOBWaveforms

Native Julia port of the effective-one-body waveform `SEOBNRv5HM` from `pyseobnr`, for aligned-spin
binary black holes. It returns the `(2, ±2)` modes only. `waveform_parameters(g, params)` integrates
the orbit, so prepare the parameters to evaluate one binary on several grids.

```julia
using EOBWaveforms

g = SEOBNRv5HM(; fmin = 20.0)
(; t, h) = hphc(params, g; dt = 1 / 4096)
```

ForwardDiff and Mooncake (with `ChainRulesCore` loaded) give first derivatives. Higher ones are not
available. The package is GPL-3.0-or-later, like `pyseobnr`.

## LALWaveforms

Direct `ccall` bindings to LALSimulation sharing the same interface. See
[LAL setup](../getting-started.md#LAL-setup) for configuring `LALWAVEFORMS_LIBDIR`.

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; fmin = 20.0)
h = hphc(0.0:0.25:1024.0, params, generator)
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
(; t, h) = hphc(θ, sur; dt = 1 / 4096)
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

## Migrating to prepared parameters

`GWParameterConversion` is now `GWSourceParameters`; replace `using GWParameterConversion` with
`using GWSourceParameters`. There is no compatibility package.

### From `validate_parameters`

`validate_parameters` is removed, because every call checks its input. Drop the call, or prepare
the parameters if you evaluate them more than once:

```julia
# Before
validate_parameters(f, params, g)
h = hphc(f, params, g)

# After
h = hphc(f, params, g)

# After, for repeated evaluation
p = waveform_parameters(g, params)
h = hphc(f, p, g)
```

`waveform_parameters` does not see the grid, so an invalid grid or `dt` now fails at evaluation.
Negative `a_1` or `a_2` now throw: use the signed `chi_1` and `chi_2`. The surrogates also reject
binaries outside their trained range unless the generator has `extrapolate = true`.

### Surrogate constructors

The surrogate generators take `fref` and `fmin`, like the other packages,
instead of `f_ref` and `f_low`. The dimensionless kernels keep the short names, whose unit is cycles
per total mass.

`SurrogatePyCallWaveforms.load_generator(path; model = :NRSur7dq4, f_ref)` is now
`PyCallGenerator("NRSur7dq4"; path, fref)`. Its `ℓmax` defaults to the largest of
the model, which is 5 instead of 4 for `NRSur7dq4v2`.

### From Cartesian surrogate tuples

Both surrogate adapters now take CBC parameters at the reference frequency of the generator. For
aligned spins:

```julia
# Before
params = (; total_mass = 60.0, mass_ratio = 2.0, luminosity_distance = 500.0,
    spin_1 = (0.0, 0.0, 0.3), spin_2 = (0.0, 0.0, -0.2), inclination = 0.7, phi_ref = 0.4)

# After
params = (; total_mass = 60.0, mass_ratio = 1 / 2.0, luminosity_distance = 500.0,
    chi_1 = 0.3, chi_2 = -0.2, theta_jn = 0.7, phase = 0.4)
```

| Before | After |
|---|---|
| `mass_ratio = mass_1 / mass_2 ≥ 1` | `mass_ratio = mass_2 / mass_1 ≤ 1` |
| `spin_1`, `spin_2` along the orbital angular momentum | `chi_1`, `chi_2` |
| `spin_1`, `spin_2` with in-plane components | `a_1`, `a_2`, `tilt_1`, `tilt_2`, `phi_12`, `phi_jl` |
| `inclination` | `theta_jn` (equal only for aligned spins) |
| `phi_ref` | `phase` |
| `init_quat`, `init_orbphase` | No replacement |

The old keys throw `ArgumentError`, and so does a mass ratio above 1. Nothing is inferred from the
size of the ratio. There is no automatic conversion for precessing spins: Cartesian components
alone do not determine bilby's angles without the frame they refer to.
