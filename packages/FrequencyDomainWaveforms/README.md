# FrequencyDomainWaveforms

Pure-Julia, differentiable frequency-domain compact-binary waveforms implementing [AbstractWaveforms](../AbstractWaveforms) with [bilby](https://bilby-dev.github.io/bilby/)'s parameter names, units, and conventions. No LAL installation is required.

| Generator | Model |
|---|---|
| `TaylorF2()` | Post-Newtonian stationary-phase inspiral, aligned spins, optional SPA amplitude corrections |
| `IMRPhenomD()` | Aligned-spin inspiral-merger-ringdown (Husa et al. 2016, Khan et al. 2016) |
| `IMRPhenomXAS()` | Default aligned-spin quadrupole IMR (Pratten et al. 2020) |
| `IMRPhenomXP()` | Precessing binary black hole with co-precessing (2,2) mode |
| `IMRPhenomXPHM()` | Precessing binary black hole with (2,1), (2,2), (3,2), (3,3), and (4,4) modes |
| `IMRPhenomXAS_NRTidalv3()` | PhenomXAS with NRTidalv3 tides (Abac et al. 2023); optional `lambda_1`, `lambda_2` |

## Usage

```julia
using FrequencyDomainWaveforms

generator = IMRPhenomD(; reference_frequency = 50.0, minimum_frequency = 20.0)
f = range(0, 1024; step = 0.25)
params = (
    chirp_mass = 28.0, mass_ratio = 0.8,   # or mass_1, mass_2 (detector-frame solar masses)
    luminosity_distance = 500.0,           # Mpc
    theta_jn = 0.4, phase = 1.3,
    a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π),
)

h = hphc(f, params, generator)             # FrequencySeries (:plus, :cross)
hphc!(h, params, generator)                # in place
(; amplitude, phase) = amplitude_phase(f, params, generator)
```

All models share the same generator types as [LALWaveforms](../LALWaveforms), so callers can switch backends cleanly.

### Prepared parameters

Every call checks the source, the grid and the destination, and throws before writing samples. To check and convert a source once, prepare it:

```julia
p = waveform_parameters(generator, params)  # checks the source, computes the model coefficients
h = hphc(f, p, generator)                   # checks only the grid and the cutoff
hphc!(h, p, generator)
```

A prepared value is trusted and holds no grid, so it serves any number of grids. It belongs to the generator that made it; another generator throws. Keys of `params` that do not describe the source, such as sky position, are ignored.

The intrinsic cutoff of every model except `TaylorF2` falls with the total mass. Evaluation throws `ArgumentError` when the cutoff, the end of the grid or `maximum_frequency` does not exceed the starting frequency. A valid grid that lies above the cutoff or `maximum_frequency` gives zeros.

### Precessing binaries

For `IMRPhenomXP` and `IMRPhenomXPHM`, supply spin magnitudes and angles at `reference_frequency` (`0` selects `minimum_frequency`). Only `hphc` / `hphc!` are defined (no single `amplitude_phase`).

```julia
precessing = merge(params, (; tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1, phi_jl = 2.5))
g = IMRPhenomXPHM(; reference_frequency = 50.0)
h = hphc(f, precessing, g)
hphc!(h, CBCParameters(precessing), g)
```

### Time-domain output

Wrap any generator in `FourierTransformed` with an FFT backend loaded:

```julia
using FFTW

t = range(-3.5; step = 1 / 2048, length = 8192)
ht = hphc(t, params, FourierTransformed(generator))  # TimeSeries, merger at t = 0
```

### Typed parameters

Typed `CBCParameters` (re-exported from [GWSourceParameters](../GWSourceParameters)) are also accepted. Black-hole models take `AlignedSpins` (or `PrecessingSpins` for XP/XPHM) with `NoTides` and `QuasiCircular`; `IMRPhenomXAS_NRTidalv3` also accepts `Tides`. Components a model does not use are dropped when they are exactly zero and rejected otherwise.

```julia
p = CBCParameters(params)
p = CBCParameters(p; spins = AlignedSpins(p.spins))  # checks tilts are 0 or π
h = hphc(f, p, generator)
```

## Automatic differentiation

All six models support **ForwardDiff**. The four aligned models also support **Mooncake**, **Enzyme** (forward and reverse mode, allocating and in-place), and an optional **Reactant** CPU extension. Keep grids and generators outside the differentiated function, and call `waveform_parameters` inside it: a value prepared outside is a constant.

```julia
using ForwardDiff

loss(x) = sum(abs2, hphc(f, merge(params, (; chirp_mass = x[1], mass_ratio = x[2])), generator)[:, 1])
ForwardDiff.gradient(loss, [28.0, 0.8])
```

Loading `Enzyme` activates a reverse rule for the PhenomXAS collocation solves. Loading `Reactant` activates traced broadcast replacements:

```julia
using Enzyme, Reactant
Reactant.set_default_backend("cpu")

parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], a_1 = x[3], a_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, hphc(f, parameters(x), generator))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

input = Reactant.to_rarray([28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1])
compiled = @allowscalar @compile derivative(input)
```

Compiled Reactant functions bake in the grid, generator, and untracked constants; out-of-range inputs return `NaN`/`Inf` instead of throwing, so check concrete values with `waveform_parameters` on the host before compiling and calling. GPU execution is untested.

## Scope and fidelity

- **Domain**: uniform `AbstractRange` grids (nonzero starts allowed), detector-frame masses, quasi-circular orbits. `maximum_frequency` must be positive. Hard frequency cutoffs are discontinuous; gradients reflect active support only.
- **Aligned models**: `amplitude_phase` returns nonnegative amplitude and unwrapped phase with zero outside support (TaylorF2 absorbs its sign into a π phase shift). `IMRPhenomXAS_NRTidalv3` adds NRTidalv3 phase, NRTidalv2 amplitude, and spin-tidal terms following Ripple (including its grid-dependent alignment).
- **Precessing models**: default MSA angles (version 223) and precession-averaged remnant spin. Alternative prescriptions, PN fallback on MSA failure, and multibanding are not implemented.
- **Fidelity**: `TaylorF2` and `IMRPhenomD` match LALSimulation 7.26 to ~1e-13–7e-12 peak-relative; `IMRPhenomXAS` matches to `< 8e-12` (`< 2e-13` for ordinary BBHs); `IMRPhenomXAS_NRTidalv3` matches `ripplegw` 0.5.1 to ~2e-11. Where LAL and a paper or Ripple disagree, LAL wins.

## Tests

Run from the repository root:

```sh
just test-pkg FrequencyDomainWaveforms   # default suite (no LAL required)
just test-integration-waveforms        # ForwardDiff, Mooncake, and Enzyme acceptance
just test-reference-waveforms            # live LALSimulation comparisons (needs LALWAVEFORMS_LIBDIR)
just test-reactant-waveforms             # optional isolated Reactant CPU suite
```

See [Development and tests](../../README.md#development-and-tests) for LAL fixture setup.

## License

GPL-2.0-or-later; see [LICENSE](LICENSE). The models are ports of LALSimulation.

The XP and XPHM ports are adapted from Ripple, which is GPL-2.0-or-later because it adapts LALSuite code. The MIT notice for code originating in Ripple is kept in [`src/phenomxp/LICENSE.ripple`](src/phenomxp/LICENSE.ripple), and upstream LALSuite copyright holders are listed in [`src/phenomxp/NOTICE.lalsuite`](src/phenomxp/NOTICE.lalsuite) (Geraint Pratten, Marta Colleoni, Cecilio García Quirós, and Katerina Chatziioannou / Sebastian Khan). See [Ripple's source notices](https://github.com/GW-JAX-Team/ripple/blob/3a61e76e56edaaf974eda2bb7751b898ad7cbb8b/NOTICE.md).
