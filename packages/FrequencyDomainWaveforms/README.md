# FrequencyDomainWaveforms

Pure-Julia frequency-domain compact-binary waveforms with the interface of
[`LALWaveforms`](../LALWaveforms): the generic `hphc(grid, params, generator)` of [`AbstractWaveforms`](../AbstractWaveforms), and [bilby](https://bilby-dev.github.io/bilby/)'s
parameter names, units and mass conversions. All models support
[ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl). The aligned generators also support
[Mooncake](https://github.com/chalk-lab/Mooncake.jl) and
[Enzyme](https://github.com/EnzymeAD/Enzyme.jl). No LAL installation is required.

| generator    | model |
|--------------|-------|
| `TaylorF2()` | post-Newtonian stationary-phase inspiral, aligned spins, optional SPA amplitude corrections |
| `IMRPhenomD()` | aligned-spin inspiral-merger-ringdown (Husa et al. 2016, Khan et al. 2016) |
| `IMRPhenomXAS()` | default aligned-spin quadrupole inspiral-merger-ringdown (Pratten et al. 2020) |
| `IMRPhenomXP()` | precessing black-hole binary with the co-precessing (2,2) mode |
| `IMRPhenomXPHM()` | precession with (2,1), (2,2), (3,2), (3,3) and (4,4) modes |
| `IMRPhenomXAS_NRTidalv3()` | PhenomXAS plus NRTidalv3 tides (Abac et al. 2023); optional `lambda_1`, `lambda_2` |

```julia
using FrequencyDomainWaveforms
using GWSeries: SpectralGrid

generator = IMRPhenomD(; reference_frequency = 50.0, minimum_frequency = 20.0)
f = range(0, 1024; step = 0.25)
grid = SpectralGrid(f)
params = (
    chirp_mass = 28.0, mass_ratio = 0.8,   # or mass_1 and mass_2, detector-frame solar masses
    luminosity_distance = 500.0,           # Mpc
    theta_jn = 0.4, phase = 1.3,
    a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π),   # (anti-)aligned spins only
)
h = hphc(grid, params, generator)  # (length(f), 2) matrix of plus and cross
hphc!(h, grid, params, generator)  # in place
(; amplitude, phase) = amplitude_phase_fd(f, params, generator)
```

The grid type names the domain: `hphc` on a `SpectralGrid` evaluates the model, and on a
`FrequencySeries` it returns a `FrequencySeries` with channels `(:plus, :cross)`. The models are
frequency-domain only, so a `TimeGrid` throws `ArgumentError` unless the generator is wrapped in
`FourierTransformed` (see [below](#time-domain-output)).
Each model is its own generator type with only the options it uses; the generators, `hphc` and
`hphc!` are the ones `LALWaveforms` shares, so code can switch between the native and the
LAL-backed implementation. The models implement the backend hooks `hphc_fd` and `hphc_fd!`
(public in `AbstractWaveforms`, not exported) natively, so `hphc!` writes into the destination
without allocating a copy.

### Time-domain output

`FourierTransformed(generator)` evaluates the spectrum on the grid dual to a `TimeGrid` of
peak-relative times and inverse-transforms it through GWSeries, so the result is sampled exactly
on those times with the merger at `t = 0`. Content longer than the grid wraps around. Load an
FFT backend such as FFTW:

```julia
using FFTW
using GWSeries: TimeGrid

w = FourierTransformed(generator)
ht = hphc(TimeGrid(-3.5, 1 / 2048, 8192), params, w)  # (8192, 2) real matrix
hphc(grid, params, w) == hphc(grid, params, generator)  # native on a SpectralGrid
```

The integration tests check ForwardDiff and Mooncake Jacobians through the wrapper
against finite differences for `IMRPhenomD`.

### Precessing binaries

For XP and XPHM, specify the spin magnitudes and angles at `reference_frequency`
(`reference_frequency = 0` selects `minimum_frequency`). Masses must satisfy `mass_1 ≥ mass_2`
with a mass ratio of at most 1000, and spin magnitudes are at most 1. The angles are in radians
and default to zero except for the required `theta_jn` and `phase`. As for the aligned
generators, `hphc` does not validate its input: call `validate_parameters` first.

```julia
precessing = merge(params, (; tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1, phi_jl = 2.5))
g = IMRPhenomXPHM(; reference_frequency = 50.0)
validate_parameters(f, precessing, g)
h = hphc(grid, precessing, g)
hphc!(h, grid, CBCParameters(precessing), g)  # in place, from typed parameters
```

Both accept `PrecessingSpins` and `AlignedSpins` with `NoTides` and `QuasiCircular`.
The rotation depends on frequency, so use `hphc` or `hphc!` for the two polarizations.
There is no single inclination-independent amplitude and phase or configurable mode list.
The ForwardDiff tests compare gradients with finite differences for a generic precessing
configuration and check that gradients stay finite for aligned, anti-aligned and zero spins and
for equal masses. At those points the derivative is taken on one side of a nonsmooth switch (for
example the odd-`m` modes of XPHM switch off at equal mass and spin). Mooncake, Enzyme and
Reactant have not been verified for XP or XPHM.

### Aligned binaries

The four aligned generators subtype `AlignedSpinQuadrupolarWaveformGenerator`. Their
`amplitude_phase_fd` methods return nonnegative amplitude (including distance normalization)
and analytic, unwrapped phase in radians. The inclination-independent strain is
`amplitude .* exp.(im .* phase)`; `hphc` applies the shared inclination factors.
Both vectors are zero at DC and outside waveform support, with phase set to zero wherever
amplitude vanishes. TaylorF2's signed LAL amplitude is absorbed into the phase by a π shift.
Changing the inclination does not change amplitude or phase.

Each model implements `build_kernel` once per call and shares a fused frequency-loop driver for
`amplitude_phase_fd` and `hphc_fd`: coefficients are prepared once, then a plain loop evaluates one
scalar kernel per active frequency bin and writes directly to the output arrays. The methods trust
their inputs; run
`validate_parameters` on the host first.

Reuse output buffers across draws with `hphc!(h, grid, params, generator)` and
`amplitude_phase_fd!(amplitude, phase, f, params, generator)`. The output arrays have the
same shapes as their allocating counterparts. Each call sets inactive bins to zero.

The element type of the output follows the parameters, so dual numbers pass through:

```julia
using ForwardDiff

loss(x) = sum(abs2, hphc(grid, merge(params, (; chirp_mass = x[1], mass_ratio = x[2])), generator)[:, 1])
ForwardDiff.gradient(loss, [28.0, 0.8])
```

Parameter values are not checked by `hphc` or `amplitude_phase_fd`. Call
`validate_parameters(f, params, generator)` once on the host: it throws `ArgumentError` for unknown
keys, spins that are not (anti-)aligned, a nonzero `eccentricity`, non-positive masses or distance,
and frequency ranges the model cannot produce, and returns `nothing` otherwise.

Typed `CBCParameters` (re-exported from [`GWParameterConversion`](../GWParameterConversion)) are
accepted as well and give the same output. The black-hole models take
`CBCParameters{<:Number, <:AlignedSpins, NoTides, QuasiCircular}` and `IMRPhenomXAS_NRTidalv3`
also takes `Tides`; other combinations are a `MethodError` in `hphc`, and `validate_parameters`
names the narrowing conversion to apply:

```julia
p = CBCParameters(params)  # a_i and tilt_i give PrecessingSpins
p = CBCParameters(p; spins = AlignedSpins(p.spins))  # checks the tilts are 0 or π
validate_parameters(f, p, generator)
h = hphc(grid, p, generator)
```

## Automatic differentiation

The frequency grid and generator
are fixed configuration. Parameters including masses, spins, distance, inclination and phase
may be differentiated.
Kernels use ordinary Julia loops, branches and small matrix solves.
IMRPhenomD uses component masses directly for mass differences and remnant fits,
keeping component-mass derivatives finite at exact equal masses.
`maximum_frequency` must be positive; intrinsic mass-dependent cutoffs are applied within
the configured frequency interval.

### Enzyme and Reactant

All four aligned generators support native Enzyme forward and reverse mode with the allocating
and in-place methods. Differentiate a real scalar objective with respect to the source
parameters. Keep validation outside the differentiated function. Loading Enzyme activates
a reverse rule for the PhenomXAS collocation solves. It differentiates both the matrix
and the right-hand side while retaining the native pivoted StaticArrays solve. The rule
covers reverse mode at batch width 1; forward mode and wider batches differentiate the
StaticArrays LU directly. Under Reactant the traced elimination replaces the rule.

| Backend | Allocating (`hphc`, `amplitude_phase_fd`) | In place (`hphc!`, `amplitude_phase_fd!`) |
|---|---|---|
| ForwardDiff, Mooncake | yes | not covered by the AD tests |
| Enzyme (native, forward and reverse) | yes | yes |
| Enzyme with Reactant (compiled, CPU) | yes | yes |

```julia
using FrequencyDomainWaveforms, Enzyme
using GWSeries: SpectralGrid

const grid = SpectralGrid(17.5:1.0:1024.5)
const enzyme_generator = IMRPhenomD(; minimum_frequency = 25.0, maximum_frequency = 500.0)
parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], a_1 = x[3], a_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, hphc(grid, parameters(x), enzyme_generator))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

x = [28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1]
validate_parameters(parent(grid), parameters(x), enzyme_generator)
native = derivative(x)
```

Loading [Reactant](https://github.com/EnzymeAD/Reactant.jl) activates the extension.
Traced arrays select the broadcast implementation automatically. Ordinary Julia calls
keep the fused loops and StaticArrays solves. The compiled paths are `hphc`, `hphc!`,
`amplitude_phase_fd` and `amplitude_phase_fd!`; `TaylorF2` has no Reactant-specific methods
and compiles through the generic kernel call. To compile the example above on CPU:

```julia
using Reactant
Reactant.set_default_backend("cpu")
input = Reactant.to_rarray(x)
compiled = @allowscalar @compile derivative(input)
Array(compiled(input)) ≈ native
```

Here `@allowscalar` permits indexing the short parameter vector during tracing; wrap
`@compile` in it, not the differentiated function. For a named tuple, use
`Reactant.to_rarray(parameters(x); track_numbers = true)` to make its numbers dynamic.
Reuse the compiled function with new inputs of the same type and shape.

Compiled functions bake in everything that is not a traced input. The frequency grid, the
generator (including `minimum_frequency` and `maximum_frequency`) and any untracked
`Float64` field are fixed at `@compile` time, and the bins that are evaluated are chosen from
that grid. Recompile when any of them changes; passing a different grid or generator to
a compiled function does not update them.

Compiled code cannot run `validate_parameters` or throw `DomainError` or `SingularException`.
Out-of-range parameters (for example `|a| = 1`, a negative tidal deformability or a degenerate
collocation system) return `NaN` or `Inf` instead of an error. Call `validate_parameters`
on the host inputs before compiling and before each call.

The compiled tests cover Float64 on CPU with default compiler optimizations.
GPU execution has not been verified.

## Scope

- Frequency domain, uniform `AbstractRange` grids, detector-frame masses.
  `TaylorF2`, `IMRPhenomD` and `IMRPhenomXAS` reject `lambda_1` and `lambda_2`.
  `IMRPhenomXAS_NRTidalv3` accepts those dimensionless deformabilities (default 0) and adds
  the NRTidalv3 phase, the NRTidalv2 amplitude correction, and the quadrupole/octupole
  spin-tidal terms. Its Planck taper is 1–1.2 merger frequencies in amplitude and
  1.15–1.35 in phase. The coalescence-time condition is imposed at
  `min(f_merger, last(f) + Δf)`, and a post-merger floor is applied on the supplied
  frequency array, so the same physical frequency can differ between two grids.
  Generate on one uniform grid and interpolate elsewhere.
  All models evaluate the supplied frequencies directly and accept grids starting above zero,
  without a DC bin.
  Grid validation runs in `validate_parameters`, outside waveform evaluation.
- All models require quasi-circular orbits. Only XP and XPHM support tilted spins.
  They use the default multiple-scale precession angles (version 223), the precession-averaged
  remnant spin and a cutoff of `0.3 / M_sec` (`0.33 / M_sec` when the mass-weighted aligned spin
  component `(mass_1 s1z + mass_2 s2z) / M` exceeds 0.99). The strain is zero above the cutoff.
  They evaluate every frequency directly. LAL's optional alternative precession prescriptions,
  fallback to post-Newtonian angles on MSA failure and multiband interpolation are not implemented.
  Where the multiple-scale solution returns NaN, the angle correction is set to zero instead,
  which also removes its derivative.
- `TaylorF2` takes `pn_spin_order`, `pn_phase_order` and `pn_amplitude_order` as in LAL (`-1` selects the highest
  order); `IMRPhenomD` and `IMRPhenomXAS` only take `pn_amplitude_order`, which shifts the start frequency.
- `IMRPhenomXAS` implements LAL's default calibration versions. Its intrinsic cutoff is
  `0.3 / M_sec`, inclusive. Alternative calibration flags are not exposed.

### IMRPhenomXAS differentiation

The collocation systems use StaticArrays matrices and pivoted solves, differentiating both
the matrix and the right-hand side. The intermediate amplitude uses
a normalized polynomial coordinate to avoid large powers of nearby frequency nodes.

Mass differences are calculated directly from component masses, avoiding the singular derivative
of `sqrt(1 - 4eta)` at equal mass. The ISCO expression has a regular evaluation near zero final
spin. These choices do not remove coordinate singularities in conversions from other mass
parameters. Hard frequency cutoffs remain discontinuous: gradients describe the currently
selected support and do not differentiate a bin entering or leaving it.

## Fidelity

The TaylorF2 and IMRPhenomD ports follow LALSimulation (lalsuite 7.26) line by line, retaining the numerical kernels, LAL's `UsefulPowers`
and the natural cubic spline that GSL builds over the QNM tables. The public amplitude/phase
convention absorbs signed prefactors into phase; reconstruction can differ from LAL by
phase-rounding errors. Against `LALWaveforms` the largest deviation
relative to the largest sample is about 1e-14 to 4e-13 for IMRPhenomD and 1e-13 to 7e-12 for TaylorF2 (limited by
`cbrt`/`log`/`sin` ulp differences on phases of order 1e5 rad). Where LAL and a paper or ripple disagree, LAL wins.

IMRPhenomXAS fit tables and arithmetic were transcribed from
[Ripple revision 58c5302](https://github.com/tedwards2412/ripple/tree/58c53024718697e0430b666ef5dd40ff3c2e029d/src/ripplegw/waveforms),
with full complex polarizations and exact support compared against LALSimulation 7.26.
The comparison covers equal and unequal masses, ordered component labels, high spins,
high mass ratio, moving cutoffs and alternative frequency settings. LAL is the value oracle.
Across these cases, the largest complex-polarization error relative to the largest sample
is below `8e-12` (below `2e-13` for the tested ordinary stellar-mass binaries).

`IMRPhenomXAS_NRTidalv3` keeps that PhenomXAS baseline and adds the NRTidalv3 layer from
[Ripple revision 3a61e76](https://github.com/GW-JAX-Team/ripple/tree/3a61e76e56edaaf974eda2bb7751b898ad7cbb8b)
(`IMRPhenomXAS_NRTidalv3`, not an `IMRPhenomD_NRTidalv3` model). The tidal phase, the reused
NRTidalv2 amplitude, the quadrupole/octupole spin-tidal terms, and the merger taper follow
that implementation, including its grid-dependent alignment. Against ripplegw 0.5.1 at
equal-mass, unequal-spin, high-tide and low-deformability points, the largest
complex-polarization error relative to the largest sample is about `2e-11`.

The precession and higher-mode fits follow
[Ripple 0.5.1](https://github.com/GW-JAX-Team/ripple/tree/3a61e76e56edaaf974eda2bb7751b898ad7cbb8b/src/ripplegw/waveforms/cbc/IMRPhenomX)
and [LALSimulation](https://git.ligo.org/lscsoft/lalsuite/-/tree/27e46916dca4d7b019c171e90b6ef02fb45d9432/lalsimulation/lib).
The Julia implementation reuses the XAS quadrupole, evaluates the Jacobi amplitude by
descending Landen transformations and includes spherical–spheroidal mixing for (3,2).
A five-point stencil estimates the mixed phase derivatives at the ringdown boundary.

## Tests

Run these from the repository root. The default suite needs no LAL libraries.
The integration suite compares native Enzyme gradients and directional derivatives
with ForwardDiff and checks Mooncake, finite differences, SNR and Jacobians, including
ForwardDiff and Mooncake Jacobians of `FourierTransformed(IMRPhenomD())` on a time grid.
The optional Reactant suite uses its own environment under `test/reactant`.

```sh
just test-pkg FrequencyDomainWaveforms
just test-integration-waveforms
just test-reactant-waveforms
```

For live comparisons against LALSimulation, follow the
[reference setup](../../README.md#development-and-tests) and run
`just test-reference-waveforms`. The aligned BBH checks require identical zero support,
mismatch below 1e-14 and peak-relative pointwise tolerance 1e-10. For the precession
cases the relative norm tolerances across both complex polarizations are 1e-7 for XP and
2e-3 for XPHM with LAL's default multibanding. The ordinary tests also check samples
generated with LALSuite 8.0.2 with multibanding disabled.

## License

GPL-2.0-or-later: the models are ports of LALSimulation.

The XP and XPHM ports are adapted from Ripple, which is GPL-2.0-or-later because it adapts
LALSuite code. The MIT notice for the code that originated in Ripple is kept in
[`src/phenomxp/LICENSE.ripple`](src/phenomxp/LICENSE.ripple), and the upstream LALSuite
copyright holders are listed in [`src/phenomxp/NOTICE.lalsuite`](src/phenomxp/NOTICE.lalsuite).
They include
Geraint Pratten (2018–2019, PhenomX and precession), Marta Colleoni and Cecilio García
Quirós (2019, XHM), Cecilio García Quirós and Geraint Pratten (2019, XPHM), and
Katerina Chatziioannou and Sebastian Khan (2017, FD precession angles).
See [Ripple's source notices](https://github.com/GW-JAX-Team/ripple/blob/3a61e76e56edaaf974eda2bb7751b898ad7cbb8b/NOTICE.md).
