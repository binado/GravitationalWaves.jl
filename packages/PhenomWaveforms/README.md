# PhenomWaveforms

Pure-Julia, differentiable phenomenological compact-binary waveforms implementing [AbstractWaveforms](../AbstractWaveforms) with [bilby](https://bilby-dev.github.io/bilby/)'s parameter names, units, and conventions. No LAL installation is required. The post-Newtonian inspirals `TaylorF2` and `TaylorT3` use the highest published orders instead of following LAL.

| Generator | Model |
|---|---|
| **Frequency domain** | |
| `TaylorF2()` | Post-Newtonian stationary-phase inspiral for black holes: phase to 4.5PN without spins ([Blanchet et al. 2023](https://arxiv.org/abs/2304.11185)) and to 4PN with aligned spins ([Cho, Porto & Yang 2022](https://arxiv.org/abs/2201.05138)), optional amplitude of the (2, ±2) modes to 4PN (3.5PN for spins) |
| `IMRPhenomD()` | Aligned-spin inspiral-merger-ringdown (Husa et al. 2016, Khan et al. 2016) |
| `IMRPhenomXAS()` | Default aligned-spin quadrupole IMR (Pratten et al. 2020) |
| `IMRPhenomXP()` | Precessing binary black hole with co-precessing (2,2) mode |
| `IMRPhenomXPHM()` | Precessing binary black hole with (2,1), (2,2), (3,2), (3,3), and (4,4) modes |
| `IMRPhenomXAS_NRTidalv3()` | PhenomXAS with NRTidalv3 tides (Abac et al. 2023); optional `lambda_1`, `lambda_2` |
| **Time domain** | |
| `IMRPhenomT()` | Aligned-spin binary black hole with (2, ±2) modes ([Estellés et al. 2020](https://arxiv.org/abs/2012.11923)) |
| `IMRPhenomTHM()` | `IMRPhenomT` with the additional (2, ±1), (3, ±3), (4, ±4), and (5, ±5) modes |

## Frequency-domain models

```julia
using PhenomWaveforms

generator = IMRPhenomD(; fref = 50.0, fmin = 20.0)
f = range(0, 1024; step = 0.25)
params = (
    chirp_mass = 28.0, mass_ratio = 0.8,   # or mass_1, mass_2 (detector-frame solar masses)
    luminosity_distance = 500.0,           # Mpc
    theta_jn = 0.4, phase = 1.3,
    a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π),
)

h = polarizations(f, params, generator)             # (frequency, polarization) matrix
polarizations!(h, f, params, generator)             # in place
components = amplitude_phase(f, params, generator)
```

All models share the same generator types as [LALWaveforms](../LALWaveforms), so callers can switch backends cleanly.

### Amplitude, phase and chirp time

`amplitude(f, params, generator)` and `phase(f, params, generator)` return the
corresponding field of `amplitude_phase`. Use the combined call when you want both.

For IMRPhenomD, `chirp_time` takes a starting frequency, or an array of them, in Hz and
returns seconds. An array prepares the binary once.

```julia
duration = chirp_time(20.0, params, generator)
times = chirp_time(20.0:300.0, params, generator)
```

Times are relative to the model's merger-ringdown amplitude peak, and zero at and above
it. `reference = :lal` instead reproduces
[LALSimulation's chirp-time routine](https://git.ligo.org/lscsoft/lalsuite/-/blob/lalsuite-v8.0.2/lalsimulation/lib/LALSimIMRPhenomD.c#L595)
from LALSuite 8.0.2, for comparisons with it. Its frequency conversion means the values
are not always physical durations: they are nonzero at the peak, can be negative, and
for total masses above about 1e5 solar masses are negative well below the peak.

### Checks

Every call checks the source, the grid and the destination, and throws before writing samples. `chirp_time` has no grid or destination; it checks the source, the starting frequency and `reference`. Keys of `params` that do not describe the source, such as sky position, are ignored.

The intrinsic cutoff of every frequency-domain model falls with the total mass (`TaylorF2` stops at the Schwarzschild ISCO by default; pass `cutoff = nothing` to disable it). Evaluation throws `ArgumentError` when the active cutoff, the end of the grid or `fmax` does not exceed the starting frequency. A valid grid that lies above the cutoff or `fmax` gives zeros.

### Precessing binaries

For `IMRPhenomXP` and `IMRPhenomXPHM`, supply spin magnitudes and angles at `fref` (`0` selects `fmin`). Only `polarizations` / `polarizations!` are defined (no single `amplitude_phase`).

```julia
precessing = merge(params, (; tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1, phi_jl = 2.5))
g = IMRPhenomXPHM(; fref = 50.0)
h = polarizations(f, precessing, g)
polarizations!(h, f, CBCParameters(precessing), g)
```

### Time-domain output

Wrap a generator in `FourierTransformed` with an FFT backend loaded:

```julia
using FFTW

t = range(-3.5; step = 1 / 2048, length = 8192)
ht = polarizations(t, params, FourierTransformed(generator))  # merger at t = 0
```

### Typed parameters

Typed `CBCParameters` (re-exported from [GWSourceParameters](../GWSourceParameters)) are also accepted. Black-hole models take `AlignedSpins` (or `PrecessingSpins` for XP/XPHM) with `NoTides` and `QuasiCircular`; `IMRPhenomXAS_NRTidalv3` also accepts `Tides`. Components a model does not use are dropped when they are exactly zero and rejected otherwise.

```julia
p = CBCParameters(params)
p = CBCParameters(p; spins = AlignedSpins(p.spins))  # checks tilts are 0 or π
h = polarizations(f, p, generator)
```

## Time-domain models

```julia
using PhenomWaveforms

g = IMRPhenomT(; fmin = 20.0, fref = 30.0)
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
    luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
t = -0.5:1/4096:0.05

h = polarizations(t, p, g)                        # (time, polarization) matrix
polarizations!(h, t, p, g)                        # overwrite h
span = polarizations(p, g; dt = 1 / 4096)         # (; t, h) over the model's native span
r = spherical_modes(t, p, g)             # complex (2,2) and (2,-2)
```

In-plane spins, nonzero tides or eccentricity, and minimum or reference frequencies above the peak frequency of the binary throw `ArgumentError`.

For irregular times, call `AbstractWaveforms.raw_polarizations([-0.1, -0.02, 0.0], p, g)`. Substitute `IMRPhenomTHM` with the same keywords to add `(2, ±1)`, `(3, ±3)`, `(4, ±4)`, and `(5, ±5)` harmonics.

Wrap the generator in `FourierTransformed` for its spectrum. The FFT length `ntimes = N` is required, and the model span must fit in `N` samples at `dt = 1 / (N * step(f))`:

```julia
using FFTW

w = FourierTransformed(g; ntimes = 8192, taper = (0.2, 0.0))
H = polarizations(20.0:0.25:1024.0, p, w)
```

Conventions and differences from LAL:

- Detector-frame masses in solar masses, distance in Mpc, angles in radians, and peak-relative times in seconds. Signed spins and bilby magnitudes with aligned tilts are accepted.
- Modes exclude viewing angles; polarizations use spin-weight −2 harmonics at `(theta_jn, π/2 - phase)` with `h = hplus - im * hcross`.
- Odd-`m` modes in `IMRPhenomTHM` are skipped when normalized mass difference and absolute spin difference are both below `1e-10` (gradients across that switch are unsupported).
- Follows the three-region reconstruction of [LALSimulation](https://git.ligo.org/lscsoft/lalsuite/-/tree/master/lalsimulation/lib) and [IMRPhenomT](https://arxiv.org/abs/2012.11923), using continuous matching times and a unified time coordinate during frequency inversion (early start times and reference phases can differ slightly from LAL while remaining continuous).
- For AD, use fixed times away from moving support boundaries. ForwardDiff and Mooncake match finite differences on `FourierTransformed` spectra.

### TaylorT3

`TaylorT3` evaluates phase and frequency directly in time, so a low band costs only its own samples. `fmax` stops the waveform at the upper band edge:

```julia
g = TaylorT3(; fmin = 4.1, fref = 20.0, fmax = 20.0)
p = (mass_1 = 2.8, mass_2 = 2.8, luminosity_distance = 2200.0, theta_jn = 0.7, phase = 1.1)
(; t, h) = polarizations(p, g; dt = 1 / 48)
```

- Times are relative to the formal coalescence, not to an amplitude peak. This origin and the phase at `fref` do not depend on the band, so waveforms of one binary in several bands line up when they share `fref`, which may lie outside them.
- As in LALSimulation, the waveform ends at the Schwarzschild ISCO frequency or where the frequency stops rising, whichever comes first. LAL tests consecutive samples and can return one more.
- At 4.5PN order the frequency stops rising at about `1700 / M` Hz for equal masses without spins and total mass `M` in solar masses, 0.40 times the ISCO frequency, and lower for unequal masses. At 3.5PN order it reaches 0.51 times. Minimum and reference frequencies above the limit throw `ArgumentError`, so the model does not suit heavy binaries.
- Spins must be aligned. Anti-aligned spins lower the limit and aligned ones raise it: for equal masses, to 0.31 and 0.62 times the ISCO frequency at spins of -0.5 and 0.5.
- The amplitude of the (2, ±2) modes has the terms without spins to 4PN order ([Blanchet et al. 2023](https://arxiv.org/abs/2304.11185)) and those with spins to 3.5PN order ([Henry, Marsat & Khalil 2022](https://arxiv.org/abs/2209.00374)). `pn_amplitude_order` selects a lower order, and `0` the leading one. There are no other modes.
- Without spins, `pn_phase_order = 7` and `pn_amplitude_order = 0` give LALSimulation's 3.5PN model with its default amplitude. LAL has no higher orders of the phase, and no spins in `TaylorT3`.
- Tides and eccentricity must be zero.

## Automatic differentiation

All models support **ForwardDiff**. `IMRPhenomT`, `IMRPhenomTHM` and `TaylorT3` also support **Mooncake**. The four aligned frequency-domain models also support **Mooncake**, **Enzyme** (forward and reverse mode, allocating and in-place), and an optional **Reactant** CPU extension. Keep grids and generators outside the differentiated function.

```julia
using ForwardDiff

loss(x) = sum(abs2, polarizations(f, merge(params, (; chirp_mass = x[1], mass_ratio = x[2])), generator)[:, 1])
ForwardDiff.gradient(loss, [28.0, 0.8])
```

Loading `Enzyme` activates a reverse rule for the PhenomXAS collocation solves. Loading `Reactant` activates traced broadcast replacements:

```julia
using Enzyme, Reactant
Reactant.set_default_backend("cpu")

parameters(x) = (; chirp_mass = x[1], mass_ratio = x[2], a_1 = x[3], a_2 = x[4],
    luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
loss(x) = 1.0e44 * sum(abs2, polarizations(f, parameters(x), generator))
derivative(x) = Enzyme.gradient(Enzyme.Reverse, loss, x)[1]

input = Reactant.to_rarray([28.0, 0.8, 0.3, 0.2, 450.0, 0.7, 1.1])
compiled = @allowscalar @compile derivative(input)
```

Compiled Reactant functions bake in the grid, generator, and untracked constants; out-of-range inputs return `NaN`/`Inf` instead of throwing, so check concrete values with an ordinary `polarizations` call on the host before compiling and calling. GPU execution is untested.

## Scope and fidelity of the frequency-domain models

- **Domain**: uniform `AbstractRange` grids (nonzero starts allowed), detector-frame masses, quasi-circular orbits. `fmax` must be positive. Hard frequency cutoffs are discontinuous; gradients reflect active support only.
- **Aligned models**: `amplitude_phase` returns nonnegative amplitude and unwrapped phase with zero outside support (TaylorF2 absorbs its sign into a π phase shift). `IMRPhenomXAS_NRTidalv3` adds NRTidalv3 phase, NRTidalv2 amplitude, and spin-tidal terms following Ripple (including its grid-dependent alignment).
- **Precessing models**: default MSA angles (version 223) and precession-averaged remnant spin. Alternative prescriptions, PN fallback on MSA failure, and multibanding are not implemented.
- **Post-Newtonian phase**: `TaylorF2` and `TaylorT3` share one energy and flux. Without spins they are complete to 4.5PN order. For aligned spins they have all terms to 4PN order, including those cubic and quartic in the spins, for black holes. The energy absorbed by the black holes is not included, and the spin terms at 4.5PN are not known.
- **Difference from LAL**: LAL's `TaylorF2` stops at 3.5PN and lacks the quadratic and cubic spin terms of that order. `TaylorF2(; pn_phase_order = 7, pn_spin_order = 6)` selects terms that both have. `IMRPhenomD` and NRTidalv3 keep LAL's phasing, which they were calibrated with.
- **Post-Newtonian amplitude**: `TaylorF2(; pn_amplitude_order = -1)` uses the stationary-phase amplitude `x |H₂₂| / sqrt(dx/dt)` of the (2, ±2) modes, expanded to 4PN order, and 3.5PN for spins. The default `0` is the leading order, because the expansion loses accuracy towards the ISCO frequency, most of all for unequal masses with anti-aligned spins, and breaks down above it: keep `cutoff = :isco` with higher orders. LAL's option of the same name corrects only `dx/dt`, without spins, and lowers the start frequency.
- **Fidelity**: `TaylorF2` at the orders above and `IMRPhenomD` match LALSimulation 7.26 to ~1e-13–7e-12 peak-relative; `IMRPhenomXAS` matches to `< 8e-12` (`< 2e-13` for ordinary BBHs); `IMRPhenomXAS_NRTidalv3` matches `ripplegw` 0.5.1 to ~2e-11. Where LAL and a paper or Ripple disagree, LAL wins.

## Generated coefficients

The phase coefficients of `TaylorF2` and `TaylorT3`, and the amplitude of `TaylorF2`, are derived from the post-Newtonian energy, flux and (2,2) mode by [`gen/generate.jl`](gen/generate.jl). It uses Symbolics in its own environment, checks the result exactly against published series and the flux from a particle around a Kerr black hole, and writes `src/pn_coefficients.jl`. From this directory:

```sh
just generate-pn         # rewrite the file
just generate-pn-check   # check that it is up to date (CI runs this)
```

## Tests

Run from the repository root:

```sh
just test-pkg PhenomWaveforms            # default suite (LAL comparisons are skipped without LAL)
just test-integration-phenom-waveforms   # ForwardDiff, Mooncake, and Enzyme acceptance
just test-reference-phenom-waveforms     # live LALSimulation comparisons (needs LALWAVEFORMS_LIBDIR)
just test-reactant-phenom-waveforms      # optional isolated Reactant CPU suite
```

One reference test also compares both domains with a surrogate. It downloads the surrogate data (17 MB) on first use, unless `GWSURROGATES_DATA_DIR` points to a copy.

LAL's reference orbital phase for `IMRPhenomT` and `IMRPhenomTHM` can be off by about 3e-3 rad, because its solver for the reference time sometimes stops early. The comparison fits and bounds that phase before checking the waveforms.

See [Tests](../../README.md#tests) for LAL fixture setup.

## License

GPL-2.0-or-later; see [LICENSE](LICENSE). The models are ports of LALSimulation, except for the phases and amplitudes of `TaylorF2` and `TaylorT3`, which follow the published expressions.

The XP and XPHM ports are adapted from Ripple, which is GPL-2.0-or-later because it adapts LALSuite code. The MIT notice for code originating in Ripple is kept in [`src/phenomxp/LICENSE.ripple`](src/phenomxp/LICENSE.ripple), and upstream LALSuite copyright holders are listed in [`src/phenomxp/NOTICE.lalsuite`](src/phenomxp/NOTICE.lalsuite) (Geraint Pratten, Marta Colleoni, Cecilio García Quirós, and Katerina Chatziioannou / Sebastian Khan). See [Ripple's source notices](https://github.com/GW-JAX-Team/ripple/blob/3a61e76e56edaaf974eda2bb7751b898ad7cbb8b/NOTICE.md).
