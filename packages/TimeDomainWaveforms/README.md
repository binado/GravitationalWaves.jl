# TimeDomainWaveforms

Native Julia implementations of IMRPhenomT and IMRPhenomTHM for quasi-circular binary black holes
with aligned or anti-aligned spins. It implements the time-domain methods of
[AbstractWaveforms](../AbstractWaveforms) and uses [GWSeries](../GWSeries).

```julia
using TimeDomainWaveforms

g = IMRPhenomT(minimum_frequency = 20.0, reference_frequency = 30.0)
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
     luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
t = -0.5:1/4096:0.05
validate_parameters(t, p, g)
h = g(t, p)                             # real plus and cross columns
series = hphc_td(g, p; dt = 1/4096)     # model duration, TimeSeries
r = waveform_modes_td(g, p; times = t)  # complex (2,2) and (2,-2)
```

Substitute `IMRPhenomTHM` with the same keywords to include the (2, ±1),
(3, ±3), (4, ±4) and (5, ±5) harmonics. Read the column labels from
`r.mode_indices`. The frequency settings and time origin still refer to (2,2).
For identical black holes the odd-m modes vanish by symmetry. As in LAL,
the model skips them when the normalized mass difference and absolute spin
difference are both below 1e-10. Gradients across that branch are unsupported.

Use ordered detector-frame masses in solar masses, distance in Mpc and angles in
radians. Signed spins or bilby magnitudes and aligned tilts are accepted, as are
aligned, non-tidal, quasi-circular `CBCParameters`. Frequency arguments are in Hz.
By default the orbital phase is specified at the minimum frequency (20 Hz).
The reference frequency must be between the minimum and the (2,2) peak frequency.

Time is in seconds relative to the (2,2) amplitude peak. Samples before the
starting frequency or after 500 total masses are zero. The modes exclude the
viewing angles. Polarizations use spin-weight −2 harmonics at
`(theta_jn, π/2 - phase)` with `h = hplus - im*hcross`.

For ForwardDiff use fixed times away from moving support boundaries. Automatic
duration involves rounding the sample count. The model uses the default
three-region reconstruction from [LALSimulation](https://git.ligo.org/lscsoft/lalsuite/-/tree/master/lalsimulation/lib)
and the [IMRPhenomT family](https://arxiv.org/abs/2012.11923).
It uses continuous matching times and a refined frequency inversion. LAL's
grid-dependent switch, finite-difference slopes and root tolerance can give
slightly different phases and first samples.
Before the first inspiral collocation point, LAL also shifts the time origin
during frequency inversion. Here inversion uses the same time coordinate as
the waveform throughout, so early start times and reference phases can differ
from LAL while remaining continuous across that point.

Run `just test-pkg TimeDomainWaveforms` for the shared mode contract and
`just test-integration-td-waveforms` for ForwardDiff comparisons with finite
differences and live LAL comparisons using the repository's uv environment.
The latter use AbstractWaveformsTests cases, direct strain residuals, and
spectral mismatch on the same time coordinates. The higher-mode suite also
compares every positive-m mode with LAL and checks negative-m symmetry.
