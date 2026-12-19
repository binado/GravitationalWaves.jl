# TimeDomainWaveforms

Native Julia implementations of IMRPhenomT and IMRPhenomTHM for quasi-circular binary black holes
with aligned or anti-aligned spins. It implements the time-domain methods of
[AbstractWaveforms](../AbstractWaveforms) and uses [GWSeries](../GWSeries).

```julia
using TimeDomainWaveforms, GWSeries

g = IMRPhenomT(minimum_frequency = 20.0, reference_frequency = 30.0)
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
     luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
t = -0.5:1/4096:0.05
validate_parameters(t, p, g)
h = hphc(t, p, g)             # real plus and cross columns
hphc!(h, p, g)             # overwrite a reused buffer
series = hphc(p, g; dt = 1/4096)        # model duration, TimeSeries
r = spherical_modes(t, p, g)  # complex (2,2) and (2,-2)
```

For irregular times use the matrix form,
`AbstractWaveforms.polarizations([-0.1, -0.02, 0.0], p, g)` with [AbstractWaveforms](../AbstractWaveforms) loaded.

Frequency-domain consumers wrap the model in `FourierTransformed`. It evaluates the
model's own duration at `dt = 1/(N df)`, optionally applies a Planck taper
`(start_width, end_width)` in seconds, zero-pads to `N` time samples and takes
the physical FFT through GWSeries. Phases refer to the peak at `t = 0`. Load an FFT
backend such as FFTW:

```julia
using FFTW
w = FourierTransformed(g; taper = (0.2, 0.0))
f = 20.0:0.25:1024.0  # band of a 2048 Hz, 4 s segment
H = hphc(f, p, w; time_samples = 8192)                    # FrequencySeries of plus and cross
```

The model span must fit in the `N` samples. `time_samples = N` is required, as a keyword
or recorded in a `SpectralGrid`.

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
duration involves rounding the sample count. ForwardDiff and Mooncake Jacobians of
`FourierTransformed` spectra match finite differences. The model uses the default
three-region reconstruction from [LALSimulation](https://git.ligo.org/lscsoft/lalsuite/-/tree/master/lalsimulation/lib)
and the [IMRPhenomT family](https://arxiv.org/abs/2012.11923).
It uses continuous matching times and a refined frequency inversion. LAL's
grid-dependent switch, finite-difference slopes and root tolerance can give
slightly different phases and first samples.
Before the first inspiral collocation point, LAL also shifts the time origin
during frequency inversion. Here inversion uses the same time coordinate as
the waveform throughout, so early start times and reference phases can differ
from LAL while remaining continuous across that point.

Run `just test-pkg TimeDomainWaveforms` for the default contract, mode-symmetry,
Fourier and ForwardDiff checks plus LAL references when libraries are available;
`just test-reference-td-waveforms` for explicit LAL comparisons; and
`just test-integration-td-waveforms` for ForwardDiff and Mooncake comparisons with
finite differences and transformed Jacobians. LAL comparisons use
`AbstractWaveformsTests.test_td_reference` over the model spans with shared-peak
pointwise and spectral mismatch checks. On Linux, prefix the LAL test commands with
`LD_PRELOAD=/lib/x86_64-linux-gnu/libm.so.6` so in-process LAL resolves math
functions through glibc instead of Julia's globally loaded libopenlibm, as the
TimeDomainWaveforms CI job does.
