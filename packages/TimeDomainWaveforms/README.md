# TimeDomainWaveforms

Native Julia implementations of `IMRPhenomT` and `IMRPhenomTHM` for quasi-circular binary black holes with aligned or anti-aligned spins, implementing [AbstractWaveforms](../AbstractWaveforms) with [GWSeries](../GWSeries).

## Usage

```julia
using TimeDomainWaveforms, GWSeries

g = IMRPhenomT(; minimum_frequency = 20.0, reference_frequency = 30.0)
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
    luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
t = -0.5:1/4096:0.05

h = hphc(t, p, g)                        # TimeSeries (:plus, :cross)
hphc!(h, p, g)                           # overwrite buffer in place
span = hphc(p, g; dt = 1 / 4096)         # model's native duration
r = spherical_modes(t, p, g)             # complex (2,2) and (2,-2)

prepared = waveform_parameters(g, p)     # check the source and compute the model once
hphc(t, prepared, g)                     # same waveform on any valid grid
```

Every call accepts a `NamedTuple` with bilby's names (keys that do not describe the source, such as sky position, are ignored), a `CBCParameters`, or the result of `waveform_parameters` for the same generator. In-plane spins, nonzero tides or eccentricity, and minimum or reference frequencies above the binary's peak frequency throw `ArgumentError` during preparation. Time grids and `dt` are checked on every evaluation.

For irregular times, call `AbstractWaveforms.polarizations([-0.1, -0.02, 0.0], p, g)`. Substitute `IMRPhenomTHM` with the same keywords to add `(2, ±1)`, `(3, ±3)`, `(4, ±4)`, and `(5, ±5)` harmonics.

## Frequency-domain output

Wrap the generator in `FourierTransformed` with an FFT backend such as `FFTW`. The FFT length `time_samples = N` is required (as a keyword or recorded in a `SpectralGrid`) and the model span must fit in `N` samples at `dt = 1 / (N * step(f))`:

```julia
using FFTW

w = FourierTransformed(g; taper = (0.2, 0.0))
H = hphc(20.0:0.25:1024.0, p, w; time_samples = 8192)
```

## Conventions and differences from LAL

- Detector-frame masses in solar masses, distance in Mpc, angles in radians, and peak-relative times in seconds. Signed spins and bilby magnitudes with aligned tilts are accepted.
- Modes exclude viewing angles; polarizations use spin-weight −2 harmonics at `(theta_jn, π/2 - phase)` with `h = hplus - im * hcross`.
- Odd-`m` modes in `IMRPhenomTHM` are skipped when normalized mass difference and absolute spin difference are both below `1e-10` (gradients across that switch are unsupported).
- Follows the three-region reconstruction of [LALSimulation](https://git.ligo.org/lscsoft/lalsuite/-/tree/master/lalsimulation/lib) and [IMRPhenomT](https://arxiv.org/abs/2012.11923), using continuous matching times and a unified time coordinate during frequency inversion (early start times and reference phases can differ slightly from LAL while remaining continuous).
- For AD, use fixed times away from moving support boundaries. ForwardDiff and Mooncake match finite differences on `FourierTransformed` spectra.

## Tests

From the repository root:

```sh
just test-pkg TimeDomainWaveforms
just test-integration-td-waveforms
just test-reference-td-waveforms
```

The reference suite also evaluates one joint bilby sample with a native frequency-domain model, `IMRPhenomT`, LAL and a surrogate. It downloads the surrogate data (17 MB) on first use, unless `GWSURROGATES_DATA_DIR` points to a copy.

On Linux, prefix LAL reference commands with `LD_PRELOAD=/lib/x86_64-linux-gnu/libm.so.6` so in-process LAL uses glibc's `libm` instead of Julia's globally loaded `libopenlibm`.

## License

GPL-2.0-or-later; see [LICENSE](LICENSE).
