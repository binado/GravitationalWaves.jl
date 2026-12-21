# GWDetectors

Native Julia geometry, antenna factors, arrival delays, and frequency-domain projection
for ground-based interferometers. Requires Julia 1.12, StaticArrays.jl, and GWSeries.
The response uses the long-wavelength approximation at one reference time.

```julia
using GWDetectors

detector = detectors.H1                   # also detectors.L1, detectors.V1, detectors.K1
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
factors = antenna_pattern(sky, detector)    # (; plus, cross)
delay = time_delay_from_geocenter(sky, detector)  # detector minus geocenter, seconds
baseline_delay = time_delay(sky, detector, detectors.L1) # H1 minus L1
maximum_delay = light_travel_time(detector, detectors.L1) # seconds
```

`detectors` is an immutable named tuple of predefined `Detector` instances;
use `detectors.H1` or `detectors[:H1]`. Construct custom geometry with `Detector`
as shown below.

Angles are radians, distances metres, times GPS seconds. Right ascension and
polarization angles are periodic; declination and latitude lie in `[-π/2, π/2]`.
Geocentric delay is `-dot(vertex, direction_to_source)/c`. GMST is unwrapped and
relative to J2000, following the published IAU 1982 mean sidereal time expression
with UT1−UTC fixed to zero and no equation of equinoxes. Inputs in `[0, 2147483647]`
are supported; GPS−UTC follows the IERS Bulletin C leap-second history through
2017-01-01 and is assumed to remain 18 seconds thereafter. Effective GPS epochs
are derived from the dated IERS Bulletin C transition table: each inserted
23:59:60 second is the nominal UTC second count since the GPS epoch plus the
prior cumulative offset. At a positive leap second, 23:59:60 and the following
00:00:00 map to the same Julian day (a duplicated civil second). See
[Provenance and conventions](#provenance-and-conventions) for the expression,
primary-site sources and fixture tolerance status.

## Sensitivities and detector designs

`detectors` also includes triangular ET sites `E1`–`E3`, ET L sites
`S1`, `S2`, `R1`, `R2`, and CE sites `C1`, `C2`. Their inline definitions are transcribed from the supplied
[geometry catalog](data/geometry.toml), with nominal full arm
lengths of 10 km, 15 km, and 40 km respectively. `S1` and `S2` currently share
one geometry; `R2` differs from `R1` in orientation and elevation.
`C1`/`C2` use the Hanford/Livingston sites.
H1/L1/V1/K1 are constructed from the WGS-84 geodetic site parameters below,
using nominal design arm lengths (4000 m for H1/L1 and 3000 m for V1/K1). This
visibly switches the arm-length metadata from the earlier surveyed/LAL midpoint
values (H1 3995.084/3995.044 m, L1 3995.15 m, K1 3026.507/3023.222 m; V1 was
already 3000 m). Arm lengths are response metadata and do not enter the
long-wavelength tensor. K1 uses the documented secondary compilation noted
below because its primary source remains unconfirmed. C1/C2 reuse the
Hanford/Livingston site geometry, including their published arm altitudes from
LIGO-T980044-10, with 40 km nominal arms.

GWNoise bundles twelve text tables of one-sided PSDs
in strain²/Hz, with frequency in Hz. Load them explicitly with GWNoise:

```julia
using GWDetectors, GWNoise

curve = TabulatedPSD(psd_path(sensitivities.H1), ' ')
value = psd(100.0, curve)
curve_names = available_psds()  # all designs, including alternatives
alternative = TabulatedPSD(psd_path(:ET_COBA_20km), ' '; interpolation = :loglog)
```

`psd_path` accepts symbols or strings. Detector defaults in `sensitivities` come from the supplied
[sensitivity catalog](data/sensitivity.toml): H1/L1 use A+,
V1 uses Virgo O5 low, K1 uses KAGRA 128 Mpc, E1–E3 use ET COBA 10 km,
S1/S2/R1/R2 use ET COBA 15 km, and C1/C2 use the CE reference curve.
Curve names identify sensitivity designs independently of geometry; choosing
an alternative PSD does not change arm lengths. GWNoise controls interpolation
and frequency coverage; its default is to throw outside the tabulated band.
GWNoise provides local paths; GWDetectors maps detector names to curve names
without depending on GWNoise at runtime.
The supplied catalog comments retain their original project context.

## Composition with waveform generators

Pass frequencies to generate FrequencySeries polarizations with channels `(:plus, :cross)`:

```julia
using FrequencyDomainWaveforms, GWDetectors, GWSeries
f = 0.0:0.25:512.0
p = (; mass_1=36.0, mass_2=29.0, luminosity_distance=500.0, theta_jn=0.4, phase=1.3)
sky = (; ra=1.2, dec=-0.4, psi=0.7, geocent_time=1126259462.25)
polarizations = hphc(f, p, IMRPhenomD())
strain = project_fd(polarizations, sky, detectors.H1; start_time=1126259460.0, channel=:H1)
```

The destination start is explicit: `start_time` relative to `reference_time` (default `0`), so the absolute
GPS start is `reference_time + start_time` and the output series carries both. Output channels default to `(:strain,)`; supply
`channel` for a detector label. The source epoch is peak-relative and is included
in the projection phase, so FFT-converted TD waveforms retain their first-sample
reference. Subtracting the large destination reference and start precedes adding the small arrival delay and source offset to retain GPS precision.

For repeated projections, use the two-column matrix from a frequency-domain generator directly.
`hphc!` refills a caller-owned polarization matrix, and `project_fd!` fills a caller-owned strain vector.

```julia
pol = parent(hphc(f, p, IMRPhenomD()))
hphc!(pol, f, p, IMRPhenomD())  # reuse the polarization buffer
h = project_fd(pol, sky, detectors.H1; frequencies = f, start_time = 1126259460.0)
project_fd!(h, pol, sky, detectors.L1; frequencies = f, start_time = 1126259460.0)
```

For separate polarization vectors, use
`project_fd((;plus=hp,cross=hc), sky, detector; frequencies=f, start_time=t0,
reference_time=0.0, gmst_time=sky.geocent_time)`. This returns an ordinary vector. The phase kernel
broadcasts over integer frequency-bin indices. It subtracts the large destination
epochs (`sky.geocent_time - reference_time - start_time`) before adding the small
arrival delay and source epoch, retaining sub-microsecond timing precision at
GPS-scale epochs. `gmst_time` sets antenna factors; arrival delays use
`sky.geocent_time`. Extra sky keys are ignored. This is the fixed long-wavelength response.

## Custom geometry

```julia
custom = Detector(; latitude = 0.6, longitude = -1.1, elevation = 50.0,
    xarm_azimuth = 0.2, yarm_azimuth = 0.2 + π/3,
    xarm_tilt = 0.001, yarm_tilt = -0.002, arm_lengths = (3000.0, 3000.0))
cartesian = Detector(custom.vertex, custom.xarm, custom.yarm, custom.arm_lengths)
D = detector_tensor(custom)  # 3×3 SMatrix
```

Geodetic construction uses WGS-84 (radius 6378137 m, inverse flattening
298.257223563). Azimuth increases clockwise from north; tilt is positive above
the local horizontal. Arms may be nonorthogonal but must be nonparallel unit
vectors. Unit-norm validation allows absolute error `1e-6` to preserve KAGRA's
published precision. Cartesian directions are never renormalized. Arm lengths
are full lengths, stored as metadata; they do not enter the long-wavelength
response tensor `(xarm ⊗ xarm - yarm ⊗ yarm)/2`. Input types are promoted without
forcing Float64. Geometry is real-valued; `Detector{T<:Number}` is not limited to `Float64`. Cartesian vectors and arm lengths are stored as
`SVector`s; `detector_tensor` returns an `SMatrix`, indexed as `D[i, j]`.

The antenna response builds an Earth-fixed orthonormal wave-frame basis from the
source direction and rotates it by `psi` to obtain polarization vectors `p` and
`q`. With symmetric `D = detector_tensor(d)`, the direct contractions are
`Fplus = pᵀ D p - qᵀ D q` and `Fcross = 2 pᵀ D q`, preserving the package's
polarization signs. Arrival delay shares the same Earth-fixed source direction,
with detector-minus-geocenter time `-dot(vertex, direction)/c`.

## Differentiation

ForwardDiff and Mooncake are tested (`just test-integration-detectors`). Enzyme and Reactant
compilation were tested earlier and are deferred; see the repository history.
Response, timing, and projection functions assume the argument domains documented
in their docstrings and do not validate values. Projection assumes prevalidated polarization vectors and a fixed domain. Geometry constructors accept `check=false` to
bypass numerical geometry validation inside differentiated calls with prevalidated
inputs; vector sizes and numeric element types are still checked. GPS derivatives
are tested away from integer-second rounding
boundaries and leap transitions. Scalar geometry uses StaticArrays; projection uses
broadcast over the frequency array.

## Provenance and conventions

Site parameters used by the independent reference fixtures below are listed
with their primary sources. Angles are radians in code; azimuths are shown
clockwise from geodetic north, and tilts are positive above the local horizontal.

| Site | Latitude (rad) | Longitude (rad) | Elevation (m) | x arm az (°) | y arm az (°) | x tilt (rad) | y tilt (rad) | Survey lengths (m) | Nominal lengths (m) | Source and verification |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| H1 | 0.8107952638302022 | −2.084056769166123 | 142.554 | 324.0006 | 234.0006 | −6.195e-4 | 1.25e-5 | 3995.08418, 3995.04437 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Tables 4/18; lengths [LIGO-T060064-00](https://dcc.ligo.org/public/0027/T060064/000/T060064-00.pdf) |
| L1 | 0.533423135055784 | −1.584309370782929 | −6.574 | 252.2835 | 162.2835 | −3.121e-4 | −6.107e-4 | 3995.15, 3995.15 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Table 18; lengths [LIGO-T060064-00](https://dcc.ligo.org/public/0027/T060064/000/T060064-00.pdf) |
| V1 | 0.7615118398425819 | 0.18333805212847526 | 51.884 | 19.4326 | 289.4326 | 0 | 0 | 3000, 3000 | 3000, 3000 | [Anderson et al., gr-qc/0008066](https://arxiv.org/abs/gr-qc/0008066) App. B (coordinates, azimuths, zero tilts); 3 km nominal via [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) App. D / VIR-065A-08 |
| K1 | 0.6355068496899493 | 2.3964410153317584 | 414.181 | 60.3962348916 | 330.3964237033 | 0.0031414 | −0.003627 | 3026.507, 3023.222 | 3000, 3000 | [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) App. D (secondary, citing JGW-G1503824; **primary source not confirmed**) |

**K1 provenance gap.** The KAGRA primary document JGW-G1503824 (KAGRA DocDB 3824)
is access-restricted and returned HTTP 401 during this review, so the K1
repository-catalog values above agree only to the precision tabulated in the
secondary compilation LIGO-T970130-v4 Appendix D (which cites JGW-G1503824),
not with a verified primary source. Do not treat those K1 rows as primary-source
confirmation or invent a citation. The built-in K1 geometry uses these
documented secondary-compilation values with the provenance gap explicit; the
orientation and tilts remain documented from that secondary compilation pending
access to JGW-G1503824.

**Timing and response conventions.** GMST uses the published IAU 1982 mean
sidereal time expression (Aoki, Guinot, Kaplan, Kinoshita, McCarthy & Seidelmann,
A&A 105, 359 (1982); IAU 1982 Resolution C1, implemented by ERFA `gmst82` and
Astropy's `IAU1982` model): with `T = (JD_UT1 − 2451545)/36525` in Julian
centuries, `GMST_seconds = 67310.54841 + (3155760000 + 8640184.812866) T +
0.093104 T² − 6.2e−6 T³`, converted at 86400 s per full turn. UT1−UTC is set to
zero, there is no equation of equinoxes, and the leap-second history follows IERS
Bulletin C (1981-07-01 through 2017-01-01, then 18 s). Positive leap transitions
are recorded as UTC effective dates and converted to GPS seconds at the inserted
23:59:60 second (nominal UTC seconds since 1980-01-06 00:00:00 UTC plus the
prior cumulative offset); whole and fractional seconds stay separate when
forming `T` from the integer UTC day, seconds of day and fractional second.
Geodetic vertex and arm
construction uses WGS-84 (`a = 6378137 m`, inverse flattening `298.257223563`)
and the axis conventions of Anderson et al., PRD 63 042003 (gr-qc/0008066)
Eqs. B11–B17 as corrected in LIGO-T980044-10 §2.1. The response tensor is
`D = (xarm ⊗ xarm − yarm ⊗ yarm)/2`; the wave-frame polarization basis and
`F+`/`F×` projections follow gr-qc/0008066 Eqs. B2–B10, with polarization angle
`psi` and arrival delay `-dot(vertex, direction)/c`. LIGO-T980044-10 quotes a
rounded semi-minor axis `b = 6356752.314 m`; bilby's geodetic helper repeats
that rounding. The package WGS-84 constructor and independent generator use the
defining inverse flattening. Before the PR2 geometry rewrite, the legacy pinned
Cartesian H1/L1/V1 constants differed from this construction by about
0.21–0.28 mm (K1 about 0.12 mm against the rounded K1 inputs) before the K1
arm-direction difference; the built-ins now use the WGS-84 constructor directly.

The geometry built-ins and GMST kernel, and the response, delay and projection
kernels, follow the published definitions above. Provenance review and MIT
relicensing under issue #182 are complete.
Independent expected values use Astropy's IAU 1982 timing (with IERS network
downloads disabled and `delta_ut1_utc = 0`) and plain NumPy/math geometry,
response, delay and projection calculations. Bilby comparisons are kept
separately for interoperability only because its timing and delay paths share
LAL ancestry. The detector fixture generator blocks `lal`/`lalsimulation`
imports, records package versions, and emits no LAL-generated or cached-tensor
fields.

Generate independent fixtures with
`uv run --project python python python/generate_detectors.py`. Missing fixtures
warn locally and fail when `CI=true`. The shared `python/` environment declares
Astropy directly while retaining `lalsuite` for waveform fixtures.

Finite-arm transfer functions, rotating time-domain response, extra polarizations,
noise, calibration, and a network container remain future work.

### References and license

MIT; see [LICENSE](LICENSE). The geometry, sidereal-time, response, delay, and
projection kernels implement the published definitions above, and the
independent fixture generator does not import LAL. GWDetectors was relicensed
from GPL-2.0-or-later under MIT after maintainer provenance and licensing
approval under issue #182. Sources:
[LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf),
[LIGO-T060064-00](https://dcc.ligo.org/public/0027/T060064/000/T060064-00.pdf),
[LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf),
[Anderson et al., PRD 63 042003](https://doi.org/10.1103/PhysRevD.63.042003),
[IERS Bulletin C](https://www.iers.org/IERS/EN/Publications/Bulletins/bulletins.html),
Aoki et al., A&A 105, 359 (1982) (IAU 1982 GMST),
KAGRA JGW-G1503824 ([DocDB 3824](http://gwdoc.icrr.u-tokyo.ac.jp/cgi-bin/DocDB/ShowDocument?docid=3824),
access-restricted and not independently verified).

## Series migration

Projection accepts polarization series and returns detector series. For repeated AD
work, retain fixed frequency/epoch keywords and plain sample arrays. Metadata is
configuration; runtime-changing grids and FFT differentiation are outside acceptance.

## Local acceptance tests

Geometry, timing, antenna and phase-sensitive projection gradients compare ForwardDiff and Mooncake, reusing the package-local AD helpers.

From the repository root, run `just test-integration-detectors`. These `:integration` items are excluded
from default `Pkg.test()` and CI. See the [selection and SNR conventions](../../README.md#development-and-tests).
