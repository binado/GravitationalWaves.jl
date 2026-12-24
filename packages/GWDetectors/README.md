# GWDetectors

Native, MIT-licensed Julia geometry, antenna factors, arrival delays, and frequency-domain projection for ground-based interferometers using the long-wavelength approximation.

## Usage

```julia
using GWDetectors

detector = detectors.H1                                 # H1, L1, V1, K1, ET, CE
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)

factors = antenna_pattern(sky, detector)                # (; plus, cross)
delay = time_delay(sky, detector)        # detector minus geocenter (s)
baseline_delay = time_delay(sky, detector, detectors.L1)
max_delay = light_travel_time(detector, detectors.L1)
```

Angles are radians, distances metres, and times GPS seconds. Arrival delay is `-dot(vertex, direction_to_source) / c`. GMST is unwrapped relative to J2000 using the IAU 1982 mean sidereal time expression (UT1−UTC = 0, no equation of equinoxes) over GPS seconds `[0, 2147483647]` with the IERS Bulletin C leap-second history through 2017-01-01 (18 s thereafter).

### Built-in detectors and sensitivities

`detectors` is an immutable `NamedTuple` containing `H1`, `L1`, `V1`, `K1`, triangular ET (`E1`–`E3`), L-shaped ET (`S1`, `S2`, `R1`, `R2`), and CE (`C1`, `C2`), transcribed from [geometry.toml](data/geometry.toml). `sensitivities` maps each detector to a default curve name in [sensitivity.toml](data/sensitivity.toml) for loading with [GWNoise](../GWNoise) (no runtime dependency):

```julia
using GWDetectors, GWNoise

curve = InterpolatedPSD(sensitivities.H1)
value = curve(100.0)
```

## Waveform projection

`project` composes directly with `FrequencySeries` polarizations from any `AbstractWaveforms` backend:

```julia
using FrequencyDomainWaveforms, GWDetectors, GWSeries

f = 0.0:0.25:512.0
θ = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3,
    ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)

polarizations = hphc(f, θ, IMRPhenomD())  # reads the source
strain = project(polarizations, θ, detectors.H1; start_time = 1126259460.0, channel = :H1)
network_strain = project(polarizations, θ, (; detectors.H1, detectors.L1); start_time = 1126259460.0)
```

Pass a network to project onto several detectors at once. With `FrequencySeries` polarizations, a `NamedTuple` such as `(; detectors.H1, detectors.L1)` labels the output channels from its keys, and a `Tuple` needs the `channels` keyword. With plain arrays, both return a `(frequency, detector)` matrix in network order. One joint sample serves both calls: the waveform ignores the sky position and time, and the projection ignores the source.

For repeated evaluations, project plain polarization matrices in place with `project!`:

```julia
pol = parent(polarizations)
h = project(pol, θ, detectors.H1; frequencies = f, start_time = 1126259460.0)
project!(h, pol, θ, detectors.L1; frequencies = f, start_time = 1126259460.0)
```

The destination start is `reference_time + start_time` (`reference_time` defaults to `0.0`). Large destination epochs are subtracted before adding arrival delays and source offsets to retain sub-microsecond precision. Pass `gmst_time` to override the time used for antenna factors (defaults to `sky.geocent_time`).

## Custom geometry

```julia
custom = Detector(; latitude = 0.6, longitude = -1.1, elevation = 50.0,
    xarm_azimuth = 0.2, yarm_azimuth = 0.2 + π / 3,
    xarm_tilt = 0.001, yarm_tilt = -0.002, arm_lengths = (3000.0, 3000.0))
D = detector_tensor(custom)  # 3×3 SMatrix: (xarm ⊗ xarm - yarm ⊗ yarm) / 2
```

Geodetic construction uses WGS-84 (`a = 6378137 m`, inverse flattening `298.257223563`). Azimuth increases clockwise from north; tilt is positive above horizontal. Arms may be nonorthogonal but must be nonparallel unit vectors (tolerance `1e-6`). Cartesian directions are never renormalized, and arm lengths are stored as metadata only.

## Differentiation

ForwardDiff and Mooncake are verified via `just test-integration-detectors` (Enzyme and Reactant are deferred). Keep metadata, frequencies, and epoch configuration fixed during AD. Geometry constructors accept `check = false` to skip value validation for prevalidated differentiated inputs; test GPS derivatives away from integer-second rounding boundaries and leap transitions.

## Provenance

| Site | Latitude (rad) | Longitude (rad) | Elevation (m) | x arm az (°) | y arm az (°) | x tilt (rad) | y tilt (rad) | Nominal lengths (m) | Source |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| H1 | 0.8107952638302022 | −2.084056769166123 | 142.554 | 324.0006 | 234.0006 | −6.195e-4 | 1.25e-5 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Tables 4/18 |
| L1 | 0.533423135055784 | −1.584309370782929 | −6.574 | 252.2835 | 162.2835 | −3.121e-4 | −6.107e-4 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Table 18 |
| V1 | 0.7615118398425819 | 0.18333805212847526 | 51.884 | 19.4326 | 289.4326 | 0 | 0 | 3000, 3000 | [Anderson et al., gr-qc/0008066](https://arxiv.org/abs/gr-qc/0008066) App. B; [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) |
| K1 | 0.6355068496899493 | 2.3964410153317584 | 414.181 | 60.3962348916 | 330.3964237033 | 0.0031414 | −0.003627 | 3000, 3000 | [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) App. D (**secondary; primary unconfirmed**) |

**K1 provenance gap:** KAGRA primary document JGW-G1503824 (DocDB 3824) is access-restricted and unverified. Built-in K1 uses the secondary compilation LIGO-T970130-v4 App. D until access is available.

Geodetic and response equations follow Anderson et al., PRD 63 042003 (gr-qc/0008066) Eqs. B2–B17 (with LIGO-T980044-10 §2.1 corrections). Timing follows Aoki et al., A&A 105, 359 (1982) and [IERS Bulletin C](https://www.iers.org/IERS/EN/Publications/Bulletins/bulletins.html). Independent reference fixtures are generated with Astropy and NumPy via `uv run --project python python python/generate_detectors.py` (no LAL imports).

## License

MIT; see [LICENSE](LICENSE).
