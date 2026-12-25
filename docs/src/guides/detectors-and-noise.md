# Detectors and Noise

## Detector geometry and projection

`GWDetectors` is MIT-licensed and provides long-wavelength antenna factors, arrival delays,
and frequency-domain projection for ground-based interferometers:

```@example detectors
using GWDetectors, GWNoise

sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
(;
    antenna = antenna_pattern(sky, detectors.H1),
    delay_h1 = time_delay(sky, detectors.H1),
    delay_hl = time_delay(sky, detectors.H1, detectors.L1),
    max_delay = light_travel_time(detectors.H1, detectors.L1),
)
```

Built-in sites in `detectors` cover `H1`, `L1`, `V1`, `K1`, triangular ET (`E1`–`E3`),
L-shaped ET (`S1`, `S2`, `R1`, `R2`), and CE (`C1`, `C2`). `sensitivities` maps each site to
a default curve name in `GWNoise`.

Construct custom sites with `Detector`:

```@example detectors
custom = Detector(; latitude = 0.6, longitude = -1.1, elevation = 50.0,
    xarm_azimuth = 0.2, yarm_azimuth = 0.2 + π / 3,
    xarm_tilt = 0.001, yarm_tilt = -0.002, arm_lengths = (3000.0, 3000.0))
detector_tensor(custom)
```

### Provenance and conventions

| Site | Latitude (rad) | Longitude (rad) | Elevation (m) | x arm az (°) | y arm az (°) | x tilt (rad) | y tilt (rad) | Nominal lengths (m) | Source |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| H1 | 0.8107952638302022 | −2.084056769166123 | 142.554 | 324.0006 | 234.0006 | −6.195e-4 | 1.25e-5 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Tables 4/18 |
| L1 | 0.533423135055784 | −1.584309370782929 | −6.574 | 252.2835 | 162.2835 | −3.121e-4 | −6.107e-4 | 4000, 4000 | [LIGO-T980044-10](https://dcc.ligo.org/public/0002/T980044/001/T980044-10.pdf) Table 18 |
| V1 | 0.7615118398425819 | 0.18333805212847526 | 51.884 | 19.4326 | 289.4326 | 0 | 0 | 3000, 3000 | [Anderson et al., gr-qc/0008066](https://arxiv.org/abs/gr-qc/0008066) App. B; [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) |
| K1 | 0.6355068496899493 | 2.3964410153317584 | 414.181 | 60.3962348916 | 330.3964237033 | 0.0031414 | −0.003627 | 3000, 3000 | [LIGO-T970130-v4](https://dcc.ligo.org/public/0000/T970130/004/T970130-v4.pdf) App. D (**secondary; primary unconfirmed**) |

- **K1 provenance gap**: primary document JGW-G1503824 (DocDB 3824) is access-restricted and unverified; built-in K1 uses the secondary compilation LIGO-T970130-v4 App. D.
- **Geodesy & response**: WGS-84 (`a = 6378137 m`, inverse flattening `298.257223563`); response tensor `D = (xarm ⊗ xarm − yarm ⊗ yarm) / 2` (arm lengths are metadata only); arrival delay `-dot(vertex, direction) / c`.
- **Timing**: unwrapped J2000-relative GMST using IAU 1982 (UT1−UTC = 0, no equation of equinoxes) over GPS seconds `[0, 2147483647]` with IERS Bulletin C leap seconds through 2017-01-01 (18 s thereafter).

## Noise curves and Gaussian sampling

`GWNoise` loads one-sided PSD/ASD tables as callable `InterpolatedPSD` objects and draws
stationary Gaussian noise on plain arrays satisfying `E[n n†] = S / (2Δf)`:

```@example detectors
using Random

curve = InterpolatedPSD(sensitivities.H1)
f = 20.0:0.25:512.0
S = curve.(f)
noise = GaussianNoise(S, step(f))
W = whitening_factor(noise)
n = rand(Xoshiro(42), noise)
(; available = length(available_psds()), noise_len = length(n), W_len = length(W))
```

Control the frequency band directly with `f`. On a full `rfft` grid, evaluate only in-band
bins and set the rest, including DC and Nyquist, to zero; evaluating a curve outside its table
throws `DomainError` unless `outside = :zero` is passed. `whitening_factor` computes `W = L⁻¹` with `L L† = S` on active bins and
throws `ArgumentError` for non-finite, non-Hermitian, or non-positive-definite blocks.
