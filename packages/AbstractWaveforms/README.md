# AbstractWaveforms

The shared interface for frequency- and time-domain gravitational-wave waveform generators. A concrete `AbstractWaveformGenerator` holds fixed model configuration and can be reused across parameter draws.

## Usage

Pass a uniform range or vector to `polarizations`. The result is a `(length(x), 2)` matrix with the plus and cross polarizations as columns, complex for a frequency-domain generator and real for a time-domain one.

```julia
using AbstractWaveforms, PhenomWaveforms

g = IMRPhenomD()
domain(g) == FrequencyDomain
f = 0.0:0.25:1024.0                     # Hz
H = polarizations(f, params, g)                  # complex, merger at t = 0
A = amplitude(f, params, g)                     # distance-normalized strain amplitude
ϕ = phase(f, params, g)                         # unwrapped phase in radians
both = amplitude_phase(f, params, g)            # one call for both arrays
duration = chirp_time(20.0, params, g)           # seconds, for supported generators
polarizations!(H, f, params, g)                  # overwrite H

model = IMRPhenomT()
domain(model) == TimeDomain
t = -0.5:1/4096:0.05                    # seconds relative to peak
h = polarizations(t, params, model)              # real
span = polarizations(params, model; dt = 1/4096) # (; t, h) over the model's native span
```

`hphc` and `hphc!` remain aliases for `polarizations` and `polarizations!`. Backend authors should move their former unchecked `polarizations` methods to `raw_polarizations` and `raw_polarizations!`.

Arrays carry no coordinates, so keep `f` or `t` next to them. The parameters and the grid are checked on every call.

Every generator provides `approximant`, `fref`, `fmin`, and `fmax`, plus capability queries `domain`, `supports_tides`, `spin_support` (`:none`, `:aligned`, or `:precessing`), and `isdifferentiable`.

## Transforming between domains

`FourierTransformed(g)` reverses `domain(g)` using a loaded `AbstractFFTs` backend:

```julia
using FFTW

w = FourierTransformed(model; ntimes = 8192, taper = (0.2, 0.0))
H = polarizations(20.0:0.25:512.0, params, w)
long = range(-3.5; step = 1 / 4096, length = 16384)
h = polarizations(long, params, FourierTransformed(g))
```

A time-domain model needs the FFT length `ntimes = N`, because a band alone does not determine `dt`. The model span must fit in `N` samples at `dt = 1 / (N * step(f))`. Frequency-to-time transforms evaluate the dual spectrum from DC and invert; signals longer than `length(t) * step(t)` wrap around.

## Windows

`TophatWindow()`, `HannWindow()`, `SineWindow()` and `PlanckWindow(start_width, end_width)` weight a time series before its Fourier transform. They take the elapsed fraction of its duration and are zero outside `0 <= x < 1`:

```julia
weights = HannWindow().((0:(n - 1)) ./ n)
power = abs2.(rfft(weights .* strain) .* dt) ./ (sum(abs2, weights) / n)
```

The widths of `PlanckWindow` are fractions of the duration; those of `taper` above are in seconds. For segments that overlap by half, the squared sine windows add up to a constant and the squared Hann windows do not.

## Implementing a backend

The `AbstractWaveformGenerator` docstring defines the full contract. Subtype `AbstractWaveformGenerator{D}` (with `D` = `FrequencyDomain` or `TimeDomain`) to derive `domain`, and choose one of three paths:

- **Direct polarizations**: implement `AbstractWaveforms.raw_polarizations(x, params, g)` returning a plain `(length(x), 2)` plus/cross matrix (and optionally `raw_polarizations!` for in-place writes).
- **FD aligned-spin quadrupole**: subtype `AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}` and implement `amplitude_phase(f, params, g) -> (; amplitude, phase)` (plus optionally `amplitude_phase!`). The inherited `raw_polarizations` applies `(1 + cos(theta_jn)^2) / 2` and `-im * cos(theta_jn)`, with `theta_jn` from `mode_angles`.
- **Higher modes (FD or TD)**: subtype `HigherModesWaveformGenerator{D}` and implement `spherical_modes`:
  - Time domain: `spherical_modes(t, params, g)` and `spherical_modes(params, g; dt)` returning `(; t, mode_indices, modes)`.
  - Frequency domain: `spherical_modes(f, params, g)` returning `(; mode_indices, positive, negative)` with both `+f` and `-f` branches.

Modes are spin-weight −2 harmonics in a fixed frame, normalized by distance and excluding observer inclination, stored as `(sample, mode)` with unique ordered `(l, m)` labels (`2 ≤ l ≤ 5`). Every method receives the parameters as the caller gave them, and checks and converts them itself. Inherited assembly calls `spherical_modes` or `amplitude_phase` once, then `mode_angles`, so keep expensive work out of the latter. Override `mode_angles(params, g)` if the viewing convention differs from `(params.theta_jn, 0)`. Public helpers `mode_angles`, `mode_sum`, and `sylm_m2` support finite pole derivatives and promoted numeric types.

Shared contract checks live in [AbstractWaveformsTests](../AbstractWaveformsTests) (`test_generator_contract`, `test_amplitude_phase_contract`, `test_modes_td_contract`, `test_modes_fd_contract`).

## License

MIT; see [LICENSE](LICENSE).
