# AbstractWaveforms

The shared interface for frequency- and time-domain gravitational-wave waveform generators. A concrete `AbstractWaveformGenerator` holds fixed model configuration and can be reused across parameter draws.

## Usage

Pass a uniform range or vector to `hphc`. The result is a `(length(x), 2)` matrix with the plus and cross polarizations as columns, complex for a frequency-domain generator and real for a time-domain one.

```julia
using AbstractWaveforms, FrequencyDomainWaveforms, TimeDomainWaveforms

g = IMRPhenomD()
domain(g) == FrequencyDomain
f = 0.0:0.25:1024.0                     # Hz
H = hphc(f, params, g)                  # complex, merger at t = 0
hphc!(H, f, params, g)                  # overwrite H

model = IMRPhenomT()
domain(model) == TimeDomain
t = -0.5:1/4096:0.05                    # seconds relative to peak
h = hphc(t, params, model)              # real
span = hphc(params, model; dt = 1/4096) # (; t, h) over the model's native span
```

Arrays carry no coordinates, so keep `f` or `t` next to them. The parameters and the grid are checked on every call. To reuse one draw, prepare it with the generator that will evaluate it:

```julia
p = waveform_parameters(g, params)      # checked, specific to g
hphc(f, p, g)                           # same result as hphc(f, params, g)
hphc!(H, f, p, g)
```

A prepared value is rejected by any other generator configuration.

Every generator provides `approximant`, `fref`, `fmin`, and `fmax`, plus capability queries `domain`, `supports_tides`, `spin_support` (`:none`, `:aligned`, or `:precessing`), and `isdifferentiable`.

## Transforming between domains

`FourierTransformed(g)` reverses `domain(g)` using a loaded `AbstractFFTs` backend:

```julia
using FFTW

w = FourierTransformed(model; ntimes = 8192, taper = (0.2, 0.0))
H = hphc(20.0:0.25:512.0, params, w)
long = range(-3.5; step = 1 / 4096, length = 16384)
h = hphc(long, params, FourierTransformed(g))
```

A time-domain model needs the FFT length `ntimes = N`, because a band alone does not determine `dt`. The model span must fit in `N` samples at `dt = 1 / (N * step(f))`. Frequency-to-time transforms evaluate the dual spectrum from DC and invert; signals longer than `length(t) * step(t)` wrap around.

`AbstractWaveforms.planck_window(n, dt; start_width, end_width)` returns the taper as a vector, to apply to other time-domain data as `window .* x`.

## Implementing a backend

The `AbstractWaveformGenerator` docstring defines the full contract. Subtype `AbstractWaveformGenerator{D}` (with `D` = `FrequencyDomain` or `TimeDomain`) to derive `domain`, implement `waveform_parameters(g, params)` (there is no fallback), and choose one of three paths:

- **Direct polarizations**: implement `AbstractWaveforms.polarizations(x, params, g)` returning a plain `(length(x), 2)` plus/cross matrix (and optionally `polarizations!` for in-place writes).
- **FD aligned-spin quadrupole**: subtype `AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}` and implement `amplitude_phase(f, params, g) -> (; amplitude, phase)` (plus optionally `amplitude_phase!`). The inherited `polarizations` applies `(1 + cos(theta_jn)^2) / 2` and `-im * cos(theta_jn)`, with `theta_jn` from `mode_angles`.
- **Higher modes (FD or TD)**: subtype `HigherModesWaveformGenerator{D}` and implement `spherical_modes`:
  - Time domain: `spherical_modes(t, params, g)` and `spherical_modes(params, g; dt)` returning `(; t, mode_indices, modes)`.
  - Frequency domain: `spherical_modes(f, params, g)` returning `(; mode_indices, positive, negative)` with both `+f` and `-f` branches.

Modes are spin-weight −2 harmonics in a fixed frame, normalized by distance and excluding observer inclination, stored as `(sample, mode)` with unique ordered `(l, m)` labels (`2 ≤ l ≤ 5`). Inherited assembly prepares once and passes the prepared value to `spherical_modes`, `amplitude_phase` and `mode_angles`. Override `mode_angles(params, g)` if the viewing convention differs from `(params.theta_jn, 0)` or the prepared value has no `theta_jn`. Public helpers `mode_angles`, `mode_sum`, and `sylm_m2` support finite pole derivatives and promoted numeric types.

Shared contract checks live in [AbstractWaveformsTests](../AbstractWaveformsTests) (`test_generator_contract`, `test_amplitude_phase_contract`, `test_modes_td_contract`, `test_modes_fd_contract`).

## License

MIT; see [LICENSE](LICENSE).
