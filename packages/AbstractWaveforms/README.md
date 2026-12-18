# AbstractWaveforms

The interface shared by the gravitational-wave waveform backends. A concrete
`AbstractWaveformGenerator` holds the model configuration and can be reused across parameter draws.

```julia
hphc(grid::SpectralGrid, params, generator) -> Matrix          # columns: plus, cross
hphc(grid::TimeGrid, params, generator; kwargs...) -> Matrix
hphc(series::FrequencySeries, params, generator) -> FrequencySeries
hphc(series::TimeSeries, params, generator; kwargs...) -> TimeSeries
hphc(params, generator; dt, kwargs...) -> TimeSeries            # the model's own span
hphc!(out, grid_or_series, params, generator) -> out            # out: (length(grid), 2) matrix
hphc!(out::FrequencySeries, params, generator) -> out           # or out::TimeSeries
```

The argument type names the domain: a `SpectralGrid` or `FrequencySeries` selects the frequency
domain, a `TimeGrid` or `TimeSeries` the time domain (peak-relative times), and no grid lets the
model choose its own time span at sampling interval `dt`. Untyped coordinate vectors are
rejected; wrap them as `SpectralGrid(f)` or `TimeGrid(t)`. Series results have channels
`(:plus, :cross)`: FD output keeps the band and any recorded FFT length with epoch zero, TD
output keeps the series' times, start and reference. Input samples and channels are ignored.
Keyword arguments are forwarded on TD paths only.

A bare generator is evaluated only in a domain it natively supports
(`supports_frequency_domain`, `supports_time_domain`); anything else throws `ArgumentError`.
Nothing is ever Fourier transformed implicitly. Each backend defines its supported grids and
parameter representations; FD backends use uniform frequency grids and accept `NamedTuple`s
with bilby's parameter names.

`hphc!` writes into a one-based `(length(grid), 2)` destination (else `DimensionMismatch`),
returns it and overwrites every row. A series destination supplies its own grid and needs
channels `(:plus, :cross)`; an FD destination also needs `start_time == 0` and
`reference_time == 0` (else `ArgumentError`). Native FD backends write in place; other
generators evaluate once, allocate and copy.

### Transforming between domains: `FourierTransformed`

The opt-in wrapper `FourierTransformed(generator; taper = nothing)` evaluates a single-domain
generator natively and transforms to the domain of the output grid; the grid alone fixes the
direction. All FFTs run through GWSeries' physical `rfft`/`irfft`, so load an AbstractFFTs
backend (for example `using FFTW`); AbstractWaveforms has no FFT dependency.

```julia
w = FourierTransformed(IMRPhenomT(minimum_frequency = 15.0); taper = (0.2, 0.0))
sgrid = SpectralGrid(0.0:0.125:1024.0; time_samples = 131072)  # band of a 16384 Hz, 8 s segment
H = hphc(sgrid, p, w)                             # TD → FD, (8193, 2) matrix
hphc!(H, sgrid, p2, w) === H

v = FourierTransformed(IMRPhenomD())
h = hphc(TimeGrid(-6.0, 1 / 4096, 32768), p, v)  # FD → TD on peak-relative times
```

- TD → FD: the model's own span is evaluated at `dt = 1/(N df)` with `N = time_samples(grid)`,
  optionally Planck-tapered (`taper = (start_width, end_width)` in seconds), zero-padded to `N`
  samples and transformed. Phases are referenced to merger at `t = 0`, the grid's band is sliced
  out (it may start above DC) and bins outside the generator's frequency bounds are zero. The
  grid must record `time_samples`, and the model must fit in `N` samples.
- FD → TD: the spectrum is evaluated on the DC-based grid dual to the `N` requested times,
  shifted to the first time and inverted, so samples land exactly on the times. Content longer
  than `N dt` wraps around. No keyword arguments and no taper.
- On the inner generator's own domain the wrapper evaluates natively. `hphc(params, w; dt)`
  works for a TD inner generator only. The backend hooks forward to the inner generator in its
  own domain and throw `ArgumentError` otherwise: hooks never transform.
- The wrapper forwards the accessors, `validate_parameters` and `is_differentiable`, supports
  both domains, and offers no mode or amplitude/phase APIs. It refuses generators that support
  both domains or neither (so wrappers do not nest).

`validate_parameters(f, params, generator)` checks FD inputs where supported and returns `nothing`
on success. Run it on the host before evaluating a native FD waveform. The generic fallback
accepts everything.

Every generator provides `approximant`, `reference_frequency`, `minimum_frequency` and `maximum_frequency`.
Capability queries include `supports_frequency_domain`, `supports_time_domain`, `supports_tides`,
`supports_amplitude_phase`, `spin_support` (`:none`, `:aligned` or `:precessing`), `supports_mode_array`
and `is_differentiable`. The AD query refers to allocating evaluation with fixed grids and model
configuration. Each backend documents its supported AD engines and parameter coordinates.

The [AbstractWaveformsTests](../AbstractWaveformsTests) package provides shared contract checks,
including `test_generator_contract(g; params, f)`.

MIT; see [LICENSE](LICENSE).

## Aligned-spin quadrupole interface

Generators for aligned-spin, quadrupole-only radiation may subtype
`AlignedSpinQuadrupolarWaveformGenerator <: AbstractWaveformGenerator` and implement

```julia
amplitude_phase_fd(f, params, generator) -> (; amplitude, phase)
```

The returned real vectors describe the inclination-independent strain
`amplitude .* exp.(im .* phase)`. Amplitude is nonnegative and includes distance normalization;
phase is analytic and unwrapped, including reference-phase alignment and model time shifts.
Both vectors are zero at DC and outside configured or intrinsic model support. Phase is zero
wherever amplitude vanishes. Frequencies are in Hz and phase is in radians.

The default `hphc_fd` evaluates `amplitude_phase_fd` once and applies the inclination factors
`(1 + cos(theta_jn)^2)/2` for plus and `-im * cos(theta_jn)` for cross.
Generators continue to store fixed configuration.

Native FD generators also write caller-owned buffers in place through `hphc!`, and `amplitude_phase_fd!(amplitude, phase, f, params, generator)`
returns a named tuple of the two real buffers. Each call overwrites the output, including inactive bins.

## Higher modes in either domain

Subtype `HigherModesWaveformGenerator` and implement either or both:

```julia
waveform_modes_td(generator, params; kwargs...) -> (; t, mode_indices, modes)
waveform_modes_fd(f, params, generator) -> (; mode_indices, positive, negative)
```

The default `hphc_td` and `hphc_fd` evaluate the corresponding method once. No automatic
FFT conversion is provided; wrap the generator in `FourierTransformed` to opt in. Modes are standard spin-weight -2 spherical modes in a fixed
inertial/source frame, normalized by luminosity distance and excluding observer inclination.
Each backend documents its frame and reference-phase convention. TD times are seconds and
modes are physical strain. `mode_indices` is a nonempty ordered tuple of unique signed `(l,m)`
labels, with `2 ≤ l ≤ 5`, including `m=0`; matrices have shape `(sample, mode)`.

FD `positive[i,j]` is h̃ⱼ(f[i]) and `negative[i,j]` is h̃ⱼ(-f[i]), in the same row order.
DC values agree, and both branches vanish outside configured or intrinsic support. The existing
nonnegative, uniform grid contract applies. The assembler independently sums H(f) and H(-f),
then returns `(H(f) + conj(H(-f)))/2` and `im*(H(f) - conj(H(-f)))/2`. It does not assume
any symmetry between signed modes. TD assembly returns `real(H)` and `-imag(H)`.

Backend helpers `mode_angles`, `mode_sum`, and `sylm_m2` are public.
`mode_angles(params, generator)` defaults to `(params.theta_jn, 0)` with reference phase already
in the modes. Override it for another viewing convention. The half-angle harmonic polynomial
supports finite derivatives at the poles and preserves promoted numeric types. Angular
coefficients are computed once per call, independently of sample count.

AbstractWaveformsTests also provides `test_modes_td_contract` and `test_modes_fd_contract`.
Use `viewing_params` to check mode independence with a second observer configuration.
The small committed `test/harmonics.csv` oracle is regenerated with
`uv run --project python/surrogates python python/surrogates/generate_harmonics.py`.

## Backend hooks and migration

Backends implement the public, unexported hooks with raw coordinates and import them qualified
(`import AbstractWaveforms: hphc_fd, hphc_fd!, hphc_td, hphc_td!`):
`hphc_fd(f::AbstractRange{Float64}, params, generator)`,
`hphc_td(t::AbstractVector{<:Real}, params, generator; kwargs...)` (which may accept irregular
times), the model-span `hphc_td(generator, params; dt, kwargs...)` returning a `TimeSeries`, and
optionally the in-place `hphc_fd!`/`hphc_td!`, whose generic fallbacks check the shape,
evaluate once and `copyto!`. Hooks never wrap series and never transform.

| Old call | Replacement |
| --- | --- |
| `g(f, p)`, `hphc_fd(f, p, g)` | `hphc(SpectralGrid(f), p, g)` |
| `g(t, p)`, `hphc_td(t, p, g)` with uniform `t` | `hphc(TimeGrid(t), p, g)` |
| `hphc_td(t, p, g)` with irregular `t` | `AbstractWaveforms.hphc_td(t, p, g)` |
| `g(grid, p)` | `hphc(grid, p, g)` |
| `g(series, p)`, `hphc_fd(series, p, g)`, `hphc_td(series, p, g)` | `hphc(series, p, g)` |
| `hphc_td(g, p; dt)` | `hphc(p, g; dt)` |
| `hphc_td(g, p; times = t)` | `hphc(TimeGrid(t), p, g)`, or `hphc(series, p, g)` for a `TimeSeries` on `t` |
| `hphc_fd!(out, f, p, g)` | `hphc!(out, SpectralGrid(f), p, g)` |

Do not pass absolute detector GPS times as peak-relative waveform coordinates; detector
projection applies arrival-time placement separately. Use `h[:, :plus]` on series, `h[:, 1]`
on matrices, and `flatten(h)` for series storage plus reconstructible metadata. Lower-level
mode and amplitude/phase APIs are unchanged.

## Local acceptance tests

Shared harmonic assembly AD covers mode sums and both FD and TD polarization assembly, including poles, using ForwardDiff, Mooncake and finite differences.

From the repository root, run `just test-integration-assembly`. These `:integration` items are excluded
from default `Pkg.test()` and CI. See the [selection and SNR conventions](../../README.md#development-and-tests).
