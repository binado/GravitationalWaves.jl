# AbstractWaveforms

The interface shared by the gravitational-wave waveform backends. A concrete
`AbstractWaveformGenerator` holds the model configuration and can be reused across parameter draws.

```julia
generator(coords, params) -> Matrix     # columns: plus, cross
generator(prototype, params) -> TimeSeries or FrequencySeries
hphc_fd(f, params, generator) -> Matrix  # columns: plus, cross
hphc_td(t, params, generator) -> Matrix
```

With a plain coordinate vector or range, the generator must support exactly one domain. A
`SpectralGrid` or `TimeGrid` selects the domain and returns a matrix. A `FrequencySeries` or
`TimeSeries` prototype selects the domain and returns a series. The explicit `hphc_fd` and
`hphc_td` functions also select the domain. Each backend defines supported grids and parameter
representations. For example, FD backends use uniform frequency grids and accept `NamedTuple`s
with bilby's parameter names. These calls perform evaluation in the selected domain.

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

Native FD generators also accept caller-owned buffers. `hphc_fd!(out, f, params, generator)`
returns its complex plus/cross matrix, and `amplitude_phase_fd!(amplitude, phase, f, params, generator)`
returns a named tuple of the two real buffers. Each call overwrites the output, including inactive bins.

## Higher modes in either domain

Subtype `HigherModesWaveformGenerator` and implement either or both:

```julia
waveform_modes_td(generator, params; kwargs...) -> (; t, mode_indices, modes)
waveform_modes_fd(f, params, generator) -> (; mode_indices, positive, negative)
```

The default `hphc_td` and `hphc_fd` evaluate the corresponding method once. No automatic
FFT conversion is provided. Modes are standard spin-weight -2 spherical modes in a fixed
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

Coordinate-based `hphc_fd(f, params, generator)` and `hphc_td(times, params, generator)`
return ordinary matrices with plus/cross columns. Grid restrictions and out-of-support
behavior belong to each backend; this interface does not promise arbitrary FD arrays.

`hphc_fd(prototype::FrequencySeries, params, generator)` preserves its frequency band and any recorded FFT length,
returning channels `(:plus, :cross)` with epoch zero. It ignores prototype values,
channels, and epoch. Detector projection applies arrival-time placement separately.
`hphc_td(prototype::TimeSeries, params, generator)` evaluates its peak-relative times
and preserves its epoch and sampling interval, replacing channels with `(:plus, :cross)`.
Do not pass absolute detector GPS times as peak-relative waveform coordinates.

The convenience `hphc_td(generator, params; dt=...)` returns a model-duration TimeSeries.
`hphc_td(generator, params; times=uniform_range)` also returns TimeSeries; use the
coordinate-first method for backend-supported nonuniform times and an ordinary matrix.
Use `h[:, :plus]` on series, `h[:, 1]` on ordinary matrices, and `flatten(h)` for series
storage plus reconstructible metadata. Lower-level mode and amplitude/phase APIs are unchanged.

## Local acceptance tests

Shared harmonic assembly AD covers mode sums and both FD and TD polarization assembly, including poles, using ForwardDiff, Mooncake and finite differences.

From the repository root, run `just test-integration-assembly`. These `:integration` items are excluded
from default `Pkg.test()` and CI. See the [selection and SNR conventions](../../README.md#development-and-tests).
