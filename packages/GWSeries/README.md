# GWSeries

MIT-licensed `TimeSeries` matrices for uniform time segments and `FrequencySeries`
matrices for uniform one-sided spectra and frequency bands, built on
[TimeseriesBase.jl](https://github.com/brendanjohnharris/TimeseriesBase.jl) and
[DimensionalData.jl](https://github.com/rafaqz/DimensionalData.jl). Rows are samples
or frequency bins (`𝑡` or `𝑓` dimensions); columns are ordered channels (`Var`).
Ordinary matrices, vectors (reshaped to one column), and views can be wrapped without
copying samples. Metadata precision is independent of sample precision.

```julia
using GWSeries
x = TimeSeries(randn(8192, 2); reference_time=1126259460, start_time=0.125,
               sampling_frequency=4096, channels=(:H1, :L1))
array, meta = flatten(x)
y = TimeSeries(2 .* array; meta...)
parent(y)                       # ordinary matrix
grid_metadata(y)                # canonical constructor keywords
times(y)                        # Base range of sample times relative to reference_time(y)
```

Positional constructors mirror TimeseriesBase's `(data, range, channels)` form:

```julia
t = range(0.0; step = 1 / 4096, length = 8192)
TimeSeries(randn(8192), t, :H1)                         # univariate
TimeSeries(randn(8192, 2), t, (:H1, :L1); reference_time = 1126259460)
FrequencySeries(zeros(ComplexF64, 5), 0.0:0.5:2.0, :H1; time_samples = 8)
```

A `Symbol` gives a univariate series; a tuple or vector of names gives matrix storage. Passing a
`TimeGrid` or `SpectralGrid` with plain names keeps the grid's reference.

`grid_metadata(TimeSeries)` contains `start_time`, `reference_time`, `sampling_interval`, and `channels`.
`grid_metadata(FrequencySeries)` contains `start_time`, `reference_time`, `frequency_spacing`, `minimum_frequency`, `channels`, and
`time_samples`. A univariate series (a vector built with `TimeSeries(v; channel = :H1, ...)` or sliced with `x[Var = At(:H1)]`)
reports `channel` (a `Symbol`) instead of `channels`, so `TimeSeries(flatten(s)...)` keeps the vector shape; the `channels` keyword
still stores a vector as one column. (DimensionalData's own `metadata` is unused and returns `NoMetadata()`.)
The grid lives in the dimension lookups: `lookup(x, 𝑡)` wraps a `TimeGrid` of
sample times relative to a reference and `lookup(h, 𝑓)` a `SpectralGrid`, which also records
the phase-reference time and original time length. `times(x)` and `frequencies(h)` return their raw Base
ranges (`range(start_time; step, length)` and `range(f0; step = df, length)`), so code that
computes with coordinates gets ordinary Base range arithmetic. Sample count is derived from storage,
so reconstruction with different row counts changes duration/extent. Constructors
validate intrinsic metadata, one-based storage axes, and unique channel names through
DimensionalData's dimension formatting API. `rebuild(x; data, dims)` retains a series
only for `(𝑡, Var)` or `(𝑓, Var)` dimensions with the appropriate grid
wrapper, forward order, matching regular spacing, point sampling, and unique channels.
It preserves supplied lookups (including lookup metadata) and shares the supplied
sample storage. Noncanonical dimensions produce a `DimArray` with those exact lookup
properties; shape or axis mismatches throw. Series carry no DD name, reference
dimensions, or array metadata.

Grid and storage checks are public qualified functions. Use
`GWSeries.check_same_grid(a, b)`, `GWSeries.check_same_frequency_grid(f, g)`,
`GWSeries.check_data(series, data)`, `GWSeries.check_compatible` and
`GWSeries.check_fourier_domain`, or import the names you use explicitly.

## Migrating from 0.2

| 0.2 | 0.3 |
|---|---|
| `TimeSeries(...; epoch = t)` (absolute) | `start_time` plus `reference_time` (default `0`). `epoch(x) = reference_time(x) + start_time(x)` is still an accessor; `epoch=` now throws an `ArgumentError` that points here. |
| `duration(x) = N * dt` | **Silent behaviour change:** `duration(x)` is TimeseriesBase's span `(N - 1) * dt`, so code that used it as the FFT period (for example `df = 1 / duration(x)`) is now off by one sample and raises no error. The FFT period `N * dt` is `GWSeries.fft_period(x)`. `duration`, `samplingrate` and `samplingperiod` are re-exported from TimeseriesBase (#109). |
| Package-specific shape and dimensions | TimeseriesBase `𝑡` / `𝑓` / `Var` dimensions (#105). Univariate vector series come from `channel = :H1` or `x[Var = At(:H1)]`, and `grid_metadata` reports `channel` for them (#107). |
| `plan_to_frequencydomain`, `plan_to_timedomain`, `transform` | AbstractFFTs plans (#108): `forward = plan_rfft(x)`, `h = forward * x`, `inverse = inv(forward)` (or `plan_irfft(h, n)`), `mul!(h, forward, x)`. One-shot calls are `rfft(x)`, `irfft(h)`, `to_frequencydomain` and `to_timedomain`. |
| TimeseriesTools `powerspectrum` / `energyspectrum` adapters | Removed; `duration` now agrees with TimeseriesBase, so the native TimeseriesTools estimates work on a series directly (#109). |
| Keyword constructors only | Positional `TimeSeries(data, range, channel(s); reference_time)` and `FrequencySeries(data, range, channel(s); reference_time, start_time, time_samples)` (#109). |
| GWDetectors `project_fd(!)` with `epoch`; GMST keyword `reference_time` | `start_time` plus `reference_time` replace `epoch`; the GMST keyword is now `gmst_time`. **Silent behaviour change:** a `reference_time=` passed for the GMST time is now read as the grid reference and raises no error, so rename it. |
| GWInference `DetectorSignal.epoch` | `DetectorSignal.start_time` and `DetectorSignal.reference_time` fields. |

A `reference_time` of zero is the default and means "no reference", so code that only
used relative times needs no change. Consumers that need absolute time must be given the
reference explicitly. GWDetectors `project_series` handles absolute time itself and needs
no guard. See the [GWDetectors README](../GWDetectors/README.md) for the `project_fd`
destination-start convention and the [GWInference README](../GWInference/README.md) for
how `DetectorSignal` takes its grid. The full list of changes is in the
[CHANGELOG](CHANGELOG.md).

## TimeseriesTools interoperability

A `TimeSeries` is a regular multivariate TimeseriesBase array, including when it
has one column. A `FrequencySeries` is a regular multivariate spectrum.
TimeseriesTools and DSP are optional. The following example uses the two-channel `x` above.

```julia
import TimeseriesTools as TT
import DSP  # activates filtering and downsampling in TimeseriesTools

TT.samplingrate(x)             # 4096 Hz
TT.nyquist(x)                  # 2048 Hz
filtered = TT.bandpass(x, [20.0, 500.0])
phase = TT.analyticphase(filtered)
slow = TT.downsample(filtered, 2)
TT.samplingrate(slow)          # 2048 Hz; reference time and channels are kept
power = TT.powerspectrum(x)
TT.freqs(power)                # frequency bins of the estimate
```

`TT.powerspectrum` and `TT.energyspectrum` return native TimeseriesTools estimates
with one column per channel. Use `to_frequencydomain(x)` for complex physical
Fourier coefficients and invertible spectra. `TT.freqs(h)` returns the same
range as `frequencies(h)` for a GWSeries spectrum or band.

For algorithms that require native time and variable dimensions, use
`native = TT.Timeseries(x)`. This shares sample storage and keeps the `𝑡` and `Var`
dimensions, but replaces the grid with a plain range of relative times, so the
`reference_time` and the grid checks are dropped. Changes to the samples affect both arrays.
Keep the GWSeries wrapper when combining signals that require grid and reference-time checks.

`duration(x)` is TimeseriesBase's span `last(times(x)) - first(times(x))`, `(N - 1) * dt`, on
a GWSeries series and on the native array alike, so TimeseriesTools spectral estimates need no
adapters. The FFT period `N * dt = 1 / frequency_spacing(rfft(x))` is `GWSeries.fft_period(x)`.
`samplingrate` and `samplingperiod` are re-exported from TimeseriesBase.

## Array operations and selection

### Plotting with Makie

Load a Makie backend such as CairoMakie to plot all channels as lines with a
legend. Time is shown in seconds since `epoch(x)`; frequency is in Hz.
Complex frequency series require an explicit representation: `:magnitude`,
`:phase`, `:real`, or `:imaginary`. Real frequency values are plotted as stored.

```julia
using CairoMakie
lines(x)
lines(h; representation = :magnitude)
```

Use `lines!(ax, x)` to add lines to an existing axis; call `axislegend(ax)`
when a legend is wanted. Pass `axis` and `figure` keyword tuples to `lines`
to customize the created axis and figure. Makie also exports `TimeSeries`, so
use `GWSeries.TimeSeries` when constructing one after loading both packages.

Series are `AbstractDimArray`s, so DimensionalData selectors, broadcasting, reductions,
plotting recipes, and Tables interop apply. A result is still a series only when it
keeps a valid grid; otherwise it is a plain `DimArray` that keeps the labels but not
the series guarantees.

| Operation | Result |
|---|---|
| same-grid `+`, `-`, scalar `*` and `/`, broadcasting, `map`, `copy`, `similar`, `cumsum(; dims=1)`, contiguous or strided time slices, contiguous frequency bands, channel selection | series |
| `reverse`, `circshift`, `diff`, strided frequency slices, reductions (`sum(; dims=1)`), `x * A`, `x * x'`, `permutedims`, repeated channels, `cumsum(; dims=2)` | `DimArray` |
| grid, epoch, or channel-order mismatch between operands | throws |

```julia
2 .* x                          # TimeSeries, unchanged grid
x[Var = At(:H1)]               # univariate TimeSeries (vector); channel kept in refdims
x[Var = At([:L1, :H1])]        # TimeSeries, channels in the requested order
x[101:200, :]                   # copy, advanced epoch
x[𝑡 = t0 .. t0 + 1]       # closed interval of times relative to reference_time(x)
x[1:2:end, :]                   # TimeSeries with doubled sampling interval
view(x, 101:200, :)             # TimeSeries wrapping shared storage
h[𝑓 = 20 .. 1024]            # FrequencySeries retaining epoch and FFT length
```

`At`, `Near`, and `..` are re-exported; load DimensionalData for its other selectors.
Positional and keyword indices cannot be mixed in one call (`x[𝑡 = 1:4, Var = At(:H1)]`
works). Reversed or irregular time selections return `DimArray`s. Frequency selections
preserve `FrequencySeries` for contiguous ranges. Strided, reversed or irregular
frequency selections return a `DimArray`. In-place reordering (`reverse!`, `sort!`) cannot change the type, so avoid it on
series. `crop(x; start, stop)` and `pad(x; before, after)` operate on time samples. Crop
uses grid-aligned half-open boundaries on the relative grid; padding before moves the start time.

### Relative time and reference times

Sample times are stored *relative* to a `reference_time` (default `0`), so the large GPS
offset never enters the grid arithmetic: one ulp near GPS 1.1e9 s is about 238 ns, but the
relative coordinates of a few-second segment resolve to picoseconds. The absolute time of a
sample is `reference_time(x) + t`, and `epoch(x) = reference_time(x) + start_time(x)` is the
absolute time of the first sample (or the phase reference of a spectrum). `epoch` is
only an accessor; constructors take `start_time` and `reference_time`.

References are labels, not measurements. Operands with different references throw (no
tolerance), and `𝑡` selectors work on the relative values. Two named operations
change them, and they are different things:

```julia
timeshift(x, Δt)               # move the signal later: reference += Δt, grid and samples unchanged
reference_time(x, t_ref)       # re-express the same absolute times against another zero point
x .+ reference_time(y, reference_time(x))   # align, then combine
```

`timeshift` is exact up to the rounding of the reference itself (use a `BigFloat`
reference below the Float64 resolution at GPS magnitude) and applies no phase, because the
reference carries the shift. The `reference_time(x, t_ref)` setter keeps absolute sample
times fixed and moves the relative grid by `reference_time(x) - t_ref`; it throws when the
shifted grid is no longer resolvable in floating point, so use it for small adjustments.
A reference of exactly zero is "no reference": consumers that need absolute time (such as
detector projection) must be given it explicitly.

Operands are checked before executing on parent storage: broadcasting (including into a
destination with `.=`), `+`, `-`, binary `map` in either labelled operand order,
series-first n-ary `map`, full-array `copyto!`, and assignment into a series
(`out[:, :] = y`) compare labelled grids. Indexed assignment compares the selected
destination block before writing. Unlabelled array sources remain positional;
offset-based `copyto!` retains upstream behavior. `map` reconstructs from its first
operand, so `map(+, x, DimArray(x))` returns a series while reversing those operands
returns a `DimArray`. Other mixed n-ary `map` calls retain upstream behavior; use
broadcasting to validate labelled operands in arbitrary positions. Use `flatten` around
repeated numerical work to avoid repeated checks. Static matrices combine with `+`/`-` into unlabelled static arrays;
broadcasting them with any DimensionalData array is unsupported upstream.

`frequency_bins(h; fmin, fmax)` returns indices of existing bins inside inclusive bounds,
clipped to the available grid, without rounding bounds onto a new grid. Disjoint bounds
produce an empty range; nonfinite or reversed bounds throw.

Coordinate comparison retains exact fast paths and a few-ulp tolerance: four ulps
of absolute coordinates plus eight ulps of displacement and spacing. Ambiguous
comparisons whose tolerance reaches half a sample/bin are rejected. BigFloat
metadata is available for GPS epochs requiring sub-microsecond precision.
DimensionalData itself compares numeric lookups with a relative `≈`, which would accept
GPS epochs seconds apart; GWSeries replaces that comparison for `𝑡` and `𝑓`
grids through a DimensionalData-internal hook (hence the narrow `DimensionalData` compat
bound), so broadcasting with `strict_broadcast` (the default) applies the tolerance above.

## Physical AbstractFFTs transforms

GWSeries uses the AbstractFFTs API and does not load an FFT backend. Load one
supporting your parent storage (for example FFTW for CPU arrays):

```julia
using AbstractFFTs, FFTW
h = rfft(x)                    # FrequencySeries: dt*rfft(parent(x), 1)
h = rfft(x, 𝑡)           # also 𝑡(), :𝑡, or Val(:𝑡)
z = irfft(h, nsamples(x), 𝑓) # named frequency dimension
z = irfft(h)                   # TimeSeries, original epoch, channels and length
z = irfft(h, nsamples(x))      # explicit length, checked against the recorded one
h = to_frequencydomain(x)      # real samples only
z = to_timedomain(h)
```

GWSeries depends only on the AbstractFFTs interface. If no backend is loaded for the
parent storage, series transforms and plans throw an `ArgumentError` naming the fix
(`using FFTW` for CPU arrays).

Series transforms accept the sample axis as an integer, dimension type or instance,
symbol, or supported `Val` form, including single-element tuple/vector arguments.
Channel, multiple, empty, and unknown dimensions throw before backend execution.
Series transforms act only on dimension one, preserve `start_time`, `reference_time` and channels, and
use physical normalization. Transforms of `parent(x)` retain standard backend
conventions. Real transforms support odd and even lengths; the original length is always required
for an inverse, including inverse plans. An inverse requires `N÷2+1` bins starting at DC.
Complex/two-sided transforms operate on `parent(series)` without series metadata.
No absolute-GPS phase factor is applied. Imaginary DC/even-Nyquist components
follow the backend's real-inverse convention.

```julia
forward = plan_rfft(x)          # SeriesFFTPlan <: AbstractFFTs.Plan, scale dt
h = forward * x                 # FrequencySeries, same grid as rfft(x)
inverse = inv(forward)          # opposite plan, scale n*df
x2 = inverse * h
inverse = plan_irfft(h, n)      # equivalent; n may be left out for a recorded length
mul!(h, forward, x)             # preallocated output, series or raw arrays
grid_metadata(forward)          # output constructor keywords
raw_h = forward * parent(x)
```

`rfft(x)` returns `dt * DFT` and `irfft(h)` returns `n*df * IDFT` (the inverse with its `1/n`
normalisation), so the two are inverses and `to_frequencydomain`/`to_timedomain` apply them.
Prepared transforms use AbstractFFTs plans, physical scaling, and reusable private
scratch storage. Inputs are preserved. Plans are not reentrant; use separate
plans for concurrent tasks. Raw execution accepts prevalidated arrays; wrapped
execution also checks metadata. DimensionalData's own AbstractFFTs methods (`fft`, `plan_fft`, ...)
are rejected for series because they apply an absolute-epoch phase and drop the
grid; `plan_rfft` and `plan_irfft` on a series are the physical plans above. Backend-specific preparation keywords pass to
AbstractFFTs. Unsupported storage never silently moves to the CPU. Type-changing
in-place series FFTs are rejected; use a plan with reusable output storage.

## Fixed windows and compiled work

`PlanckWindow(x; start_width, end_width)` prepares a fixed taper. Both widths are
required, in seconds. Alternatively prepare with `PlanckWindow(; nsamples,
sampling_interval, start_width, end_width)`. Windows ignore epoch/channel labels
and retain the existing continuous Planck transition and floating-point precision.

`apply_window(window, x)` preserves series metadata; `apply_window!` supports
series destinations. Raw array methods remain unchecked and support higher-dimensional
arrays. Prepare windows outside differentiation.

AD acceptance covers fixed metadata and numerical samples, including the
`flatten → raw kernel → reconstruction` boundary. FFT differentiation is outside
this contract. ArrayInterface traits come from DimensionalData's extension and forward to
the parent storage.

## Frequency bands and explicit padding

Supply a uniform frequency range matching the rows, or specify `minimum_frequency`
(default zero) and `frequency_spacing` in Hz. Both forms below store the same grid.

```julia
f = 20.0:0.25:512.0
a = zeros(ComplexF64, length(f))
h = FrequencySeries(a; frequencies = f, start_time = 0, channels = (:H1,))
h2 = FrequencySeries(a; minimum_frequency = 20, frequency_spacing = 0.25,
                     start_time = 0, channels = (:H1,))
minimum_frequency(h), maximum_frequency(h)  # (20.0, 512.0)
full = pad(h; time_samples = 8192)           # DC through 1024 Hz
```

A contiguous band of an FFT retains its original length, including odd lengths.
Inverse transforms and inverse plans reject incomplete spectra. Explicit padding
puts the stored samples back in their original bins and fills missing bins with
zeros. The result gives a band-limited reconstruction.

```julia
spectrum = rfft(x)
band = spectrum[𝑓 = 20 .. 1024]
t_bandlimited = irfft(pad(band))
```

When the length is unknown, supply `time_samples` to `pad`, or pass the length to
`irfft` for a complete spectrum. A recorded length cannot be overridden. Padding
requires the starting frequency to be an integer multiple of the spacing and the
last bin to fit within the requested transform. Other uniform grids are valid for
frequency-domain work.

### Exchanging spectra with GWpy

The [GWpy series attributes](https://gwpy.readthedocs.io/en/stable/concepts/)
map to the following GWSeries conventions.

| GWpy | GWSeries |
|---|---|
| `t0`, `dt`, `sample_rate` | `start_time` (plus `reference_time`; `epoch` is their sum), `sampling_interval`, `sampling_frequency` |
| `f0`, `df`, `frequencies` | `minimum_frequency`, `frequency_spacing`, `frequencies` |
| One `channel` per series | Ordered `channels`, one per column on a shared grid |
| Physical units on quantities | Supply numeric coordinates in seconds and Hz |

When combining GWpy channels, check that their epochs, spacing and coordinates
match before stacking them. Carry the original time length separately for an
inverse. GWpy permits explicit irregular coordinates. Keep those as labelled
`DimArray` data in Julia until they have been resampled onto a uniform grid.

[GWpy 4.0.2's forward transform](https://github.com/gwpy/gwpy/blob/v4.0.2/gwpy/timeseries/timeseries.py#L177-L222)
divides by the FFT length and doubles every bin after DC. For its `TimeSeries.fft()`
output, multiply DC by the FFT period `1/df` (`GWSeries.fft_period`) and every positive frequency
by `1/(2df)` to obtain GWSeries coefficients. This conversion applies to FFT
coefficients only. PSDs and ASDs have their own normalization.
[GWpy's inverse](https://github.com/gwpy/gwpy/blob/v4.0.2/gwpy/frequencyseries/frequencyseries.py#L181-L219)
infers an even length and treats the first stored bin as DC. Restore missing
bins before exchanging a spectrum for inversion.

## Differentiating the Fourier transforms

The allocating `to_frequencydomain(::TimeSeries)` / `rfft(::TimeSeries)` path and
the inverse `to_timedomain(::FrequencySeries)` / `irfft(::FrequencySeries)` path
support sample derivatives with ForwardDiff, or Mooncake together with
ChainRulesCore. Load an FFT backend (for example FFTW) separately. Metadata,
window construction, and transform configuration remain fixed. ForwardDiff
transforms the primal and tangent arrays with the same FFT; the Mooncake extension
reuses AbstractFFTs' ChainRules pullback, including one-sided endpoint weights.
Mooncake's bridge currently supports dense Float32/Float64 sample matrices with
matching spacing precision. Mutable prepared-plan AD is
not covered by this contract. See `just test-integration-series` for validation.

## Local acceptance tests

Physical forward and inverse Fourier gradients are compared with explicit DFTs across odd/even lengths, multiple channels, DC/interior/final bins, cotangents, and prepared-gradient reuse. The unrecorded-spectrum metadata regression also runs here.

From the repository root, run `just test-integration-series`. These `:integration` items are excluded
from default `Pkg.test()` and CI. See the [selection and SNR conventions](../../README.md#development-and-tests).
