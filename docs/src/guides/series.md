# Series and FFTs

`GWSeries` provides `TimeSeries` and `FrequencySeries` arrays built on `TimeseriesBase.jl`
and `DimensionalData.jl`. Rows are samples or frequency bins (`𝑡` or `𝑓`); columns are
ordered channels (`Var`).

## Constructors and metadata

```@example series
using GWSeries

x = TimeSeries(randn(8192, 2); reference_time = 1126259460, start_time = 0.125,
    sampling_frequency = 4096, channels = (:H1, :L1))
array, meta = flatten(x)
y = TimeSeries(2 .* array; meta...)
(; size = size(y), meta_keys = keys(meta), ref = reference_time(y), epoch = epoch(y))
```

Positional constructors mirror TimeseriesBase's `(data, range, channel(s))` form. A
`Symbol` channel gives a univariate vector series (`grid_metadata` reports `channel`); a
tuple or vector of names gives matrix storage (`channels`):

```@example series
t = range(0.0; step = 1 / 4096, length = 8192)
u = TimeSeries(randn(8192), t, :H1)
h0 = FrequencySeries(zeros(ComplexF64, 5), 0.0:0.5:2.0, :H1; time_samples = 8)
(; univariate = size(u), spectrum = size(h0), fft_period = GWSeries.fft_period(u))
```

`duration(x)` matches TimeseriesBase's span `(N - 1) * dt`; the FFT period `N * dt` is
`GWSeries.fft_period(x)`.

## Relative and reference times

Sample times are stored *relative* to a `reference_time` (default `0`) so large GPS offsets
never enter grid arithmetic. References compare exactly; relative coordinates allow a
few-ulp tolerance.

- `timeshift(x, Δt)` shifts the signal later (`reference += Δt`, grid and samples unchanged).
- `reference_time(x, t_ref)` keeps absolute sample times fixed and rebases the relative grid.

## Selection and operations

| Operation | Result |
|---|---|
| Same-grid `+`, `-`, scalar `*`/`/`, broadcasting, `map`, `copy`, `similar`, `cumsum(; dims=1)`, contiguous/strided time slices, contiguous frequency bands, channel selection | Series |
| `reverse`, `circshift`, `diff`, strided frequency slices, reductions, `x * A`, `permutedims`, repeated channels, `cumsum(; dims=2)` | `DimArray` |
| Grid, reference-time, or channel-order mismatch | Throws |

## Physical FFTs, bands, and windows

Load an `AbstractFFTs` backend such as `FFTW`. `rfft(x)` computes `dt * rfft(parent(x), 1)`
and `irfft(h)` computes the matching physical inverse:

```@example series
using FFTW

h = rfft(x)
forward = plan_rfft(x)
hp = forward * x
x_rec = inv(forward) * hp

band = h[𝑓 = 20 .. 1024]
t_band = irfft(pad(band))

w = PlanckWindow(x; start_width = 0.2, end_width = 0.2)
tapered = apply_window(w, x)
(; band_bins = size(band, 1), recovered = size(t_band), tapered_size = size(tapered))
```

Prepared `SeriesFFTPlan`s hold private scratch and are not reentrant. Inverse transforms
require a complete spectrum from DC with a recorded or explicit `time_samples`; use `pad`
to restore missing bins on a frequency band.

## Interoperability

- **TimeseriesTools** (optional, with `DSP` for filtering): `samplingrate`, `nyquist`, `bandpass`, `powerspectrum`, and `freqs` work directly on series. `TT.Timeseries(x)` shares storage as a plain relative-time array.
- **Makie** (optional): `lines(x)` plots all channels; complex spectra require `representation = :magnitude | :phase | :real | :imaginary`. Qualify `GWSeries.TimeSeries` when Makie is loaded.
- **GWpy**:

| GWpy | GWSeries |
|---|---|
| `t0`, `dt`, `sample_rate` | `start_time` (+ `reference_time`), `sampling_interval`, `sampling_frequency` |
| `f0`, `df`, `frequencies` | `minimum_frequency`, `frequency_spacing`, `frequencies` |
| One `channel` per series | Ordered `channels` on a shared grid |

Multiply GWpy 4.0.2 `TimeSeries.fft()` DC by `1/df` (`GWSeries.fft_period`) and positive
frequencies by `1/(2df)` to match GWSeries coefficients.
