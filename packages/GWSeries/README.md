# GWSeries

MIT-licensed `TimeSeries` and `FrequencySeries` arrays for uniformly sampled time segments and one-sided spectra, built on [TimeseriesBase.jl](https://github.com/brendanjohnharris/TimeseriesBase.jl) and [DimensionalData.jl](https://github.com/rafaqz/DimensionalData.jl). Rows are samples or frequency bins (`𝑡` or `𝑓`); columns are ordered channels (`Var`).

## Usage

```julia
using GWSeries

x = TimeSeries(randn(8192, 2); reference_time = 1126259460, start_time = 0.125,
    sampling_frequency = 4096, channels = (:H1, :L1))
array, meta = flatten(x)
y = TimeSeries(2 .* array; meta...)
times(y)               # raw Base range relative to reference_time(y)
grid_metadata(y)       # constructor keywords for reconstruction
```

Positional constructors mirror TimeseriesBase's `(data, range, channel(s))` form:

```julia
t = range(0.0; step = 1 / 4096, length = 8192)
TimeSeries(randn(8192), t, :H1)                         # univariate vector series
TimeSeries(randn(8192, 2), t, (:H1, :L1); reference_time = 1126259460)
FrequencySeries(zeros(ComplexF64, 5), 0.0:0.5:2.0, :H1; time_samples = 8)
```

A `Symbol` channel creates a univariate vector series (`grid_metadata` reports `channel`); a tuple or vector of names creates matrix storage (`channels`). Qualified grid checks are `GWSeries.check_same_grid`, `check_same_frequency_grid`, `check_data`, `check_compatible`, and `check_fourier_domain`. For changes since 0.2, see [CHANGELOG.md](CHANGELOG.md).

## Array operations and selection

Series are `AbstractDimArray`s. Operations that preserve a valid uniform grid return a series; others downgrade cleanly to a `DimArray`.

| Operation | Result |
|---|---|
| Same-grid `+`, `-`, scalar `*`/`/`, broadcasting, `map`, `copy`, `similar`, `cumsum(; dims=1)`, contiguous/strided time slices, contiguous frequency bands, channel selection | Series |
| `reverse`, `circshift`, `diff`, strided frequency slices, reductions, `x * A`, `permutedims`, repeated channels, `cumsum(; dims=2)` | `DimArray` |
| Grid, reference-time, or channel-order mismatch | Throws |

```julia
x[Var = At(:H1)]               # univariate TimeSeries
x[Var = At([:L1, :H1])]        # reordered channels
x[𝑡 = t0 .. t0 + 1]            # closed interval relative to reference_time(x)
x[1:2:end, :]                  # doubled sampling interval
h[𝑓 = 20 .. 1024]              # FrequencySeries keeping epoch and time_samples
```

`At`, `Near`, and `..` are re-exported. `crop(x; start, stop)` and `pad(x; before, after)` trim or zero-pad time segments; `frequency_bins(h; fmin, fmax)` returns indices of existing bins inside inclusive bounds.

## Relative and reference times

Sample times are stored *relative* to a `reference_time` (default `0`) so large GPS offsets never enter grid arithmetic. The absolute start time is `epoch(x) = reference_time(x) + start_time(x)` (`epoch` is an accessor only). `duration(x)` matches TimeseriesBase's `(N - 1) * dt`; the FFT period `N * dt` is `GWSeries.fft_period(x)`.

```julia
timeshift(x, Δt)                           # shift signal later (reference += Δt)
reference_time(x, t_ref)                   # keep absolute times, rebase relative grid
x .+ reference_time(y, reference_time(x))  # align references before combining
```

References compare exactly; relative coordinates allow a few-ulp tolerance.

## Physical FFTs and plans

GWSeries uses the `AbstractFFTs` API without bundling a backend. Load one (such as `FFTW`) for physical normalization `dt * rfft(parent(x), 1)`:

```julia
using AbstractFFTs, FFTW

h = rfft(x)                      # or to_frequencydomain(x)
z = irfft(h)                     # or to_timedomain(h); recovers original length

forward = plan_rfft(x)           # SeriesFFTPlan, scale dt
h = forward * x
inverse = inv(forward)           # scale n * df
mul!(h, forward, x)              # preallocated output
```

Prepared plans hold private scratch and are not reentrant. Inverse transforms require a complete spectrum from DC with a recorded or explicit `time_samples`. For a band starting above DC, restore missing bins first with `pad`:

```julia
band = rfft(x)[𝑓 = 20 .. 1024]
t_bandlimited = irfft(pad(band))
```

## Windows

```julia
w = PlanckWindow(x; start_width = 0.2, end_width = 0.2)
tapered = apply_window(w, x)     # or apply_window!(out, w, x)
```

Prepare windows outside differentiation.

## Interoperability

- **TimeseriesTools** (optional, with `DSP` for filtering): `TT.samplingrate(x)`, `TT.nyquist(x)`, `TT.bandpass(x, [20.0, 500.0])`, `TT.powerspectrum(x)`, and `TT.freqs(h)` work directly on series. Use `TT.Timeseries(x)` to share storage as a plain relative-time array.
- **Makie** (optional): `lines(x)` plots all channels; complex spectra require `representation = :magnitude | :phase | :real | :imaginary`. Qualify `GWSeries.TimeSeries` when Makie is loaded.
- **GWpy**: `t0`/`dt`/`sample_rate` map to `start_time` (+ `reference_time`)/`sampling_interval`/`sampling_frequency`, and `f0`/`df`/`frequencies` to `minimum_frequency`/`frequency_spacing`/`frequencies`. Multiply GWpy 4.0.2 `TimeSeries.fft()` DC by `1/df` and positive bins by `1/(2df)` to match GWSeries normalization.

## Differentiation and tests

Allocating `rfft` / `to_frequencydomain` and `irfft` / `to_timedomain` support sample derivatives with ForwardDiff, and with Mooncake (via `ChainRulesCore`) for dense `Float32`/`Float64` matrices. Metadata, windows, and mutable prepared plans are fixed/outside AD.

From the repository root:

```sh
just test-pkg GWSeries
just test-integration-series
```

## License

MIT; see [LICENSE](LICENSE).
