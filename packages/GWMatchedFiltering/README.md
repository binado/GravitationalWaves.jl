# GWMatchedFiltering

Whitened frequency-domain inner products, SNRs, and fixed-PSD Gaussian log-likelihood ratios for plain arrays and `GWSeries.FrequencySeries`.

## Usage

```julia
using GWMatchedFiltering, GWNoise, LinearAlgebra

f = 20.0:0.25:512.0
metric = NoiseMetric(InterpolatedPSD(:AplusDesign), f)
h = ones(ComplexF64, length(f))
data = copy(h)

dot(h, metric, data)                  # complex inner product: 4Δf Σₖ (W aₖ)† (W bₖ)
metric(h, data)                       # real noise-weighted inner product: Re⟨h, data⟩
log_likelihood_ratio(h, data, metric)
```

## NoiseMetric and whitening factor

`NoiseMetric` accepts one-sided PSDs `S` (or callable PSDs + frequency range `f`) and precomputes the whitening factor `W = L⁻¹` (`L L† = S`, zero on inactive bins):

- `NoiseMetric(S, df; frequencies = nothing, channels = nothing)` for `(nf,)` / `(nf, nc)` real PSDs or `(nc, nc, nf)` Hermitian correlated PSDs;
- `NoiseMetric((S_h1, S_l1), df)`, `NoiseMetric((; H1 = psd_h1, L1 = psd_l1), f)`, or `NoiseMetric(S::FrequencySeries)` for multi-detector networks (`NamedTuple` keys name the channels; callable PSDs and `FrequencySeries` also label the frequencies);
- `NoiseMetric(noise)`, `NoiseMetric((noise1, noise2))`, or `NoiseMetric((; H1 = n_h1, L1 = n_l1))` (when `GWNoise` is loaded) to build `W` from the factors cached in `GaussianNoise` models, with `frequencies = f` to label the bins;
- `NoiseMetric(; W, df, frequencies = nothing, channels = nothing)` to wrap a precomputed whitening factor `W` by reference. A `W` passed positionally is read as a PSD without an error.

For independent channels, `metric[i]` or `metric[:H1]` returns a metric for `(nf,)` data, and `metric[is]` or `metric[(:H1, :L1)]` one for `(nf, length(is))` data. Correlated metrics cannot be sliced.

`metric.W` is a `DimArray` holding those labels; read them with `GWSeries.frequencies(metric)` and `GWSeries.channels(metric)`, and get the plain array with `parent(metric.W)`. Every `FrequencySeries` argument is checked against the labels that exist, so a strain on a different band or with swapped detectors throws. Two series must also share one grid, epoch, and channel order. Without `frequencies`, only the bin count and spacing are compared. The rule is that labels are checked and plain arrays are trusted. A plain array is matched by position, also next to a `FrequencySeries`, where only its size is compared (as in `series .- array`). Its channel order, frequencies, and start time are up to you. The kernels always run on plain arrays.

`filter_structure(W)` dispatches between `DiagonalFilter()` and `BlockFilter()` inside `whiten` and `whiten!`.

## API

All statistics accept either a `NoiseMetric` or raw `(W, df)`:

- `dot(a, metric, b)` (complex), `inner(a, b, metric)` (real part), and `metric(a, b)` (real part, with shape checks)
- `optimal_snr²(h, metric)` and `optimal_snr(h, metric)`
- `matched_filter_snr(template, data, metric)` — call `check_template(template, metric)` on the host first
- `residual_squared(data, template, metric)`, `likelihood_statistics`, and `log_likelihood_ratio`
- `whiten(d, metric)` and `whiten!(out, d, metric)`

Kernels assume prevalidated arrays with identical shapes.

## Differentiation and tests

ForwardDiff and Mooncake are verified with `W` and `df` held fixed. Run tests from the repository root:

```sh
just test-pkg GWMatchedFiltering
just test-integration-inference
just benchmark-inference
```

## License

MIT; see [LICENSE](LICENSE).
