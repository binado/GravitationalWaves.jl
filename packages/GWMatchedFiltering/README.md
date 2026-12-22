# GWMatchedFiltering

Whitened frequency-domain inner products, SNRs, and fixed-PSD Gaussian log-likelihood ratios on plain arrays. Its only runtime dependency is `LinearAlgebra`.

## Usage

```julia
using GWMatchedFiltering, GWNoise, LinearAlgebra

f = 0:0.25:1024
S = band_psd(TabulatedPSD(:AplusDesign), f; fmin = 20, fmax = 512)
W = whitening_factor(S)
h = ones(ComplexF64, length(f))
data = copy(h)

metric = NoiseMetric(W, step(f))
dot(h, metric, data)                  # complex inner product: 4Δf Σₖ (W aₖ)† (W bₖ)
log_likelihood_ratio(h, data, metric)
```

## Whitening factor

Build `W = L⁻¹` (with `L L† = S` per bin and zero on inactive bins) using `GWNoise.whitening_factor`:

- `(nf, nc)` real (`1 / √S`) for independent channels, or a vector for one channel;
- `(nc, nc, nf)` lower triangular for correlated channels.

`filter_structure(W)` dispatches between `DiagonalFilter()` and `BlockFilter()` inside `whiten` and `whiten!`.

## API

All statistics accept either `(W, df)` or a `NoiseMetric(W, df)`:

- `complex_inner_product(a, b, metric)` (also `dot(a, metric, b)`) and `noise_weighted_inner_product`
- `optimal_snr_squared(h, metric)` and `optimal_snr(h, metric)`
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
