# GWMatchedFiltering agent guidance

Whitened frequency-domain statistics, with kernels on plain arrays.

- Hard dependencies are `LinearAlgebra`, `GWSeries` and `DimensionalData`. Labels stay at the boundary: `metric.W` is a `DimArray`, but kernels only receive `parent(metric.W)` (`_weights`) and plain strains.
- Read the array arguments of every `NoiseMetric` method through `_metric_pair` / `_metric_values`, so that labelled arguments are always checked.
- Compare frequencies with `check_same_frequency_grid`, not `Dimensions.comparedims`: the latter reads every bin when the range types differ, as for a `SpectralGrid` against a plain range. Store plain ranges, not a `SpectralGrid`, whose start time does not apply to stationary noise.
- Keep whitening-structure dispatch solely in `whiten` / `filter_structure`, and derive every statistic from `whitened_contraction` rather than duplicating diagonal/block logic.
- Kernels assume prevalidated inputs with identical shapes (never broadcast a vector against an `(nf, 1)` matrix); keep host checks (`check_template`) separate.
- Keep `W` and `df` fixed for AD and preserve the generic broadcast `whitened_contraction` fallback (avoid `mapreduce` over mixed-activity arrays or BLAS `zdotc` if Enzyme is revisited). Any future host fast path must require **all** of `a`, `b`, and `W` to be host arrays so traced strains with constant `W` still take the generic path.
