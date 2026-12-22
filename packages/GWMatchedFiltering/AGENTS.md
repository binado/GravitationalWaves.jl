# GWMatchedFiltering agent guidance

Whitened frequency-domain statistics on plain arrays.

- Keep `LinearAlgebra` as the sole runtime dependency (no `GWSeries` dependency).
- Keep whitening-structure dispatch solely in `whiten` / `filter_structure`, and derive every statistic from `whitened_contraction` rather than duplicating diagonal/block logic.
- Kernels assume prevalidated inputs with identical shapes (never broadcast a vector against an `(nf, 1)` matrix); keep host checks (`check_template`) separate.
- Keep `W` and `df` fixed for AD and preserve the generic broadcast `whitened_contraction` fallback (avoid `mapreduce` over mixed-activity arrays or BLAS `zdotc` if Enzyme is revisited). Any future host fast path must require **all** of `a`, `b`, and `W` to be host arrays so traced strains with constant `W` still take the generic path.
