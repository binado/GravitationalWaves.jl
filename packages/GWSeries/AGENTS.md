# GWSeries agent guidance

DimensionalData-backed series for uniformly sampled time segments and one-sided spectra.

- `DD.rebuild` is the single gate deciding whether a result stays a series or downgrades to a `DimArray`. Add explicit methods for DD operations that reorder/mix samples (`circshift`, `diff`, `cumsum` across channels) or skip lookup checks (`map`, `copyto!`, series `setindex!`).
- Only define DD/TimeseriesBase methods on grid-constrained aliases (`TimeGridDim`, `SpectralGridDim`, `ChannelDim`) to avoid type piracy. Methods on GWSeries-owned functions (`check_labelled_dimension`) take bare `𝑡`/`𝑓` so plain dims compare with grid dims.
- `times` / `frequencies` must return the wrapped raw `Base` range, never the grid type: Base range arithmetic on custom `AbstractRange`s rebuilds via `range` and can shift coordinates by an ulp.
- Keep all grid fields concrete with no `Nothing`-typed fields nested in dims (hence the `0` sentinel for unrecorded `time_samples` and `0.0` default `reference`): a `Nothing` field inside dims crashed Mooncake rule compilation.
- `duration` intentionally stays TimeseriesBase's `(N - 1) * dt`; do not override it to `N * dt` (`fft_period` is `N * dt`).
- Keep private DimensionalData 0.30 hooks isolated in `src/dd_compat.jl` (`Dimensions._comparedims2` is needed because tuple comparison bypasses public pairwise dispatch; `DD.StandardIndices` and `DD._DimIndicesAmb` handle terminal indexed assignment). Retain the narrow DD compat bound and recheck all adapters on DD upgrades.
- Methods overriding DD's AbstractFFTs extension must mirror its fixed arities; `Vararg` rejection methods are ambiguous with it.
- Never silently transfer unsupported array storage to CPU, and never infer `time_samples` for an inverse transform or incomplete spectrum. Prepared `SeriesFFTPlan`s hold private scratch and are not reentrant; mutable-plan AD is out of scope.
- Write shape-generic code with `Base.tail(size(s))` and `trailing_colons` rather than `size(s, 2)` (series are 1D vectors with channel in `refdims` or 2D matrices).
