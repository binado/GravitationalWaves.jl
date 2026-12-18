# GWSeries agent guidance

GWSeries provides DimensionalData-backed matrices for uniformly sampled time series and uniform one-sided spectra and bands.

- Keep storage in `(sample, channel)` order; `flatten` must return parent storage
  and reconstructible `grid_metadata` keywords without losing metadata precision.
- A series is a matrix, or a univariate vector (`AbstractSeries{T,N,D,A}`, `N` in 1:2).
  A vector keeps only the grid dim; its single channel lives in a concrete `refdims`
  field (`Tuple{ChannelDim}`), never in a hard-coded `DD.refdims`. Matrix series drop any
  refdims passed to `rebuild`. `grid_metadata` of a vector names `channel` (a `Symbol`),
  of a matrix `channels`, so `TimeSeries(flatten(s)...)` keeps the shape. The `channels`
  keyword still stores a vector as one column; only `channel` or a positional name
  gives a univariate series. Write shape-generic code with `Base.tail(size(s))` and
  `trailing_colons`, not `size(s, 2)`.
- Grid metadata lives only in the lookups (`TimeGrid`, `SpectralGrid`,
  `ChannelNames`); series structs hold just `data` and `dims`. `DD.rebuild` on a
  series is the single gate deciding whether a result stays a series: it must
  return a series only for canonical grid dims with unique channels, and a plain
  `DimArray` otherwise. Grid `getindex` methods decide which slices keep a grid
  (contiguous or strided time slices and contiguous frequency bands do).
- Time coordinates are relative: `TimeGrid` and `SpectralGrid` store a relative start
  plus a concrete `reference` field (default `0.0`, never `nothing`: see the Mooncake
  note below). References compare exactly, relative grids with the ulp tolerance.
  `epoch(x)` is an accessor for the absolute start `reference + start`; there is no
  `epoch` constructor keyword. `duration` is TimeseriesBase's `last - first` (no override);
  `fft_period` is `N*dt`, the inverse frequency spacing. Positional
  `(data, range, channel(s))` constructors exist next to the keyword ones, and a guard
  method keeps a grid's reference when it is passed with plain channel names. `timeshift` changes only the
  reference; the `reference_time(x, t_ref)` setter keeps absolute times fixed.
- Dimensions are TimeseriesBase's `𝑡`, `𝑓` and `Var`; GWSeries defines no dim types.
  Only the grid-constrained aliases (`TimeGridDim`, `SpectralGridDim`, `ChannelDim`)
  may carry methods on DD or TimeseriesBase functions, otherwise Aqua flags piracy.
  Methods on GWSeries-owned functions (`check_labelled_dimension`) take the bare
  `𝑡`/`𝑓` so plain dims compare with grid dims.
- Grids wrap the Base range they represent and delegate all values to it.
  `times`/`frequencies` must return that raw range, never the grid type: Base
  range arithmetic on custom `AbstractRange`s rebuilds via `range` and can shift
  coordinates by an ulp, changing downstream kernel results.
- Grid coordinates are any `Real` (epochs may be dual numbers under ForwardDiff).
  Keep grid fields concrete: a `Nothing`-typed field nested in the dims crashed
  Mooncake's rule compilation, hence the zero sentinel for unrecorded lengths.
- Add explicit methods for DD operations that keep dims while reordering or
  mixing samples (`circshift`, `diff`, `cumsum` across channels), and for paths
  that skip lookup-value checks (`map`, `copyto!`, series `setindex!`).
- Keep private DD 0.30 dependencies isolated in `src/dd_compat.jl`:
  `Dimensions._comparedims2` is required because tuple comparison bypasses public
  pairwise dispatch; epoch-shift, predicate, and singleton-broadcast regressions
  guard its tolerance and behavior (including reference-time mismatches between
  grids of unequal length). `DD.StandardIndices` routes terminal assignment
  after selector conversion; `DD._DimIndicesAmb` resolves overlapping selector and
  empty-index-array methods. Mixed labelled assignment and empty-index regressions,
  plus Aqua, cover these aliases. Keep specializations on GWSeries-owned types,
  retain the narrow compatibility bound, and recheck all adapters on DD upgrades.
  Use public `DD.Dimensions.comparedims` for ordinary operand validation.
- Methods overriding DD's AbstractFFTs extension must mirror its fixed arities;
  `Vararg` rejection methods are ambiguous with it. Run Aqua after FFT changes.
- Prepared transforms are `SeriesFFTPlan <: AbstractFFTs.Plan`, built by `plan_rfft(x)` and
  `plan_irfft(h, n)` and applied with `*`, `mul!` and `inv`; there are no `plan_to_*`
  or `transform` functions. `inv` reuses the backend's `inv(p.fft)` and swaps the stored
  metadata and scales (`dt` and `n*df`).
- FrequencySeries may start above DC. Preserve the origin and any recorded
  `time_samples` through contiguous slices. Inverse transforms require all bins
  from DC and a recorded or explicit length. Only `pad` restores missing bins.
- Use AbstractFFTs with a separately loaded backend. Physical transforms act on
  dimension one as `dt * rfft`, with no absolute-epoch phase; preserve epoch and
  channels. Never silently transfer unsupported storage to the CPU.
- Keep metadata, windows, and transform configuration fixed during AD. Preserve
  the raw-array/reconstruction boundary; prepared plans are not reentrant.
  Forward and inverse sample AD (`physical_rfft`, `physical_irfft`) are supported;
  mutable prepared-plan AD is outside the acceptance contract.
- Run `just test-integration-series` for Fourier or AD changes and test downstream
  waveform, interface, detector, and shared-test consumers for wrapper changes.

See the [README](README.md) for slicing, normalization, plan, and AD contracts.
