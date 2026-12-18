const TimeDims = Tuple{TimeGridDim, ChannelDim}
const FrequencyDims = Tuple{SpectralGridDim, ChannelDim}
# Univariate series keep the grid dimension only; their channel lives in the refdims.
const TimeDims1 = Tuple{TimeGridDim}
const FrequencyDims1 = Tuple{SpectralGridDim}
const ChannelRefDims = Union{Tuple{}, Tuple{ChannelDim}}

function check_dims(a::AbstractMatrix, grid, names::ChannelNames)
    Base.require_one_based_indexing(a)
    size(a) == (length(grid), length(names)) ||
        throw(DimensionMismatch(
            "storage size $(size(a)) does not match the grid and channels",
        ))
    allunique(names) || throw(ArgumentError("channel names must be unique"))
    return nothing
end
function check_dims(a::AbstractVector, grid, ::ChannelNames{1})
    Base.require_one_based_indexing(a)
    size(a) == (length(grid),) ||
        throw(DimensionMismatch("storage size $(size(a)) does not match the grid"))
    return nothing
end

"""
    TimeSeries(array; start_time = 0, reference_time = 0, channels, sampling_interval | sampling_frequency)
    TimeSeries(vector; channel, start_time = 0, reference_time = 0, sampling_interval | sampling_frequency)
    TimeSeries(array, t::AbstractRange, channel::Symbol | channels; reference_time = 0)
    TimeSeries(vector, grid::TimeGrid, channel::Symbol)
    TimeSeries(matrix, grid::TimeGrid, channels::ChannelNames)

Rows are time samples on the [`𝑡`](@ref) grid and columns are ordered
[`Var`](@ref) channels. A *univariate* series is a vector with the single `channel`
(a `Symbol`) kept in the reference dimensions, as for a column slice `s[Var = At(:H1)]`;
it arises only from the `channel` keyword or a positional channel name, whereas a vector
passed with `channels` is stored as a one-column matrix. Sample times are stored relative to `reference_time`, so the first
sample sits at `start_time` and at absolute time `reference_time + start_time`. Supply
exactly one of `sampling_interval` and `sampling_frequency`. The grid is immutable; only
the samples can change.

The positional range form takes `start_time = first(t)` and `sampling_interval = step(t)`, so
the range needs at least two samples; a `Symbol` makes a univariate series and a tuple or
vector of names a matrix series, also when the range is a [`TimeGrid`](@ref). The
absolute start is [`epoch`](@ref) `= reference_time + start_time`.
"""
struct TimeSeries{
    T,
    N,
    A <: AbstractVecOrMat{T},
    D <: Union{TimeDims, TimeDims1},
    R <: ChannelRefDims,
} <:
    AbstractSeries{T, N, D, A}
    data::A
    dims::D
    refdims::R
    function TimeSeries(a::AbstractMatrix{T}, d::TimeDims, ::Validated) where {T}
        return new{T, 2, typeof(a), typeof(d), Tuple{}}(a, d, ())
    end
    function TimeSeries(
        a::AbstractVector{T},
        d::TimeDims1,
        r::Tuple{ChannelDim},
        ::Validated,
    ) where {T}
        return new{T, 1, typeof(a), typeof(d), typeof(r)}(a, d, r)
    end
end

"""
    FrequencySeries(array; start_time = 0, reference_time = 0, frequency_spacing, channels, minimum_frequency = 0, time_samples = nothing)
    FrequencySeries(array; start_time = 0, reference_time = 0, frequencies, channels, time_samples = nothing)
    FrequencySeries(vector; channel, ...)
    FrequencySeries(array, f::AbstractRange, channel::Symbol | channels; reference_time = 0, start_time = 0, time_samples = nothing)

A vector with the `channel` keyword is a univariate spectrum, as for [`TimeSeries`](@ref).

Uniform one-sided spectrum or band with ordered channels in columns.
Provide a uniform range `frequencies` matching the rows, or specify the first bin
`minimum_frequency` and spacing `frequency_spacing` in Hz. The original time
length is recorded in `time_samples` when the spectrum comes from a real FFT (it fixes
the even/odd ambiguity of the inverse) and is `nothing` otherwise, in which case inverse
transforms need an explicit length.

The phases refer to the time `start_time` relative to `reference_time` (the start of the
transformed time series).
"""
struct FrequencySeries{
    T,
    N,
    A <: AbstractVecOrMat{T},
    D <: Union{FrequencyDims, FrequencyDims1},
    R <: ChannelRefDims,
} <:
    AbstractSeries{T, N, D, A}
    data::A
    dims::D
    refdims::R
    function FrequencySeries(a::AbstractMatrix{T}, d::FrequencyDims, ::Validated) where {T}
        return new{T, 2, typeof(a), typeof(d), Tuple{}}(a, d, ())
    end
    function FrequencySeries(
        a::AbstractVector{T},
        d::FrequencyDims1,
        r::Tuple{ChannelDim},
        ::Validated,
    ) where {T}
        return new{T, 1, typeof(a), typeof(d), typeof(r)}(a, d, r)
    end
end

function TimeSeries(a::AbstractMatrix, grid::TimeGrid, names::ChannelNames)
    check_dims(a, grid, names)
    d = DD.format((𝑡(grid_lookup(grid)), Var(channel_lookup(names))), a)
    return TimeSeries(a, d, Validated())
end

function TimeSeries(a::AbstractVector, grid::TimeGrid, names::ChannelNames{1})
    check_dims(a, grid, names)
    d = DD.format((𝑡(grid_lookup(grid)),), a)
    return TimeSeries(a, d, (Var(channel_lookup(names)),), Validated())
end
TimeSeries(a::AbstractArray, grid::TimeGrid, name::Symbol) = TimeSeries(
    a,
    grid,
    ChannelNames((name,)),
)

# Metadata of a univariate series names its `channel`; a matrix series lists `channels`.
TimeSeries(a::AbstractMatrix, m::NamedTuple, ::Validated) = TimeSeries(
    a,
    TimeGrid(m.start_time, m.sampling_interval, size(a, 1); reference = m.reference_time),
    ChannelNames(m.channels),
)
TimeSeries(a::AbstractVector, m::NamedTuple, ::Validated) = TimeSeries(
    a,
    TimeGrid(m.start_time, m.sampling_interval, size(a, 1); reference = m.reference_time),
    m.channel,
)
function FrequencySeries(a::AbstractMatrix, grid::SpectralGrid, names::ChannelNames)
    check_dims(a, grid, names)
    d = DD.format((𝑓(grid_lookup(grid)), Var(channel_lookup(names))), a)
    return FrequencySeries(a, d, Validated())
end
function FrequencySeries(a::AbstractVector, grid::SpectralGrid, names::ChannelNames{1})
    check_dims(a, grid, names)
    d = DD.format((𝑓(grid_lookup(grid)),), a)
    return FrequencySeries(a, d, (Var(channel_lookup(names)),), Validated())
end
FrequencySeries(a::AbstractArray, grid::SpectralGrid, name::Symbol) = FrequencySeries(
    a,
    grid,
    ChannelNames((name,)),
)

spectral_grid(a, m) = SpectralGrid(
    m.frequency_spacing,
    size(a, 1),
    m.start_time,
    m.time_samples;
    minimum_frequency = m.minimum_frequency,
    reference = m.reference_time,
)
FrequencySeries(a::AbstractMatrix, m::NamedTuple, ::Validated) = FrequencySeries(
    a,
    spectral_grid(a, m),
    ChannelNames(m.channels),
)
FrequencySeries(a::AbstractVector, m::NamedTuple, ::Validated) = FrequencySeries(
    a,
    spectral_grid(a, m),
    m.channel,
)

# Grids are ranges too; a grid with plain channel names must keep its reference. As for the
# range forms below, a tuple or vector of names always gives a matrix series.
TimeSeries(a::AbstractArray, grid::TimeGrid, names) = TimeSeries(
    matrix_storage(a),
    grid,
    ChannelNames(channel_order(names)),
)
FrequencySeries(a::AbstractArray, grid::SpectralGrid, names) = FrequencySeries(
    matrix_storage(a),
    grid,
    ChannelNames(channel_order(names)),
)
# `ChannelNames` is a vector of names too, so it would match the methods above and recurse
# forever; reaching these means no method above fits the storage and the channels.
TimeSeries(a::AbstractArray, ::TimeGrid, names::ChannelNames) = throw(
    storage_channels_mismatch(a, names),
)
FrequencySeries(a::AbstractArray, ::SpectralGrid, names::ChannelNames) = throw(
    storage_channels_mismatch(a, names),
)
storage_channels_mismatch(a, names) = DimensionMismatch(
    "storage of size $(size(a)) cannot hold the $(length(names)) channel(s) $(Tuple(names)); use a vector for one channel and a matrix with one column per channel",
)

function check_range_length(a, r, spacing = "sampling_interval")
    length(r) == size(a, 1) ||
        throw(DimensionMismatch(
            "range length $(length(r)) does not match the number of rows $(size(a, 1))",
        ))
    length(r) >= 2 ||
        throw(ArgumentError(
            "a range of $(length(r)) sample(s) has no spacing; use the keyword form with `$spacing`",
        ))
    return nothing
end
function TimeSeries(
    a::AbstractArray,
    t::AbstractRange,
    channel::Symbol;
    reference_time = 0.0,
)
    check_range_length(a, t)
    return TimeSeries(
        a;
        channel,
        start_time = first(t),
        sampling_interval = step(t),
        reference_time,
    )
end
function TimeSeries(a::AbstractArray, t::AbstractRange, channels; reference_time = 0.0)
    check_range_length(a, t)
    return TimeSeries(
        a;
        channels,
        start_time = first(t),
        sampling_interval = step(t),
        reference_time,
    )
end
function FrequencySeries(a::AbstractArray, f::AbstractRange, channel::Symbol; kwargs...)
    check_range_length(a, f, "frequency_spacing")
    return FrequencySeries(a; channel, frequencies = f, kwargs...)
end
function FrequencySeries(a::AbstractArray, f::AbstractRange, channels; kwargs...)
    check_range_length(a, f, "frequency_spacing")
    return FrequencySeries(a; channels, frequencies = f, kwargs...)
end
"""Rebuild a series of the same kind from storage and validated [`grid_metadata`](@ref)."""
reconstruct(::TimeSeries, a, m) = TimeSeries(a, m, Validated())
reconstruct(::FrequencySeries, a, m) = FrequencySeries(a, m, Validated())

matrix_storage(a::AbstractMatrix{<:Number}) = a
matrix_storage(a::AbstractVector{<:Number}) = reshape(a, :, 1)
matrix_storage(a) = throw(ArgumentError("samples must be a numeric vector or matrix"))
vector_storage(a::AbstractVector{<:Number}) = a
vector_storage(a) = throw(ArgumentError(
    "a univariate series (`channel` keyword) needs a numeric vector; use `channels` for matrices",
))

"""
Resolve the `channel` (univariate) and `channels` keywords into `(storage, channels)`: a
single `channel` keeps a vector as is, `channels` stores vectors as one column.
"""
function series_storage(a, channel, channels)
    (channel === nothing) != (channels === nothing) ||
        throw(ArgumentError("supply exactly one of channel and channels"))
    channel === nothing && return matrix_storage(a), channels
    return vector_storage(a), (channel,)
end
# Univariate metadata names its single `channel`, which is what `reconstruct` expects.
univariate_metadata(m::NamedTuple, ::AbstractMatrix) = m
function univariate_metadata(m::NamedTuple, ::AbstractVector)
    rest = Base.structdiff(m, (; channels = nothing))
    return (; rest..., channel = only(m.channels))
end

"""Validate `(start_time, reference_time)` in the metadata precision."""
function start_and_reference(start_time, reference_time)
    ref = metadata_value(reference_time)
    isfinite(ref) || throw(ArgumentError("reference time must be finite"))
    t0 = metadata_value(start_time)
    isfinite(t0) || throw(ArgumentError("start time must be finite"))
    return t0, ref
end

"""Validated `(start_time, reference_time, sampling_interval, channels)` keywords; exactly one of `sampling_interval` and `sampling_frequency` is required."""
function time_metadata(;
    start_time::Real = 0.0,
    reference_time::Real = 0.0,
    channels,
    sampling_interval = nothing,
    sampling_frequency = nothing,
)
    (sampling_interval === nothing) != (sampling_frequency === nothing) ||
        throw(ArgumentError(
            "supply exactly one of sampling_interval and sampling_frequency",
        ))
    t0, ref = start_and_reference(start_time, reference_time)
    spacing = if sampling_interval === nothing
        fs = metadata_value(sampling_frequency)
        isfinite(fs) && fs > 0 ||
            throw(ArgumentError("sampling frequency must be finite and positive"))
        inv(fs)
    else
        metadata_value(sampling_interval)
    end
    isfinite(spacing) && spacing > 0 ||
        throw(ArgumentError("sampling interval must be finite and positive"))
    return (;
        start_time = t0,
        reference_time = ref,
        sampling_interval = spacing,
        channels = channel_order(channels),
    )
end

# The absolute `epoch` keyword of GWSeries 0.2 would otherwise fail inside the metadata helpers.
function check_keywords(kwargs)
    haskey(kwargs, :epoch) &&
        throw(ArgumentError(
            "the `epoch` keyword was removed in GWSeries 0.3; use `start_time` and `reference_time` (see the migration guide in the GWSeries README)",
        ))
    return nothing
end

function TimeSeries(a; channel = nothing, channels = nothing, kwargs...)
    check_keywords(kwargs)
    data, names = series_storage(a, channel, channels)
    m = time_metadata(; kwargs..., channels = names)
    check_storage(data, m.channels)
    isfinite(m.start_time + max(size(data, 1) - 1, 0) * m.sampling_interval) ||
        throw(ArgumentError("sample coordinates must be finite"))
    return TimeSeries(data, univariate_metadata(m, data), Validated())
end

"""Validated `(start_time, reference_time, frequency_spacing, minimum_frequency, channels, time_samples)` keywords for a [`FrequencySeries`](@ref)."""
function frequency_metadata(;
    start_time::Real = 0.0,
    reference_time::Real = 0.0,
    channels,
    frequency_spacing::Real,
    minimum_frequency::Real = 0,
    time_samples::Union{Nothing, Integer} = nothing,
)
    f0 = metadata_value(minimum_frequency)
    t0, ref = start_and_reference(start_time, reference_time)
    df = metadata_value(frequency_spacing)
    check_spectral_metadata(f0, df, t0, time_samples, ref)
    return (;
        start_time = t0,
        reference_time = ref,
        frequency_spacing = df,
        minimum_frequency = f0,
        channels = channel_order(channels),
        time_samples = time_samples === nothing ? nothing : Int(time_samples),
    )
end

function FrequencySeries(
    a;
    frequencies::Union{Nothing, AbstractRange} = nothing,
    channel = nothing,
    channels = nothing,
    kwargs...,
)
    check_keywords(kwargs)
    data, names = series_storage(a, channel, channels)
    m = if frequencies === nothing
        frequency_metadata(; kwargs..., channels = names)
    else
        length(frequencies) == size(data, 1) ||
            throw(DimensionMismatch("frequency range must match the number of rows"))
        (haskey(kwargs, :frequency_spacing) || haskey(kwargs, :minimum_frequency)) &&
            throw(ArgumentError("supply frequencies or the origin and spacing separately"))
        frequency_metadata(;
            minimum_frequency = first(frequencies),
            frequency_spacing = step(frequencies),
            kwargs...,
            channels = names,
        )
    end
    check_storage(data, m.channels)
    return FrequencySeries(data, univariate_metadata(m, data), Validated())
end

function check_storage(a, names)
    Base.require_one_based_indexing(a)
    length(names) == size(a, 2) ||
        throw(DimensionMismatch("channel count does not match storage"))
    return nothing
end

# DimensionalData interface. Series carry no name or DD metadata; only a univariate
# series keeps refdims, namely its channel.
DD.name(::AbstractSeries) = NoName()
DD.metadata(::AbstractSeries) = NoMetadata()

# Every DD result path (broadcast, similar, slicing, reductions, products) rebuilds from the
# source array, so this one method decides whether a result is still a series.
DD.rebuild(::AbstractSeries, data, dims::Tuple, refdims, name, metadata) = rebuild_series(
    data,
    dims,
    refdims,
    name,
    metadata,
)
DD.rebuild(
    A::AbstractSeries;
    data = parent(A),
    dims = DD.dims(A),
    refdims = DD.refdims(A),
    name = NoName(),
    metadata = NoMetadata(),
    kw...,
) = rebuild_series(data, dims, refdims, name, metadata)
function canonical_dims(d::Union{TimeDims, TimeDims1, FrequencyDims, FrequencyDims1})
    l = lookup(first(d))
    return DD.order(l) isa ForwardOrdered &&
        DD.span(l) isa Regular &&
        isequal(step(DD.span(l)), step(parent(l))) &&
        DD.sampling(l) isa Points &&
        (length(d) == 1 || allunique(parent(lookup(last(d)))))
end
canonical_dims(d) = false
# Matrix series carry no refdims (any supplied ones are dropped); a vector series needs its channel there.
valid_series(::AbstractMatrix, ::Union{TimeDims, FrequencyDims}, refdims) = true
valid_series(
    ::AbstractVector,
    ::Union{TimeDims1, FrequencyDims1},
    refdims::Tuple{ChannelDim},
) = length(only(refdims)) == 1
valid_series(data, dims, refdims) = false
series_from_dims(data::AbstractMatrix, dims::TimeDims, refdims) = TimeSeries(
    data,
    dims,
    Validated(),
)
series_from_dims(data::AbstractMatrix, dims::FrequencyDims, refdims) = FrequencySeries(
    data,
    dims,
    Validated(),
)
series_from_dims(data::AbstractVector, dims::TimeDims1, refdims) = TimeSeries(
    data,
    dims,
    refdims,
    Validated(),
)
series_from_dims(data::AbstractVector, dims::FrequencyDims1, refdims) = FrequencySeries(
    data,
    dims,
    refdims,
    Validated(),
)

function rebuild_series(data, dims, refdims, name, metadata)
    # Validate shape/axes without reformatting or replacing supplied lookup properties.
    axes(data) == map(first, map(axes, dims)) ||
        throw(DimensionMismatch("storage axes do not match dimension axes"))
    if canonical_dims(dims) && valid_series(data, dims, refdims)
        Base.require_one_based_indexing(data)
        return series_from_dims(data, dims, refdims)
    end
    return DimArray(data, dims, refdims, name, metadata)
end

"""Drop the series guarantees, keeping samples and labels."""
dimarray(s::AbstractSeries) = DimArray(parent(s), dims(s))
# DimensionalData keeps the source dims for these, which would mislabel reordered samples.
for S in (:Real, :(Tuple{Vararg{Integer}}), :Any)
    @eval Base.circshift(s::AbstractSeries, shifts::$S) = DimArray(
        circshift(parent(s), shifts),
        dims(s),
    )
end
Base.diff(s::AbstractSeries; dims) = dimarray(invoke(
    diff,
    Tuple{AbstractDimArray},
    s;
    dims,
))
# Accumulating across channels mixes them; only accumulation along samples stays a series.
function Base.cumsum(s::AbstractSeries; dims)
    out = invoke(cumsum, Tuple{AbstractDimArray}, s; dims)
    return dimnum(s, dims) == 1 ? out : dimarray(out)
end
# Public comparisons check labels and lookup properties; owned grids add strict epochs
# and recorded spectral lengths (including for a DimArray retaining series dimensions).
function check_labelled_operands(a::AbstractDimArray, bs::AbstractDimArray...)
    for b in bs
        a isa AbstractSeries && b isa AbstractSeries && check_same_grid(a, b)
        Dimensions.comparedims(a, b; val = true)
        for (da, db) in zip(dims(a), dims(b))
            check_labelled_dimension(da, db)
        end
    end
    return nothing
end
check_labelled_dimension(a, b) = nothing
check_labelled_dimension(a::𝑡, b::𝑡) = check_labelled_coordinates(
    a,
    b,
    "epochs",
    EPOCH_HINT,
)
check_labelled_dimension(a::𝑓, b::𝑓) = check_labelled_coordinates(a, b, "origins", "")
function check_labelled_coordinates(a, b, origin, hint)
    ga, gb = parent(lookup(a)), parent(lookup(b))
    if comparable_grids(ga, gb)
        check_grid(ga, gb)
    elseif ga isa AbstractRange{<:Real} && gb isa AbstractRange{<:Real}
        check_range(ga, gb, origin, hint)
    elseif ga isa Union{TimeGrid, SpectralGrid} && gb isa AbstractVector{<:Real}
        check_labelled_values(ga, gb, origin, hint)
    elseif gb isa Union{TimeGrid, SpectralGrid} && ga isa AbstractVector{<:Real}
        check_labelled_values(gb, ga, origin, hint)
    end
    return nothing
end
function check_labelled_values(grid, values, origin, hint)
    length(grid) == length(values) || throw(DimensionMismatch("grid sample counts differ"))
    for (a, b) in zip(grid, values)
        check_coordinate(a, b, step(grid), origin, hint)
    end
    return nothing
end

function checked_map(f, a, bs...)
    check_labelled_operands(a, bs...)
    return invoke(map, Tuple{Any, AbstractDimArray, Vararg{AbstractDimArray}}, f, a, bs...)
end
Base.map(f, a::AbstractSeries, bs::AbstractDimArray...) = checked_map(f, a, bs...)
Base.map(f, a::AbstractDimArray, b::AbstractSeries) = checked_map(f, a, b)
Base.map(f, a::AbstractSeries, b::AbstractSeries) = checked_map(f, a, b)

function Base.copyto!(destination::AbstractSeries, source::AbstractDimArray)
    check_labelled_operands(destination, source)
    copyto!(parent(destination), parent(source))
    return destination
end

"""Canonical constructor keywords, independent of sample storage and precision."""
grid_metadata(s::TimeSeries) = (;
    start_time = start_time(s),
    reference_time = reference_time(s),
    sampling_interval = sampling_interval(s),
    channel_metadata(s)...,
)
grid_metadata(s::FrequencySeries) = (;
    start_time = start_time(s),
    reference_time = reference_time(s),
    frequency_spacing = frequency_spacing(s),
    minimum_frequency = minimum_frequency(s),
    channel_metadata(s)...,
    time_samples = time_samples(s),
)
"""Return parent storage and constructor keywords without copying samples."""
flatten(s::AbstractSeries) = (parent(s), grid_metadata(s))

# The grids stay inside the lookups; public accessors return their raw Base ranges, so code
# consuming coordinates gets exactly the range arithmetic it had before DimensionalData.
grid(s::AbstractSeries) = parent(lookup(s, 1))
"""Sample times relative to [`reference_time`](@ref), as a Base range (`parent` of the [`TimeGrid`](@ref) lookup)."""
times(s::TimeSeries) = parent(grid(s))
"""Bin frequencies as a Base range (`parent` of the [`SpectralGrid`](@ref) lookup)."""
frequencies(s::FrequencySeries) = parent(grid(s))
coordinates(s::TimeSeries) = times(s)
coordinates(s::FrequencySeries) = frequencies(s)
"""Time of the first sample (or phase reference of a spectrum), relative to [`reference_time`](@ref)."""
start_time(s::AbstractSeries) = start_time(grid(s))
"""Reference time the relative coordinates are measured from; zero unless set."""
reference_time(s::AbstractSeries) = reference_time(grid(s))
"""Absolute time of the first sample (or phase reference of a spectrum): `reference_time + start_time`."""
epoch(s::AbstractSeries) = epoch(grid(s))
# A univariate series keeps its channel in the refdims.
channel_dim(s::AbstractSeries{<:Any, 2}) = dims(s, 2)
channel_dim(s::AbstractSeries{<:Any, 1}) = only(DD.refdims(s))
"""Channel names of a series as a tuple of `Symbol`s; one entry for a univariate series."""
channels(s::AbstractSeries) = Tuple(parent(lookup(channel_dim(s))))
# Metadata keywords: `channels` for a matrix series, `channel` (a `Symbol`) for a univariate one.
channel_metadata(s::AbstractSeries{<:Any, 2}) = (; channels = channels(s))
channel_metadata(s::AbstractSeries{<:Any, 1}) = (; channel = only(channels(s)))
nsamples(s::AbstractSeries) = size(s, 1)
sampling_interval(s::TimeSeries) = step(times(s))
Base.step(s::TimeSeries) = sampling_interval(s)
sampling_frequency(s::TimeSeries) = inv(sampling_interval(s))
"""
FFT period `nsamples * sampling_interval`, the inverse of the frequency spacing of the
transform. It exceeds [`duration`](@ref), the span `last(times) - first(times)`, by one sample.
"""
fft_period(s::TimeSeries) = nsamples(s) * sampling_interval(s)
"""Frequency of the first stored bin in Hz."""
minimum_frequency(s::FrequencySeries) = first(frequencies(s))
"""Frequency of the last stored bin in Hz."""
maximum_frequency(s::FrequencySeries) = last(frequencies(s))
frequency_spacing(s::FrequencySeries) = step(frequencies(s))
"""Original time length of a spectrum produced by a real FFT, or `nothing` when unrecorded."""
time_samples(s::FrequencySeries) = time_samples(grid(s))

# TimeseriesBase uses its own time and variable dimensions for channel-wise analysis.
"""Wrap the same samples in a native TimeseriesBase array with time and variable labels."""
Timeseries(s::TimeSeries{<:Any, 2}) = Timeseries(parent(s), times(s), collect(channels(s)))
Timeseries(s::TimeSeries{<:Any, 1}) = Timeseries(parent(s), times(s))
freqs(s::FrequencySeries) = frequencies(s)
