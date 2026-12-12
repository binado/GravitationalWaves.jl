const TimeDims = Tuple{GPSTime{<:Sampled{<:Any, <:TimeGrid}}, Chan{<:Categorical{Symbol, <:ChannelNames}}}
const FrequencyDims = Tuple{Freq{<:Sampled{<:Any, <:SpectralGrid}}, Chan{<:Categorical{Symbol, <:ChannelNames}}}

function check_dims(a::AbstractMatrix, grid, names::ChannelNames)
    Base.require_one_based_indexing(a)
    size(a) == (length(grid), length(names)) || throw(DimensionMismatch("storage size $(size(a)) does not match the grid and channels"))
    allunique(names) || throw(ArgumentError("channel names must be unique"))
    return nothing
end

"""
    TimeSeries(array; start_time = 0, reference_time = 0, channels, sampling_interval | sampling_frequency)
    TimeSeries(array; epoch, channels, sampling_interval | sampling_frequency)

Rows are time samples on the [`GPSTime`](@ref) grid and columns are ordered
[`Chan`](@ref) channels. Sample times are stored relative to `reference_time`, so the first
sample sits at `start_time` and at absolute time `reference_time + start_time`. Supply
exactly one of `sampling_interval` and `sampling_frequency`. The grid is immutable; only
the samples can change.

`epoch` is a compatibility keyword for the *absolute* start: it sets
`start_time = epoch - reference_time` and takes precedence over `start_time`.
"""
struct TimeSeries{T, A <: AbstractMatrix{T}, D <: TimeDims} <: AbstractSeries{T, D, A}
    data::A
    dims::D
    function TimeSeries(a::AbstractMatrix{T}, d::TimeDims, ::Validated) where {T}
        return new{T, typeof(a), typeof(d)}(a, d)
    end
end

"""
    FrequencySeries(array; start_time = 0, reference_time = 0, frequency_spacing, channels, minimum_frequency = 0, time_samples = nothing)
    FrequencySeries(array; start_time = 0, reference_time = 0, frequencies, channels, time_samples = nothing)

Uniform one-sided spectrum or band with ordered channels in columns.
Provide a uniform range `frequencies` matching the rows, or specify the first bin
`minimum_frequency` and spacing `frequency_spacing` in Hz. The original time
length is recorded in `time_samples` when the spectrum comes from a real FFT (it fixes
the even/odd ambiguity of the inverse) and is `nothing` otherwise, in which case inverse
transforms need an explicit length.

The phases refer to the time `start_time` relative to `reference_time` (the start of the
transformed time series). `epoch` is accepted as in [`TimeSeries`](@ref), as the absolute
phase reference.
"""
struct FrequencySeries{T, A <: AbstractMatrix{T}, D <: FrequencyDims} <: AbstractSeries{T, D, A}
    data::A
    dims::D
    function FrequencySeries(a::AbstractMatrix{T}, d::FrequencyDims, ::Validated) where {T}
        return new{T, typeof(a), typeof(d)}(a, d)
    end
end

function TimeSeries(a::AbstractMatrix, grid::TimeGrid, names::ChannelNames)
    check_dims(a, grid, names)
    d = DD.format((GPSTime(grid_lookup(grid)), Chan(channel_lookup(names))), a)
    return TimeSeries(a, d, Validated())
end

TimeSeries(a::AbstractMatrix, m::NamedTuple, ::Validated) =
    TimeSeries(a, TimeGrid(m.start_time, m.sampling_interval, size(a, 1); reference = m.reference_time), ChannelNames(m.channels))
function FrequencySeries(a::AbstractMatrix, grid::SpectralGrid, names::ChannelNames)
    check_dims(a, grid, names)
    d = DD.format((Freq(grid_lookup(grid)), Chan(channel_lookup(names))), a)
    return FrequencySeries(a, d, Validated())
end

FrequencySeries(a::AbstractMatrix, m::NamedTuple, ::Validated) =
    FrequencySeries(a, SpectralGrid(m.frequency_spacing, size(a, 1), m.start_time, m.time_samples; minimum_frequency = m.minimum_frequency, reference = m.reference_time), ChannelNames(m.channels))
"""Rebuild a series of the same kind from storage and validated [`grid_metadata`](@ref)."""
reconstruct(::TimeSeries, a, m) = TimeSeries(a, m, Validated())
reconstruct(::FrequencySeries, a, m) = FrequencySeries(a, m, Validated())

matrix_storage(a::AbstractMatrix{<:Number}) = a
matrix_storage(a::AbstractVector{<:Number}) = reshape(a, :, 1)
matrix_storage(a) = throw(ArgumentError("samples must be a numeric vector or matrix"))

"""
Resolve `(start_time, reference_time)`. An explicit absolute `epoch` wins over `start_time`;
the subtraction of the reference happens in the metadata precision.
"""
function start_and_reference(start_time, reference_time, epoch)
    ref = metadata_value(reference_time)
    isfinite(ref) || throw(ArgumentError("reference time must be finite"))
    t0 = metadata_value(epoch === nothing ? start_time : epoch - ref)
    isfinite(t0) || throw(ArgumentError(epoch === nothing ? "start time must be finite" : "epoch must be finite"))
    return t0, ref
end

"""Validated `(start_time, reference_time, sampling_interval, channels)` keywords; exactly one of `sampling_interval` and `sampling_frequency` is required."""
function time_metadata(; start_time::Real = 0.0, reference_time::Real = 0.0, epoch::Union{Nothing, Real} = nothing, channels, sampling_interval = nothing, sampling_frequency = nothing)
    (sampling_interval === nothing) != (sampling_frequency === nothing) ||
        throw(ArgumentError("supply exactly one of sampling_interval and sampling_frequency"))
    t0, ref = start_and_reference(start_time, reference_time, epoch)
    spacing = if sampling_interval === nothing
        fs = metadata_value(sampling_frequency)
        isfinite(fs) && fs > 0 || throw(ArgumentError("sampling frequency must be finite and positive"))
        inv(fs)
    else
        metadata_value(sampling_interval)
    end
    isfinite(spacing) && spacing > 0 || throw(ArgumentError("sampling interval must be finite and positive"))
    return (; start_time = t0, reference_time = ref, sampling_interval = spacing, channels = channel_order(channels))
end

function TimeSeries(a; kwargs...)
    data = matrix_storage(a)
    m = time_metadata(; kwargs...)
    check_storage(data, m.channels)
    isfinite(m.start_time + max(size(data, 1) - 1, 0) * m.sampling_interval) ||
        throw(ArgumentError("sample coordinates must be finite"))
    return TimeSeries(data, m, Validated())
end

"""Validated `(start_time, reference_time, frequency_spacing, minimum_frequency, channels, time_samples)` keywords for a [`FrequencySeries`](@ref)."""
function frequency_metadata(; start_time::Real = 0.0, reference_time::Real = 0.0, epoch::Union{Nothing, Real} = nothing, channels, frequency_spacing::Real, minimum_frequency::Real = 0, time_samples::Union{Nothing, Integer} = nothing)
    f0 = metadata_value(minimum_frequency)
    t0, ref = start_and_reference(start_time, reference_time, epoch)
    df = metadata_value(frequency_spacing)
    check_spectral_metadata(f0, df, t0, time_samples, ref)
    return (; start_time = t0, reference_time = ref, frequency_spacing = df, minimum_frequency = f0, channels = channel_order(channels), time_samples = time_samples === nothing ? nothing : Int(time_samples))
end

function FrequencySeries(a; frequencies::Union{Nothing, AbstractRange} = nothing, kwargs...)
    data = matrix_storage(a)
    m = if frequencies === nothing
        frequency_metadata(; kwargs...)
    else
        length(frequencies) == size(data, 1) || throw(DimensionMismatch("frequency range must match the number of rows"))
        (haskey(kwargs, :frequency_spacing) || haskey(kwargs, :minimum_frequency)) &&
            throw(ArgumentError("supply frequencies or the origin and spacing separately"))
        frequency_metadata(; minimum_frequency = first(frequencies), frequency_spacing = step(frequencies), kwargs...)
    end
    check_storage(data, m.channels)
    return FrequencySeries(data, m, Validated())
end

function check_storage(a, names)
    Base.require_one_based_indexing(a)
    size(a, 2) == length(names) || throw(DimensionMismatch("channel count does not match storage"))
    return nothing
end

# DimensionalData interface. Series carry no name, refdims, or DD metadata.
DD.refdims(::AbstractSeries) = ()
DD.name(::AbstractSeries) = NoName()
DD.metadata(::AbstractSeries) = NoMetadata()

# Every DD result path (broadcast, similar, slicing, reductions, products) rebuilds from the
# source array, so this one method decides whether a result is still a series.
DD.rebuild(::AbstractSeries, data, dims::Tuple, refdims, name, metadata) =
    rebuild_series(data, dims, refdims, name, metadata)
DD.rebuild(A::AbstractSeries; data = parent(A), dims = DD.dims(A), refdims = (), name = NoName(), metadata = NoMetadata(), kw...) =
    rebuild_series(data, dims, refdims, name, metadata)
function canonical_dims(d::Union{TimeDims, FrequencyDims})
    l = lookup(first(d))
    return DD.order(l) isa ForwardOrdered && DD.span(l) isa Regular &&
        isequal(step(DD.span(l)), step(parent(l))) && DD.sampling(l) isa Points &&
        allunique(parent(lookup(last(d))))
end
canonical_dims(d) = false
series_from_dims(data::AbstractMatrix, dims::TimeDims) = TimeSeries(data, dims, Validated())
series_from_dims(data::AbstractMatrix, dims::FrequencyDims) = FrequencySeries(data, dims, Validated())

function rebuild_series(data, dims, refdims, name, metadata)
    # Validate shape/axes without reformatting or replacing supplied lookup properties.
    axes(data) == map(first, map(axes, dims)) ||
        throw(DimensionMismatch("storage axes do not match dimension axes"))
    if data isa AbstractMatrix && canonical_dims(dims)
        Base.require_one_based_indexing(data)
        return series_from_dims(data, dims)
    end
    return DimArray(data, dims, refdims, name, metadata)
end

"""Drop the series guarantees, keeping samples and labels."""
dimarray(s::AbstractSeries) = DimArray(parent(s), dims(s))
# DimensionalData keeps the source dims for these, which would mislabel reordered samples.
for S in (:Real, :(Tuple{Vararg{Integer}}), :Any)
    @eval Base.circshift(s::AbstractSeries, shifts::$S) = DimArray(circshift(parent(s), shifts), dims(s))
end
Base.diff(s::AbstractSeries; dims) = dimarray(invoke(diff, Tuple{AbstractDimArray}, s; dims))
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
check_labelled_dimension(a::GPSTime, b::GPSTime) = check_labelled_coordinates(a, b, "epochs", EPOCH_HINT)
check_labelled_dimension(a::Freq, b::Freq) = check_labelled_coordinates(a, b, "origins", "")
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
grid_metadata(s::TimeSeries) = (; start_time = start_time(s), reference_time = reference_time(s), sampling_interval = sampling_interval(s), channels = channels(s))
grid_metadata(s::FrequencySeries) = (; start_time = start_time(s), reference_time = reference_time(s), frequency_spacing = frequency_spacing(s), minimum_frequency = minimum_frequency(s), channels = channels(s), time_samples = time_samples(s))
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
channels(s::AbstractSeries) = Tuple(parent(lookup(s, 2)))
nsamples(s::AbstractSeries) = size(s, 1)
sampling_interval(s::TimeSeries) = step(times(s))
Base.step(s::TimeSeries) = sampling_interval(s)
sampling_frequency(s::TimeSeries) = inv(sampling_interval(s))
duration(s::TimeSeries) = nsamples(s) * sampling_interval(s)
"""Frequency of the first stored bin in Hz."""
minimum_frequency(s::FrequencySeries) = first(frequencies(s))
"""Frequency of the last stored bin in Hz."""
maximum_frequency(s::FrequencySeries) = last(frequencies(s))
frequency_spacing(s::FrequencySeries) = step(frequencies(s))
"""Original time length of a spectrum produced by a real FFT, or `nothing` when unrecorded."""
time_samples(s::FrequencySeries) = time_samples(grid(s))

# TimeseriesBase uses its own time and variable dimensions for channel-wise analysis.
"""Wrap the same samples in a native TimeseriesBase array with time and variable labels."""
Timeseries(s::TimeSeries) = Timeseries(parent(s), times(s), collect(channels(s)))
freqs(s::FrequencySeries) = frequencies(s)
