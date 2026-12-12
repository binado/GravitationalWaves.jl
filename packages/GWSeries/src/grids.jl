"""
    TimeGrid(epoch, step, length)

Uniform absolute sample times, used as the [`GPSTime`](@ref) lookup of a
[`TimeSeries`](@ref). It wraps the Base range `range(epoch; step, length)`, returned by
`parent`, so its values are exactly those of that range. Slicing with a positive-step
integer range returns a `TimeGrid` wrapping the sliced range; any other index returns plain
values, so reordered or irregular selections stop being series. Coordinates are any
`Real`, so epochs that depend on differentiated parameters (dual numbers) are allowed.
"""
struct TimeGrid{T <: Real, R <: AbstractRange{T}} <: AbstractRange{T}
    times::R
    TimeGrid(times::AbstractRange{T}) where {T <: Real} = new{T, typeof(times)}(times)
end
function TimeGrid(epoch::Real, step::Real, len::Integer)
    t0, dt = promote(float(epoch), float(step))
    return TimeGrid(range(t0; step = dt, length = Int(len)))
end
Base.parent(g::TimeGrid) = g.times

"""
    SpectralGrid(spacing, length, epoch, time_samples; minimum_frequency = 0)

Frequencies of a uniform one-sided spectrum or band, used as the [`Freq`](@ref) lookup of a
[`FrequencySeries`](@ref). It wraps the Base range `range(minimum_frequency; step = spacing, length)`,
returned by `parent`, and also records the epoch that phases are referenced to and the
original time length (`nothing` when unknown). Contiguous bands retain these records.
"""
struct SpectralGrid{T <: Real, E <: Real, R <: AbstractRange{T}} <: AbstractRange{T}
    bins::R
    epoch::E
    # Zero marks an unrecorded length (recorded lengths are at least two). A `Nothing`-typed
    # field nested in the dims makes Mooncake's rule compilation segfault on Julia 1.12.
    recorded_samples::Int
    SpectralGrid(bins::AbstractRange{T}, epoch::E, recorded_samples::Int, ::Validated) where {T <: Real, E <: Real} =
        new{T, E, typeof(bins)}(bins, epoch, recorded_samples)
end
function check_spectral_metadata(minimum_frequency, spacing, epoch, time_samples)
    isfinite(epoch) || throw(ArgumentError("epoch must be finite"))
    time_samples === nothing || time_samples >= 2 || throw(ArgumentError("time_samples must be at least two"))
    isfinite(minimum_frequency) && minimum_frequency >= 0 || throw(ArgumentError("minimum frequency must be finite and nonnegative"))
    isfinite(spacing) && spacing > 0 || throw(ArgumentError("frequency spacing must be finite and positive"))
    return nothing
end

function SpectralGrid(spacing::Real, len::Integer, epoch::Real, time_samples::Union{Nothing, Integer}; minimum_frequency::Real = zero(spacing))
    check_spectral_metadata(minimum_frequency, spacing, epoch, time_samples)
    bins = range(minimum_frequency; step = spacing, length = Int(len))
    isempty(bins) || isfinite(last(bins)) || throw(ArgumentError("frequency coordinates must be finite"))
    time_samples === nothing || check_band(bins, time_samples)
    return SpectralGrid(bins, epoch, Int(something(time_samples, 0)), Validated())
end
# Return the number of missing bins before a band on a real FFT grid.
function check_band(bins, n)
    df = step(bins)
    offset = round(Int, first(bins) / df)
    check_coordinate(first(bins), offset * df, df, "frequency origin and nearest FFT bin")
    offset + length(bins) <= n ÷ 2 + 1 || throw(DimensionMismatch("frequency band exceeds the spectrum of $n samples"))
    return offset
end
Base.parent(g::SpectralGrid) = g.bins
time_samples(g::SpectralGrid) = iszero(g.recorded_samples) ? nothing : g.recorded_samples

# Values come from the wrapped range, so grids agree bitwise with `parent(grid)`.
for G in (:TimeGrid, :SpectralGrid)
    @eval begin
        Base.first(g::$G) = first(parent(g))
        Base.step(g::$G) = step(parent(g))
        Base.last(g::$G) = last(parent(g))
        Base.length(g::$G) = length(parent(g))
        Base.size(g::$G) = size(parent(g))
        Base.getindex(g::$G, i::Integer) = parent(g)[i]
        Base.reverse(g::$G) = reverse(parent(g))
    end
end
function Base.getindex(g::TimeGrid, r::AbstractRange{<:Integer})
    times = parent(g)[r]
    step(r) > 0 && isfinite(first(times)) && isfinite(step(times)) || return times
    return TimeGrid(times)
end
function Base.getindex(g::SpectralGrid, r::AbstractRange{<:Integer})
    bins = parent(g)[r]
    step(r) == 1 || return bins
    return SpectralGrid(bins, g.epoch, g.recorded_samples, Validated())
end

# Grids are immutable, so a view is the slice itself; this keeps `view(series, rows, :)` a series.
Base.view(g::Union{TimeGrid, SpectralGrid}, r::AbstractRange{<:Integer}) = g[r]

"""
    ChannelNames(names::NTuple{N,Symbol})

Ordered channel labels used as the [`Chan`](@ref) lookup. Every slice is again a
`ChannelNames`; uniqueness is checked when a series is rebuilt.
"""
struct ChannelNames{N} <: AbstractVector{Symbol}
    names::NTuple{N, Symbol}
end

Base.size(::ChannelNames{N}) where {N} = (N,)
Base.Tuple(c::ChannelNames) = c.names
Base.getindex(c::ChannelNames, i::Integer) = c.names[i]
Base.getindex(c::ChannelNames, ::Colon) = c
Base.getindex(c::ChannelNames, i::AbstractVector{<:Integer}) = ChannelNames(Tuple(collect(c.names)[i]))
Base.view(c::ChannelNames, i::Union{Colon, AbstractVector{<:Integer}}) = c[i]
