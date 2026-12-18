"""
    TimeGrid(start, step, length; reference = 0)
    TimeGrid(times::AbstractRange; reference = 0)

Uniform sample times relative to a `reference` time, used as the [`𝑡`](@ref) lookup
of a [`TimeSeries`](@ref). The wrapped Base range holds the *relative* times and is
returned by `parent`, so the grid values are exactly those of that range. The absolute
time of a sample is `reference + t`; the reference defaults to zero, so a grid built from
absolute times is its own absolute grid. Keeping the large offset out of the range lets
the grid tolerance act on small numbers (one ulp near GPS 1.1e9 s is about 238 ns).

The times must be finite and strictly increasing, so a non-positive or non-finite step is
rejected. References are labels, not measurements: grids with different references never
compare equal (`==` and `isequal` between grids include the reference, while a grid still
equals a plain range with the same values). Slicing with a positive-step integer range returns a `TimeGrid` with the same
reference; any other index returns plain values, so reordered or irregular selections stop
being series. Coordinates are any `Real`, so starts that depend on differentiated
parameters (dual numbers) are allowed.
"""
struct TimeGrid{T <: Real, R <: AbstractRange{T}, S <: Real} <: AbstractRange{T}
    times::R
    reference::S
    function TimeGrid(times::AbstractRange{T}, reference::S) where {T <: Real, S <: Real}
        isfinite(reference) || throw(ArgumentError("reference time must be finite"))
        check_time_grid(times)
        return new{T, typeof(times), S}(times, reference)
    end
end
# The lookup built from a grid declares it forward-ordered and regular, so enforce that here.
function check_time_grid(times)
    isfinite(step(times)) && step(times) > 0 ||
        throw(ArgumentError("time step must be finite and positive"))
    isempty(times) ||
        isfinite(first(times)) && isfinite(last(times)) ||
        throw(ArgumentError("time coordinates must be finite"))
    return nothing
end
TimeGrid(times::AbstractRange; reference::Real = 0.0) = TimeGrid(times, reference)
function TimeGrid(start::Real, step::Real, len::Integer; reference::Real = 0.0)
    t0, dt = promote(float(start), float(step))
    return TimeGrid(range(t0; step = dt, length = Int(len)), reference)
end
Base.parent(g::TimeGrid) = g.times
"""Reference time that the relative coordinates of a grid are measured from."""
reference_time(g::TimeGrid) = g.reference
"""Absolute time of the first sample, `reference + start`."""
epoch(g::TimeGrid) = g.reference + first(g)

"""
    SpectralGrid(spacing, length, start, time_samples; minimum_frequency = 0, reference = 0)

Frequencies of a uniform one-sided spectrum or band, used as the [`𝑓`](@ref) lookup of a
[`FrequencySeries`](@ref). It wraps the Base range `range(minimum_frequency; step = spacing, length)`,
returned by `parent`, and also records the time that phases are referenced to and the
original time length (`nothing` when unknown). That time is `start`, relative to `reference`
exactly as for a [`TimeGrid`](@ref); the absolute phase reference is `reference + start`.
Contiguous bands retain these records.
"""
struct SpectralGrid{T <: Real, E <: Real, F <: Real, R <: AbstractRange{T}} <:
    AbstractRange{T}
    bins::R
    start::E
    reference::F
    # Zero marks an unrecorded length (recorded lengths are at least two). A `Nothing`-typed
    # field nested in the dims makes Mooncake's rule compilation segfault on Julia 1.12.
    recorded_samples::Int
    SpectralGrid(
        bins::AbstractRange{T},
        start::E,
        reference::F,
        recorded_samples::Int,
        ::Validated,
    ) where {T <: Real, E <: Real, F <: Real} = new{T, E, F, typeof(bins)}(
        bins,
        start,
        reference,
        recorded_samples,
    )
end
function check_spectral_metadata(
    minimum_frequency,
    spacing,
    start,
    time_samples,
    reference = 0.0,
)
    isfinite(start) || throw(ArgumentError("start time must be finite"))
    isfinite(reference) || throw(ArgumentError("reference time must be finite"))
    time_samples === nothing ||
        time_samples >= 2 ||
        throw(ArgumentError("time_samples must be at least two"))
    isfinite(minimum_frequency) && minimum_frequency >= 0 ||
        throw(ArgumentError("minimum frequency must be finite and nonnegative"))
    isfinite(spacing) && spacing > 0 ||
        throw(ArgumentError("frequency spacing must be finite and positive"))
    return nothing
end

function SpectralGrid(
    spacing::Real,
    len::Integer,
    start::Real,
    time_samples::Union{Nothing, Integer};
    minimum_frequency::Real = zero(spacing),
    reference::Real = 0.0,
)
    check_spectral_metadata(minimum_frequency, spacing, start, time_samples, reference)
    bins = range(minimum_frequency; step = spacing, length = Int(len))
    isempty(bins) ||
        isfinite(last(bins)) ||
        throw(ArgumentError("frequency coordinates must be finite"))
    time_samples === nothing || check_band(bins, time_samples)
    return SpectralGrid(
        bins,
        start,
        reference,
        Int(something(time_samples, 0)),
        Validated(),
    )
end
"""
    SpectralGrid(f::AbstractRange{<:Real}; start = 0.0, reference = 0.0, time_samples = nothing)

Wrap the uniform frequency range `f` itself (`parent(grid) === f`), recording the phase
reference time `start` relative to `reference` and the original time length.
"""
function SpectralGrid(
    f::AbstractRange{<:Real};
    start::Real = 0.0,
    reference::Real = 0.0,
    time_samples::Union{Nothing, Integer} = nothing,
)
    check_spectral_metadata(first(f), step(f), start, time_samples, reference)
    isempty(f) ||
        isfinite(last(f)) ||
        throw(ArgumentError("frequency coordinates must be finite"))
    time_samples === nothing || check_band(f, time_samples)
    return SpectralGrid(f, start, reference, Int(something(time_samples, 0)), Validated())
end
"""
    SpectralGrid(g::SpectralGrid; start = start_time(g), reference = reference_time(g), time_samples = time_samples(g))

Rebuild `g` over the same range `parent(g)` instead of nesting grids, so `SpectralGrid(g) == g`.
Each keyword replaces only its own record, and the result is validated again.
"""
SpectralGrid(
    g::SpectralGrid;
    start::Real = start_time(g),
    reference::Real = reference_time(g),
    time_samples::Union{Nothing, Integer} = GWSeries.time_samples(g),
) = SpectralGrid(parent(g); start, reference, time_samples)
# Return the number of missing bins before a band on a real FFT grid.
function check_band(bins, n)
    df = step(bins)
    offset = round(Int, first(bins) / df)
    check_coordinate(first(bins), offset * df, df, "frequency origin and nearest FFT bin")
    offset + length(bins) <= n ÷ 2 + 1 ||
        throw(DimensionMismatch("frequency band exceeds the spectrum of $n samples"))
    return offset
end
Base.parent(g::SpectralGrid) = g.bins
time_samples(g::SpectralGrid) = iszero(g.recorded_samples) ? nothing : g.recorded_samples
reference_time(g::SpectralGrid) = g.reference
"""Start time (relative to the reference) that the phases of a spectrum are referenced to."""
start_time(g::SpectralGrid) = g.start
start_time(g::TimeGrid) = first(g)
epoch(g::SpectralGrid) = g.reference + g.start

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
    return TimeGrid(times, g.reference)
end

# References and recorded records are labels: grids that differ in them are not equal, even
# when their values are. Hashing stays that of the values, which is consistent with `==`
# since equal grids have equal values. Against a plain range only the values are compared.
Base.:(==)(a::TimeGrid, b::TimeGrid) = a.reference == b.reference && parent(a) == parent(b)
Base.isequal(a::TimeGrid, b::TimeGrid) = isequal(a.reference, b.reference) &&
    isequal(parent(a), parent(b))
Base.:(==)(a::SpectralGrid, b::SpectralGrid) = a.reference == b.reference &&
    a.start == b.start &&
    a.recorded_samples == b.recorded_samples &&
    parent(a) == parent(b)
Base.isequal(a::SpectralGrid, b::SpectralGrid) = isequal(a.reference, b.reference) &&
    isequal(a.start, b.start) &&
    a.recorded_samples == b.recorded_samples &&
    isequal(parent(a), parent(b))
function Base.getindex(g::SpectralGrid, r::AbstractRange{<:Integer})
    bins = parent(g)[r]
    step(r) == 1 || return bins
    return SpectralGrid(bins, g.start, g.reference, g.recorded_samples, Validated())
end

# Grids are immutable, so a view is the slice itself; this keeps `view(series, rows, :)` a series.
Base.view(g::Union{TimeGrid, SpectralGrid}, r::AbstractRange{<:Integer}) = g[r]

"""
    ChannelNames(names::NTuple{N,Symbol})

Ordered channel labels used as the [`Var`](@ref) lookup. Every slice is again a
`ChannelNames`; uniqueness is checked when a series is rebuilt.
"""
struct ChannelNames{N} <: AbstractVector{Symbol}
    names::NTuple{N, Symbol}
end

Base.size(::ChannelNames{N}) where {N} = (N,)
Base.Tuple(c::ChannelNames) = c.names
Base.getindex(c::ChannelNames, i::Integer) = c.names[i]
Base.getindex(c::ChannelNames, ::Colon) = c
Base.getindex(c::ChannelNames, i::AbstractVector{<:Integer}) = ChannelNames(Tuple(collect(
    c.names,
)[i]))
Base.view(c::ChannelNames, i::Union{Colon, AbstractVector{<:Integer}}) = c[i]
