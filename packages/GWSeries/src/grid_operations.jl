"""
    check_same_grid(a, b)

Validate equal series kind, sample count, grid, reference time, epoch, and ordered channels;
return nothing. Throws `ArgumentError` (or `DimensionMismatch` for counts) naming the
differing quantity, both values, and the tolerance. Reference times are labels and must be
identical (see [`reference_time`](@ref)); every other coordinate uses the tolerance.

Coordinates are compared with a few-ulp tolerance (see the README), not exactly;
identical values always pass. Time series compare the epoch as the grid origin.
Frequency series additionally compare epochs using the spacing `1/(N df)` of the
recorded FFT, or an even FFT ending at the highest stored bin when unknown. Epochs must match because
frequency-domain phases are referenced to the epoch.
"""
function check_same_grid(a::TimeSeries, b::TimeSeries)
    channels(a) == channels(b) || throw(ArgumentError("channel orders differ"))
    check_grid(grid(a), grid(b))
    return nothing
end
function check_same_grid(a::FrequencySeries, b::FrequencySeries)
    channels(a) == channels(b) || throw(ArgumentError("channel orders differ"))
    check_grid(grid(a), grid(b))
    return nothing
end
check_same_grid(::AbstractSeries, ::AbstractSeries) = throw(ArgumentError(
    "series kinds differ",
))

"""
    check_same_frequency_grid(a, b)

Check that two frequency ranges have equal counts, spacings, origins, and extents
within the [`check_same_grid`](@ref) tolerance; return nothing. For stationary
consumers such as noise metrics, which deliberately have no epoch.
"""
check_same_frequency_grid(a::AbstractRange, b::AbstractRange) = check_range(a, b, "origins")

"""`:` for every dimension after the first, so row selections work for vector and matrix series alike."""
trailing_colons(x) = map(Returns(:), Base.tail(size(x)))

function boundary_index(x, boundary::Real)
    grid = coordinates(x)
    origin, spacing = first(grid), step(grid)
    value = metadata_value(boundary)
    isfinite(value) || throw(ArgumentError("crop boundary must be finite"))
    displacement = value - origin
    value == origin && return 0
    tol = coordinate_tolerance(value, origin, spacing, "crop boundary")
    -tol <= displacement <= nsamples(x) * spacing + tol ||
        throw(ArgumentError("crop boundary outside grid extent"))
    index = round(Int, displacement / spacing)
    abs(displacement - index * spacing) <= tol ||
        throw(ArgumentError("crop boundary is off grid"))
    return clamp(index, 0, nsamples(x))
end

"""
    crop(series::TimeSeries; start, stop)

Copy the half-open interval `[start, stop)` with grid-aligned boundaries. Bounds
are in seconds on the relative grid, i.e. measured from `reference_time`. Throws
`ArgumentError` for non-finite, off-grid, or out-of-extent boundaries and when
`start` follows `stop`. An empty interval (`start == stop`) gives an empty series.
"""
function crop(x::TimeSeries; start::Real, stop::Real)
    lo, hi = boundary_index(x, start), boundary_index(x, stop)
    lo <= hi || throw(ArgumentError("crop start must precede stop"))
    return x[(lo + 1):hi, trailing_colons(x)...]
end

"""Zero-pad time sample counts, shifting the origin when padding before."""
function pad(x::TimeSeries; before::Integer = 0, after::Integer = 0)
    before >= 0 && after >= 0 || throw(ArgumentError("padding counts must be nonnegative"))
    room = typemax(Int) - nsamples(x)
    Int(before) <= room && Int(after) <= room - Int(before) ||
        throw(OverflowError("padded length overflows Int"))
    n = nsamples(x) + Int(before) + Int(after)
    origin = first(coordinates(x)) - before * step(coordinates(x))
    isfinite(origin) && isfinite(origin + max(n - 1, 0) * step(coordinates(x))) ||
        throw(ArgumentError("padded coordinates must be finite"))
    data = similar(parent(x), (n, Base.tail(size(x))...))
    fill!(data, zero(eltype(data)))
    data[(before + 1):(before + nsamples(x)), trailing_colons(x)...] .= parent(x)
    m = merge(grid_metadata(x), (; start_time = origin))
    return reconstruct(x, data, m)
end

"""Indices of existing frequency bins inside the inclusive bounds, clipped to the grid."""
function frequency_bins(
    s::FrequencySeries;
    fmin = first(frequencies(s)),
    fmax = max(first(frequencies(s)), last(frequencies(s))),
)
    isfinite(fmin) && isfinite(fmax) && fmin <= fmax ||
        throw(ArgumentError("frequency bounds must be finite and ordered"))
    f = frequencies(s)
    return searchsortedfirst(f, fmin):searchsortedlast(f, fmax)
end

"""
    pad(h::FrequencySeries; time_samples = GWSeries.time_samples(h))

Restore missing low and high bins with zeros on the complete real FFT grid.
Supply the original time length when unknown. The band must align with DC
and fit in the requested spectrum. The epoch, spacing and channels are preserved.
"""
function pad(h::FrequencySeries; time_samples = nothing)
    n = inverse_length(h, time_samples)
    n >= 2 || throw(ArgumentError("time_samples must be at least two"))
    offset = check_band(frequencies(h), n)
    data = similar(parent(h), (n ÷ 2 + 1, Base.tail(size(h))...))
    fill!(data, zero(eltype(data)))
    data[(offset + 1):(offset + nsamples(h)), trailing_colons(h)...] .= parent(h)
    return FrequencySeries(
        data;
        grid_metadata(h)...,
        minimum_frequency = 0,
        time_samples = n,
    )
end

"""
    timeshift(x, Δt)

Move the signal later by `Δt` seconds: the reference time becomes `reference_time(x) + Δt`
while the relative grid and the samples stay as they are. Nothing is resampled and no
phase is applied, so spectra need no rotation either. This is the physical operation that
places a waveform at a coalescence time. The reference is rounded to its own precision, so
use `BigFloat` references when shifts below the Float64 resolution at GPS magnitude matter.
"""
function timeshift(x::AbstractSeries, Δt::Real)
    isfinite(Δt) || throw(ArgumentError("time shift must be finite"))
    return reconstruct(
        x,
        parent(x),
        merge(
            grid_metadata(x),
            (; reference_time = reference_time(x) + metadata_value(Δt)),
        ),
    )
end

"""
    reference_time(x, t_ref)

Return `x` with its reference time set to `t_ref` while every absolute sample time stays
fixed: the relative grid moves by `reference_time(x) - t_ref`. This is the alignment step
that lets series with different references pass the compatibility checks. The shifted start
is rounded to its own precision, so the absolute times can move by about one ulp of the
reference (some 238 ns at GPS magnitude in `Float64`); an `ArgumentError` is thrown when the
shifted grid is not resolvable or the absolute start moves by more than the few-ulp grid
tolerance. Use `BigFloat` metadata when sub-ulp timing matters.
"""
function reference_time(x::AbstractSeries, t_ref::Real)
    ref = metadata_value(t_ref)
    isfinite(ref) || throw(ArgumentError("reference time must be finite"))
    start = start_time(x) + (reference_time(x) - ref)
    # Subtracting the references first keeps the result accurate; resolvability guards the rest.
    spacing = x isa TimeSeries ?
        sampling_interval(x) :
        inv(something(time_samples(x), 2 * nsamples(x)) * frequency_spacing(x))
    coordinate_tolerance(start, start, spacing, "shifted start time")
    check_coordinate(ref + start, epoch(x), spacing, "shifted epoch")
    return reconstruct(
        x,
        parent(x),
        merge(grid_metadata(x), (; start_time = start, reference_time = ref)),
    )
end
