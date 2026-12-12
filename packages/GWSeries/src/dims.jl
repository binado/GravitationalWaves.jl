"""Absolute GPS sample-time dimension of a [`TimeSeries`](@ref); select with `x[GPSTime = t0 .. t1]`."""
@dim GPSTime TimeDim "GPS time"
"""Frequency dimension of a [`FrequencySeries`](@ref); select with `h[Freq = 20 .. 1024]`."""
@dim Freq FrequencyDim "Frequency"
"""Channel dimension of a series; select with `x[Chan = At(:H1)]` or `x[Chan = At([:L1, :H1])]`."""
@dim Chan VariableDim "Channel"

grid_lookup(g::Union{TimeGrid, SpectralGrid}) =
    Sampled(g; order = ForwardOrdered(), span = Regular(step(g)), sampling = Points(), metadata = NoMetadata())
# Unordered: channel order is a label, not a sort order, so swapped channels report a value mismatch.
channel_lookup(c::ChannelNames) = Categorical(c; order = Unordered(), metadata = NoMetadata())

function check_grid(a::TimeGrid, b::TimeGrid)
    check_reference(a.reference, b.reference)
    return check_range(a, b, "epochs", EPOCH_HINT)
end
function check_grid(a::SpectralGrid, b::SpectralGrid)
    check_reference(a.reference, b.reference)
    check_range(a, b, "origins")
    ta, tb = time_samples(a), time_samples(b)
    ta === nothing || tb === nothing || ta == tb || throw(ArgumentError("original time lengths differ: $ta vs $tb"))
    epoch_spacing = inv(something(ta, tb, max(2 * last(a) / step(a), 1)) * step(a))
    check_coordinate(a.start, b.start, epoch_spacing, "epochs", EPOCH_HINT)
    return nothing
end

# Only equal-length grids of one kind are compared here; everything else takes the generic path.
comparable_grids(a::TimeGrid, b::TimeGrid) = length(a) == length(b)
comparable_grids(a::SpectralGrid, b::SpectralGrid) = length(a) == length(b)
comparable_grids(a, b) = false

same_grid_kind(a::TimeGrid, b::TimeGrid) = true
same_grid_kind(a::SpectralGrid, b::SpectralGrid) = true
same_grid_kind(a, b) = false

function grids_agree(a, b)
    try
        check_grid(a, b)
    catch e
        e isa Union{ArgumentError, DimensionMismatch} || rethrow()
        return false
    end
    return true
end
