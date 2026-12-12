# Dimension types come from TimeseriesBase: `𝑡` (time), `𝑓` (frequency) and `Var` (channel).
# Only grid-constrained instances (`TimeGridDim`, `SpectralGridDim`) take part in the
# series machinery, so TimeseriesBase's own use of the same types is untouched.
const TimeGridDim = 𝑡{<:Sampled{<:Any, <:TimeGrid}}
const SpectralGridDim = 𝑓{<:Sampled{<:Any, <:SpectralGrid}}
const ChannelDim = Var{<:Categorical{Symbol, <:ChannelNames}}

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
