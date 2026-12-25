module GWMatchedFilteringGWSeriesExt

import GWMatchedFiltering
using GWMatchedFiltering: NoiseMetric, check_shape, whiten
using GWSeries: FrequencySeries, channels, check_coordinate, check_same_grid, grid_metadata

const PSDSeries = Union{FrequencySeries{<:Real, 1}, FrequencySeries{<:Real, 2}}

function GWMatchedFiltering.NoiseMetric(S::FrequencySeries)
    return NoiseMetric(parent(S), step(S); channels = channels(S))
end

# Without this method the generic PSD constructor would ignore the spacing and channel names of `S`.
function GWMatchedFiltering.NoiseMetric(::PSDSeries, ::Real; channels = nothing)
    throw(ArgumentError(
        "a FrequencySeries PSD carries its own spacing and channel names: call `NoiseMetric(S)`",
    ))
end

function GWMatchedFiltering.check_shape(s::FrequencySeries, metric::NoiseMetric)
    df = step(s)
    check_coordinate(df, metric.df, df, "frequency spacings")
    check_shape(parent(s), metric)
    metric.channels === nothing ||
        channels(s) == metric.channels ||
        throw(ArgumentError(
            "series channels $(channels(s)) do not match NoiseMetric channels $(metric.channels)",
        ))
    return nothing
end

function GWMatchedFiltering._metric_values(s::FrequencySeries, metric::NoiseMetric)
    check_shape(s, metric)
    return parent(s)
end

# A plain array has no labels to compare, but its shape must still match the series.
function _check_same_size(a, b)
    size(a) == size(b) ||
        throw(DimensionMismatch("array sizes $(size(a)) and $(size(b)) differ"))
    return nothing
end
GWMatchedFiltering._check_pair(a::FrequencySeries, b::FrequencySeries) = check_same_grid(
    a,
    b,
)
GWMatchedFiltering._check_pair(a::FrequencySeries, b) = _check_same_size(a, b)
GWMatchedFiltering._check_pair(a, b::FrequencySeries) = _check_same_size(a, b)

function GWMatchedFiltering.whiten(d::FrequencySeries, metric::NoiseMetric)
    values = GWMatchedFiltering._metric_values(d, metric)
    return FrequencySeries(whiten(values, metric); grid_metadata(d)...)
end

end
