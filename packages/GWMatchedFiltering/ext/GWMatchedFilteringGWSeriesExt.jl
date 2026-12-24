module GWMatchedFilteringGWSeriesExt

import GWMatchedFiltering
using GWMatchedFiltering:
    NoiseMetric,
    check_shape,
    check_template,
    inner,
    likelihood_statistics,
    log_likelihood_ratio,
    matched_filter_snr,
    optimal_snr,
    optimal_snr²,
    residual_squared,
    whiten,
    whiten!
using GWSeries: FrequencySeries, channels, check_coordinate, check_same_grid, grid_metadata
import LinearAlgebra

function _check_series_metric(s::FrequencySeries, metric::NoiseMetric)
    df = step(s)
    check_coordinate(df, metric.df, df, "frequency spacings")
    check_shape(parent(s), metric)
    if metric.channels !== nothing && channels(s) != metric.channels
        throw(ArgumentError(
            "series channels $(channels(s)) do not match NoiseMetric channels $(metric.channels)",
        ))
    end
    return nothing
end

function _check_series_pair(a::FrequencySeries, b::FrequencySeries, metric::NoiseMetric)
    check_same_grid(a, b)
    channels(a) == channels(b) ||
        throw(ArgumentError(
            "series channels $(channels(a)) and $(channels(b)) do not match",
        ))
    _check_series_metric(a, metric)
    return nothing
end

function GWMatchedFiltering.NoiseMetric(S::FrequencySeries)
    return NoiseMetric(parent(S), step(S); channels = channels(S))
end

function GWMatchedFiltering.check_shape(s::FrequencySeries, metric::NoiseMetric)
    _check_series_metric(s, metric)
    return nothing
end

function GWMatchedFiltering.check_template(template::FrequencySeries, metric::NoiseMetric)
    _check_series_metric(template, metric)
    return check_template(parent(template), metric)
end

function GWMatchedFiltering.whiten(d::FrequencySeries, metric::NoiseMetric)
    _check_series_metric(d, metric)
    return FrequencySeries(whiten(parent(d), metric); grid_metadata(d)...)
end

function GWMatchedFiltering.whiten!(
    out::FrequencySeries,
    d::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(out, d, metric)
    whiten!(parent(out), parent(d), metric)
    return out
end

function LinearAlgebra.dot(a::FrequencySeries, metric::NoiseMetric, b::FrequencySeries)
    _check_series_pair(a, b, metric)
    return LinearAlgebra.dot(parent(a), metric, parent(b))
end

function GWMatchedFiltering.inner(
    a::FrequencySeries,
    b::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(a, b, metric)
    return inner(parent(a), parent(b), metric)
end

function GWMatchedFiltering.optimal_snr²(h::FrequencySeries, metric::NoiseMetric)
    _check_series_metric(h, metric)
    return optimal_snr²(parent(h), metric)
end

function GWMatchedFiltering.optimal_snr(h::FrequencySeries, metric::NoiseMetric)
    _check_series_metric(h, metric)
    return optimal_snr(parent(h), metric)
end

function GWMatchedFiltering.matched_filter_snr(
    template::FrequencySeries,
    data::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(template, data, metric)
    return matched_filter_snr(parent(template), parent(data), metric)
end

function GWMatchedFiltering.residual_squared(
    data::FrequencySeries,
    template::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(data, template, metric)
    return residual_squared(parent(data), parent(template), metric)
end

function GWMatchedFiltering.likelihood_statistics(
    template::FrequencySeries,
    data::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(template, data, metric)
    return likelihood_statistics(parent(template), parent(data), metric)
end

function GWMatchedFiltering.log_likelihood_ratio(
    template::FrequencySeries,
    data::FrequencySeries,
    metric::NoiseMetric,
)
    _check_series_pair(template, data, metric)
    return log_likelihood_ratio(parent(template), parent(data), metric)
end

end
