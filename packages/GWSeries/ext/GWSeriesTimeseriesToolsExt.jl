module GWSeriesTimeseriesToolsExt

using GWSeries: TimeSeries, channels, reference_time
using TimeseriesBase: Timeseries, times
import TimeseriesTools as TT

# Reconstruct from the actual output grid without relaxing DD.rebuild for arbitrary ranges.
function TT.downsample(x::TimeSeries, factor::Integer; kwargs...)
    factor == 1 && return x
    y = TT.downsample(Timeseries(x), factor; kwargs...)
    t = times(y)
    return TimeSeries(
        parent(y);
        start_time = first(t),
        reference_time = reference_time(x),
        sampling_interval = step(t),
        channel_keywords(x)...,
    )
end
# `channel` keeps a vector univariate, `channels` stores one column.
channel_keywords(x) = ndims(x) == 1 ?
    (; channel = only(channels(x))) :
    (; channels = channels(x))

end
