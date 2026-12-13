module GWSeriesTimeseriesToolsExt

using GWSeries: TimeSeries, channels, reference_time
using TimeseriesBase: Timeseries, times
import TimeseriesTools as TT

# Called directly, TimeseriesTools' spectra on a series differ from its native arrays
# (about 0.4% for Welch estimates), so route them through the native wrapper.
TT.powerspectrum(x::TimeSeries, args...; kwargs...) = TT.powerspectrum(Timeseries(x), args...; kwargs...)
TT.energyspectrum(x::TimeSeries, args...; kwargs...) = TT.energyspectrum(Timeseries(x), args...; kwargs...)

# Reconstruct from the actual output grid without relaxing DD.rebuild for arbitrary ranges.
function TT.downsample(x::TimeSeries, factor::Integer; kwargs...)
    factor == 1 && return x
    y = TT.downsample(Timeseries(x), factor; kwargs...)
    t = times(y)
    return TimeSeries(parent(y); start_time = first(t), reference_time = reference_time(x), sampling_interval = step(t), channel_keywords(x)...)
end
# `channel` keeps a vector univariate, `channels` stores one column.
channel_keywords(x) = ndims(x) == 1 ? (; channel = only(channels(x))) : (; channels = channels(x))

end
