module GWSeriesTimeseriesToolsExt

using GWSeries: TimeSeries, channels, reference_time
using TimeseriesBase: Timeseries, times
import TimeseriesTools as TT

# Native channel slices are univariate timeseries. GWSeries intentionally
# drops its matrix wrapper when a single column becomes a vector.
TT.powerspectrum(x::TimeSeries, args...; kwargs...) = TT.powerspectrum(Timeseries(x), args...; kwargs...)
TT.energyspectrum(x::TimeSeries, args...; kwargs...) = TT.energyspectrum(Timeseries(x), args...; kwargs...)

# Reconstruct from the actual output grid without relaxing DD.rebuild for arbitrary ranges.
function TT.downsample(x::TimeSeries, factor::Integer; kwargs...)
    factor == 1 && return x
    y = TT.downsample(Timeseries(x), factor; kwargs...)
    t = times(y)
    return TimeSeries(parent(y); start_time = first(t), reference_time = reference_time(x), sampling_interval = step(t), channels = channels(x))
end

end
