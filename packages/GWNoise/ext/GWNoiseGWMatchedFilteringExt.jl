module GWNoiseGWMatchedFilteringExt

import GWMatchedFiltering
using GWMatchedFiltering: NoiseMetric
using GWNoise: GaussianNoise, whitening_factor

function GWMatchedFiltering.NoiseMetric(noise::GaussianNoise; kwargs...)
    return NoiseMetric(; W = whitening_factor(noise), df = step(noise), kwargs...)
end

function GWMatchedFiltering.NoiseMetric(noises::Tuple{Vararg{GaussianNoise}}; kwargs...)
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(noises...); kwargs...)
end

function GWMatchedFiltering.NoiseMetric(
    noises::NamedTuple{K, <:Tuple{Vararg{GaussianNoise}}};
    frequencies = nothing,
) where {K}
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(values(noises)...); frequencies, channels = K)
end

end
