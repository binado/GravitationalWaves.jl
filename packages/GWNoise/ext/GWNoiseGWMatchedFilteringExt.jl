module GWNoiseGWMatchedFilteringExt

import GWMatchedFiltering
using GWMatchedFiltering: NoiseMetric
using GWNoise: GaussianNoise, whitening_factor

function GWMatchedFiltering.NoiseMetric(noise::GaussianNoise; channels = nothing)
    return NoiseMetric(; W = whitening_factor(noise), df = step(noise), channels)
end

function GWMatchedFiltering.NoiseMetric(
    noises::Tuple{Vararg{GaussianNoise}};
    channels = nothing,
)
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(noises...); channels)
end

function GWMatchedFiltering.NoiseMetric(
    noises::NamedTuple{K, <:Tuple{Vararg{GaussianNoise}}},
) where {K}
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(values(noises)...); channels = K)
end

end
