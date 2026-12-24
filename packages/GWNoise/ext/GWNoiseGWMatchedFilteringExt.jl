module GWNoiseGWMatchedFilteringExt

import GWMatchedFiltering
using GWMatchedFiltering: NoiseMetric
using GWNoise: GaussianNoise, whitening_factor

function GWMatchedFiltering.NoiseMetric(
    noise::GaussianNoise;
    frequencies = nothing,
    channels = nothing,
)
    return NoiseMetric(;
        W = whitening_factor(noise),
        df = step(noise),
        frequencies,
        channels,
    )
end

function GWMatchedFiltering.NoiseMetric(
    noises::Tuple{Vararg{GaussianNoise}};
    frequencies = nothing,
    channels = nothing,
)
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(noises...); frequencies, channels)
end

function GWMatchedFiltering.NoiseMetric(
    noises::NamedTuple{K, <:Tuple{Vararg{GaussianNoise}}};
    frequencies = nothing,
) where {K}
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(values(noises)...); frequencies, channels = K)
end

end
