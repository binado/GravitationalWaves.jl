module GWNoiseGWMatchedFilteringExt

import GWMatchedFiltering
using GWMatchedFiltering: NoiseMetric
using GWNoise: GaussianNoise, whitening_factor

function GWMatchedFiltering.NoiseMetric(noise::GaussianNoise)
    return NoiseMetric(; W = whitening_factor(noise), df = step(noise))
end

function GWMatchedFiltering.NoiseMetric(noises::Tuple{Vararg{GaussianNoise}})
    isempty(noises) && throw(ArgumentError("need at least one GaussianNoise model"))
    return NoiseMetric(hcat(noises...))
end

end
