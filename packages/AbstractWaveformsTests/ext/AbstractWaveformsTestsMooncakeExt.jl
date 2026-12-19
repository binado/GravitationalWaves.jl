module AbstractWaveformsTestsMooncakeExt

using AbstractWaveformsTests: FixedObjective, WaveformObjective
using Mooncake

# Captures of a FixedObjective are fixed configuration, never aliases of the differentiated input.
Mooncake.tangent_type(::Type{<:FixedObjective}) = Mooncake.NoTangent
# WaveformObjective is the inner callable; its generator, adapter, template and
# grid are fixed configuration too, not differentiated inputs.
Mooncake.tangent_type(::Type{<:WaveformObjective}) = Mooncake.NoTangent

end
