module EOBWaveformsMooncakeExt

using ChainRulesCore: ChainRulesCore, NoTangent, unthunk
using EOBWaveforms: SEOBNRv5HM, mode_table, mode_table_jacobian
using Mooncake: Mooncake

function ChainRulesCore.rrule(
    ::typeof(mode_table),
    m1::Float64,
    m2::Float64,
    chi1::Float64,
    chi2::Float64,
    g::SEOBNRv5HM,
)
    t, y, jacobian = mode_table_jacobian((m1, m2, chi1, chi2), g)
    function mode_table_pullback(cotangent)
        dx = jacobian' * collect(unthunk(unthunk(cotangent)[2]))
        return (NoTangent(), dx..., NoTangent())
    end
    return (t, y), mode_table_pullback
end

Mooncake.@from_rrule Mooncake.DefaultCtx Tuple{
    typeof(mode_table),
    Float64,
    Float64,
    Float64,
    Float64,
    SEOBNRv5HM{N},
} where {N}

end
