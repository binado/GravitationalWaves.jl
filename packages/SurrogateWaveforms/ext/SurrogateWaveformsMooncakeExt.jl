module SurrogateWaveformsMooncakeExt

using ChainRulesCore: ChainRulesCore, NoTangent, unthunk
using Mooncake: Mooncake
using SurrogateWaveforms: DynamicsSurrogate, evolve, evolve_jacobian

# The solver is not differentiated in reverse: a forward pass over its twelve inputs is cheaper.
function ChainRulesCore.rrule(
    ::typeof(evolve),
    s::DynamicsSurrogate,
    x::Vector{Float64},
    i::Int,
)
    states, jacobian = evolve_jacobian(s, x, i)
    function evolve_pullback(cotangent)
        dx = jacobian' * vec(unthunk(cotangent))
        return (NoTangent(), NoTangent(), dx, NoTangent())
    end
    return states, evolve_pullback
end

Mooncake.@from_rrule Mooncake.DefaultCtx Tuple{
    typeof(evolve),
    DynamicsSurrogate,
    Vector{Float64},
    Int,
}

end
