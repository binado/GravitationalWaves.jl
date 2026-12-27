module SurrogateWaveformsMooncakeExt

using ChainRulesCore: ChainRulesCore, NoTangent, unthunk
using FastInterpolations: DerivOp, Series, cubic_adjoint, cubic_interp
using Mooncake:
    @is_primitive,
    CoDual,
    MinimalCtx,
    Mooncake,
    NoRData,
    primal,
    tangent,
    zero_fcodual
using SurrogateWaveforms:
    DynamicsSurrogate,
    NATURAL,
    evolve,
    evolve_jacobian,
    spline_columns,
    spline_root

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

# Mooncake cannot differentiate FastInterpolations itself, which uses `try`. Both rules apply the
# transpose of the spline, which is linear in the data, and treat the knots as constants.
@is_primitive MinimalCtx Tuple{
    typeof(spline_columns),
    Vector{Float64},
    Vector{Float64},
    Matrix{T},
} where {T <: Union{Float64, ComplexF64}}

function Mooncake.rrule!!(
    ::CoDual{typeof(spline_columns)},
    t_out::CoDual{Vector{Float64}},
    t_in::CoDual{Vector{Float64}},
    Y::CoDual{Matrix{T}},
) where {T <: Union{Float64, ComplexF64}}
    x, knots, data = primal(t_out), primal(t_in), primal(Y)
    out = spline_columns(x, knots, data)
    dout = zero(out)
    dx, dY = tangent(t_out), tangent(Y)
    function spline_columns_pullback(::NoRData)
        transposed = cubic_adjoint(knots, x; NATURAL...)
        slopes = cubic_interp(knots, Series(data); NATURAL...)(x; deriv = DerivOp(1))
        for (j, slope) in pairs(slopes)
            cotangent = dout[:, j]
            dY[:, j] .+= transposed(cotangent)
            dx .+= real.(conj.(cotangent) .* slope)
        end
        return NoRData(), NoRData(), NoRData(), NoRData()
    end
    return CoDual(out, dout), spline_columns_pullback
end

@is_primitive MinimalCtx Tuple{
    typeof(spline_root),
    Vector{Float64},
    Vector{Float64},
    Float64,
}

function Mooncake.rrule!!(
    ::CoDual{typeof(spline_root)},
    t::CoDual{Vector{Float64}},
    u::CoDual{Vector{Float64}},
    target::CoDual{Float64},
)
    knots, data = primal(t), primal(u)
    x = spline_root(knots, data, primal(target))
    du = tangent(u)
    function spline_root_pullback(cotangent::Float64)
        slope = cubic_interp(knots, data; NATURAL...)(x; deriv = DerivOp(1))
        dtarget = cotangent / slope
        du .-= cubic_adjoint(knots, [x]; NATURAL...)([dtarget])
        return NoRData(), NoRData(), NoRData(), dtarget
    end
    return zero_fcodual(x), spline_root_pullback
end

end
