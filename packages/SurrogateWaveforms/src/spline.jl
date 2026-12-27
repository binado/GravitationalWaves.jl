# Natural cubic splines through fixed knots, extended beyond them by the end cubics. Reverse-mode
# backends take their derivatives from rules that treat the knots as constants: they are model data.
const NATURAL = (; bc = ZeroCurvBC(), extrap = ExtendExtrap())

"""
    spline_columns(t_out, t_in, Y) -> Matrix

Natural cubic spline of every column of `Y` (real or complex, one row per knot `t_in`), evaluated at
`t_out`.
"""
function spline_columns(t_out::Vector, t_in::Vector{Float64}, Y::Matrix)
    spline = cubic_interp(t_in, Series(Y); NATURAL...)
    out = Matrix{promote_type(eltype(Y), eltype(t_out))}(undef, length(t_out), size(Y, 2))
    spline(collect(eachcol(out)), t_out)
    return out
end

"""
    spline_root(t, u, target)

First time at which the natural cubic spline of `u` over the knots `t` reaches `target`. Throws an
`ArgumentError` if no knot lies above `target`.
"""
function spline_root(t::Vector{Float64}, u::Vector, target)
    i = findfirst(>(target), u)
    i === nothing && throw(ArgumentError("the spline does not reach $target"))
    i == firstindex(u) && throw(ArgumentError("the spline starts above $target"))
    spline = cubic_interp(t, u; NATURAL...)
    # Newton steps from the linear interpolation between the knots around the root. Their number is
    # fixed so that the last ones carry the derivatives.
    x = t[i - 1] + (target - u[i - 1]) * (t[i] - t[i - 1]) / (u[i] - u[i - 1])
    for _ in 1:6
        x -= (spline(x) - target) / spline(x; deriv = DerivOp(1))
    end
    return x
end
