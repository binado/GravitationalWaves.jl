# Two kinds of derivatives are kept apart: those with respect to the binary parameters travel as
# ForwardDiff numbers, and those with respect to time as `Jet`s around them. ForwardDiff numbers are
# never nested in one another, because the order of their tags is lost once a package is precompiled.

# Tag of the derivatives with respect to the masses and spins. ForwardDiff has no order for it, so
# nesting it with another tag is an error.
struct ParameterTag end

# Independent variables of an `N`-dimensional derivative at `x`.
function seed(x::SVector{N, V}) where {N, V <: Real}
    return ntuple(
        i -> ForwardDiff.Dual{ParameterTag}(x[i], ntuple(j -> V(i == j), Val(N))),
        Val(N),
    )
end

partial(y::Real, i) = ForwardDiff.partials(ParameterTag, y, i)

"""
    Jet(value, rate, acceleration)

A function of time at one instant: its value and first two derivatives, each of which may carry
derivatives with respect to the binary parameters. Arithmetic follows the chain rule. Numbers that do
not depend on time are converted with `Jet{T}(x)`.
"""
struct Jet{T <: Real} <: Real
    value::T
    rate::T
    acceleration::T
end
Jet{T}(x::Real) where {T <: Real} = Jet{T}(T(x), zero(T), zero(T))
Jet{T}(x::Jet{T}) where {T <: Real} = x

function Base.promote_rule(::Type{Jet{T}}, ::Type{S}) where {T <: Real, S <:
    Union{AbstractFloat, Integer, Rational}}
    return Jet{T}
end
Base.float(x::Jet) = x
Base.iszero(x::Jet) = iszero(x.value) && iszero(x.rate) && iszero(x.acceleration)

# `f(x)` from the value and first two derivatives of `f` at the value of `x`.
chain(x::Jet, y, dy, d2y) = Jet(y, dy * x.rate, dy * x.acceleration + d2y * x.rate^2)

Base.:<(x::Jet{T}, y::Jet{T}) where {T <: Real} = x.value < y.value
Base.:<=(x::Jet{T}, y::Jet{T}) where {T <: Real} = x.value <= y.value
Base.:-(x::Jet) = Jet(-x.value, -x.rate, -x.acceleration)
function Base.:+(x::Jet{T}, y::Jet{T}) where {T <: Real}
    return Jet(x.value + y.value, x.rate + y.rate, x.acceleration + y.acceleration)
end
Base.:-(x::Jet{T}, y::Jet{T}) where {T <: Real} = x + (-y)
function Base.:*(x::Jet{T}, y::Jet{T}) where {T <: Real}
    return Jet(
        x.value * y.value,
        x.rate * y.value + x.value * y.rate,
        x.acceleration * y.value + 2 * x.rate * y.rate + x.value * y.acceleration,
    )
end
Base.:/(x::Jet{T}, y::Jet{T}) where {T <: Real} = x * inv(y)
# By multiplication, since the general rule divides by `x`, and circular orbits have zero radial momentum.
function Base.:^(x::Jet, n::Integer)
    return n < 0 ? inv(Base.power_by_squaring(x, -n)) : Base.power_by_squaring(x, n)
end
Base.:^(x::Jet{T}, y::Jet{T}) where {T <: Real} = exp(y * log(x))

function Base.inv(x::Jet)
    y = inv(x.value)
    return chain(x, y, -y^2, 2 * y^3)
end
function Base.exp(x::Jet)
    y = exp(x.value)
    return chain(x, y, y, y)
end
function Base.log(x::Jet)
    slope = inv(x.value)
    return chain(x, log(x.value), slope, -slope^2)
end
function Base.sqrt(x::Jet)
    y = sqrt(x.value)
    slope = inv(2 * y)
    return chain(x, y, slope, -slope / (2 * x.value))
end
function Base.cbrt(x::Jet)
    y = cbrt(x.value)
    slope = y / (3 * x.value)
    return chain(x, y, slope, -2 * slope / (3 * x.value))
end

# The same for analytic functions of a complex variable.
value(z::Complex{<:Jet}) = complex(real(z).value, imag(z).value)
function chain(z::Complex{<:Jet}, y, dy, d2y)
    rate = complex(real(z).rate, imag(z).rate)
    acceleration = complex(real(z).acceleration, imag(z).acceleration)
    dw, d2w = dy * rate, dy * acceleration + d2y * rate^2
    return complex(Jet(real(y), real(dw), real(d2w)), Jet(imag(y), imag(dw), imag(d2w)))
end
function Base.log(z::Complex{<:Jet})
    slope = inv(value(z))
    return chain(z, log(value(z)), slope, -slope^2)
end

# Apply `f` to every real number in `x`.
map_reals(f, x::Real) = f(x)
map_reals(f, x::Complex) = complex(f(real(x)), f(imag(x)))
map_reals(f, x::Union{Tuple, NamedTuple, AbstractArray}) = map(Base.Fix1(map_reals, f), x)

# The value of a number without its derivatives.
primal(x::Real) = x
primal(x::ForwardDiff.Dual) = primal(ForwardDiff.value(x))
primal(x) = map_reals(primal, x)
