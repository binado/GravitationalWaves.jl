"""
    require(condition::Bool, message::AbstractString)
    require(condition::Bool, exception, args...)

Throw unless `condition` holds. The first form throws `ArgumentError(message)`; the second throws
`exception(args...)`, which is built only on failure. Every host-side physical check goes through
this function.

Loading Reactant makes it a no-op for traced conditions, whose value is unknown while compiling.
Check concrete values on the host before compiling. Combine conditions with `&` and `|`, because
`&&` and `||` fail on traced values.
"""
function require(condition::Bool, message::AbstractString)
    condition || throw(ArgumentError(message))
    return nothing
end

function require(condition::Bool, exception::E, args::Vararg{Any, N}) where {E, N}
    condition || throw(exception(args...))
    return nothing
end

_invalid(name, rule, value) = ArgumentError("`$name` must be $rule, got $value")

# ForwardDiff breaks comparison ties with the partials, so `x >= 0` can fail for a dual number of
# value zero. These bounds compare with the neighbouring float instead: they are exact for
# floating-point numbers and depend only on the value of a dual number.
_positive(x::Number) = x >= nextfloat(0.0)
_nonnegative(x::Number) = x > prevfloat(0.0)
_at_most_one(x::Number) = x < 1 + eps(float(typeof(x)))
_below_one(x::Number) = x <= 1 - eps(float(typeof(x))) / 2

_require_finite(name, x) = require(isfinite(x), _invalid, name, "finite", x)
function _require_positive(name, x)
    _require_finite(name, x)
    return require(_positive(x), _invalid, name, "positive", x)
end
function _require_nonnegative(name, x)
    _require_finite(name, x)
    return require(_nonnegative(x), _invalid, name, "nonnegative", x)
end
