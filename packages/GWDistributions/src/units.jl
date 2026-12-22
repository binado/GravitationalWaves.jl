using DynamicQuantities:
    @us_str,
    AbstractQuantity,
    AbstractRealQuantity,
    AbstractSymbolicDimensions,
    Quantity,
    UnionAbstractQuantity,
    dimension,
    uconvert,
    ustrip

# Internal units, which are also the units assumed for plain numbers.
const _MASS_UNIT = us"Constants.M_sun"
const _DELAY_UNIT = us"Gyr"
const _RATE_UNIT = us"Constants.Gpc^-3 * yr^-1"

# `RealQuantity` is already a `Real`; `Quantity` is only a `Number`.
const _RealOrQuantity = Union{Real, AbstractQuantity}

"""
    _to_unit(x, unit)

Plain number for `x` in the symbolic `unit`. Plain numbers pass through. A quantity already
in `unit` keeps its stored value exactly, because `uconvert` can round it in the last digit.
Any other quantity is multiplied by the `Float64` factor between the two units, so the
result does not depend on the range of its number type. Wrong dimensions throw a
`DimensionError`.
"""
_to_unit(x, unit) = x

function _to_unit(x::Union{AbstractQuantity, AbstractRealQuantity}, unit)
    # Comparing expanded with symbolic dimensions is an error in DynamicQuantities.
    if dimension(x) isa AbstractSymbolicDimensions && dimension(x) == dimension(unit)
        return ustrip(x)
    end
    # `uconvert` goes through SI. On `x` itself, a `Float32` rate would underflow and an
    # `Int` rate would throw an `InexactError`.
    factor = ustrip(uconvert(unit, Quantity(1.0, dimension(x))))
    return ustrip(x) * factor
end

_is_quantity(x) = false
_is_quantity(::UnionAbstractQuantity) = true

# Floating mass pairs use the same precision for symbolic and converted quantities.
_float_mass(x) = float(x)
_float_mass(x::Union{AbstractQuantity, AbstractRealQuantity}) = first(promote(
    _to_unit(x, _MASS_UNIT),
    1.0,
))
