using DynamicQuantities:
    @us_str,
    AbstractQuantity,
    AbstractRealQuantity,
    AbstractSymbolicDimensions,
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
Any other quantity is converted, and wrong dimensions throw a `DimensionError`.
"""
_to_unit(x, unit) = x

function _to_unit(x::Union{AbstractQuantity, AbstractRealQuantity}, unit)
    # Comparing expanded with symbolic dimensions is an error in DynamicQuantities.
    if dimension(x) isa AbstractSymbolicDimensions && dimension(x) == dimension(unit)
        # The factor is one. It gives both branches the same number type.
        return ustrip(x) * one(ustrip(unit))
    end
    return ustrip(uconvert(unit, x))
end

_is_quantity(x) = false
_is_quantity(::UnionAbstractQuantity) = true
