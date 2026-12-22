using DynamicQuantities: AbstractQuantity, AbstractRealQuantity

const _Quantities = Union{AbstractQuantity, AbstractRealQuantity}

# `x` in `units` when the caller's `H₀` is a quantity, else the plain number.
_attach_units(x, units, _) = x
_attach_units(x, units, ::_Quantities) = x * units

"""
    _log_gw_em_ratio(z, xi_0, xi_n)

Log of the modified-propagation GW-to-EM luminosity-distance ratio
`xi_0 + (1 - xi_0) (1 + z)^(-xi_n)`; identically 0 for `xi_0 = 1`.
"""
function _log_gw_em_ratio(z::Real, xi_0::Real, xi_n::Real)
    return log(xi_0 + (1 - xi_0) * exp(-(xi_n * log1p(z))))
end
