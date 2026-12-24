"""
    _log_gw_em_ratio(z, Ξ₀, Ξₙ)

Log of the modified-propagation GW-to-EM luminosity-distance ratio
`Ξ₀ + (1 - Ξ₀) (1 + z)^(-Ξₙ)`; identically 0 for `Ξ₀ = 1`.
"""
function _log_gw_em_ratio(z::Real, Ξ₀::Real, Ξₙ::Real)
    return log(Ξ₀ + (1 - Ξ₀) * exp(-(Ξₙ * log1p(z))))
end
