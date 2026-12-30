using DynamicQuantities: ustrip
using Hubble: CosmologySolution, comoving_volume_element

"""
    madau_dickinson_rate(z, γ, κ, zₚ, R₀ = 1)

Madau–Dickinson source-frame rate density,

    ψ(z) = R₀ C (1+z)^γ / (1 + ((1+z)/(1+z_p))^(γ+κ)),   C = 1 + (1+z_p)^(-(γ+κ)),

in Gpc⁻³ yr⁻¹ like the local merger rate `R₀`. With the default `R₀ = 1` it is the
dimensionless shape with `ψ(0) = 1`.
"""
function madau_dickinson_rate(z::Real, γ::Real, κ::Real, zₚ::Real, R₀::Real = 1.0)
    one_plus_z = 1 + z
    exponent = γ + κ
    normalization = 1 + (1 + zₚ)^(-exponent)
    return R₀ * (normalization * one_plus_z^γ / (1 + (one_plus_z / (1 + zₚ))^exponent))
end

# Total rate in Hz from `volume`, the all-sky dV_c/dz at `z` in Mpc³, and dz `weights`.
function _integrate_merger_rate(z, weights, merger_rate, volume)
    length(z) == length(weights) == length(merger_rate) ||
        throw(DimensionMismatch(
            "got $(length(z)) redshifts, $(length(weights)) weights and " *
                "$(length(merger_rate)) merger rates",
        ))
    _check_plain_rates(merger_rate)
    return 1.0e-9 *
        sum(@. weights * _differential_merger_rate(z, merger_rate, volume)) /
        JULIAN_YEAR_SEC
end

"""
    observer_merger_rate(sol::CosmologySolution, weights, merger_rate) -> Real

Total merger rate in mergers per second by quadrature over the nodes `sol.grid`,
`1e-9 Σⱼ wⱼ ψ(zⱼ)/(1+zⱼ) dV_c/dz(zⱼ) / yr`, reusing the distances tabulated in `sol`.
`weights` are for `dz`, including the Jacobian of any change of variable, and `merger_rate`
is `ψ` at the nodes in Gpc⁻³ yr⁻¹. The result is a plain number even when `sol` carries
units. `sol` must have its distance integral.

    sol = Hubble.solve(cosmology; grid = z)
    observer_merger_rate(sol, weights, rate_density.(rate, z))
"""
function observer_merger_rate(
    sol::CosmologySolution,
    weights::AbstractVector{<:Real},
    merger_rate::AbstractVector{<:Real},
)
    volume = 4π .* ustrip.(comoving_volume_element(sol))
    return _integrate_merger_rate(sol.grid, weights, merger_rate, volume)
end

"""
    MadauDickinson(; γ, κ, zₚ, R₀ = 1.0)

Madau–Dickinson source-frame rate, evaluated with [`rate_density`](@ref). See
[`madau_dickinson_rate`](@ref) for the formula.

`R₀` is the local rate in Gpc⁻³ yr⁻¹. It accepts a plain number or a DynamicQuantities
quantity with the same dimensions, which is converted here. The rate is always a plain
number.

    MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
"""
struct MadauDickinson{T <: Real} <: AbstractRateDensity
    γ::T
    κ::T
    zₚ::T
    R₀::T
end

function MadauDickinson(; γ::Real, κ::Real, zₚ::Real, R₀::_RealOrQuantity = 1.0)
    return MadauDickinson(promote(
        float(γ),
        float(κ),
        float(zₚ),
        float(_to_unit(R₀, _RATE_UNIT)),
    )...)
end

rate_density(r::MadauDickinson, z::Real) = madau_dickinson_rate(z, r.γ, r.κ, r.zₚ, r.R₀)
