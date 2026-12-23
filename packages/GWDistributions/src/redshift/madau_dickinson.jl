using DynamicQuantities: ustrip
using Hubble: AbstractCosmology, CosmologySolution, comoving_volume_element

"""
    madau_dickinson_rate(z, γ, κ, z_peak, R₀ = 1)

Madau–Dickinson source-frame rate density,

    ψ(z) = R₀ C (1+z)^γ / (1 + ((1+z)/(1+z_p))^(γ+κ)),   C = 1 + (1+z_p)^(-(γ+κ)),

in Gpc⁻³ yr⁻¹ like the local merger rate `R₀`. With the default `R₀ = 1` it is the
dimensionless shape with `ψ(0) = 1`.
"""
function madau_dickinson_rate(z::Real, γ::Real, κ::Real, z_peak::Real, R₀::Real = 1.0)
    one_plus_z = 1 + z
    exponent = γ + κ
    normalization = 1 + (1 + z_peak)^(-exponent)
    return R₀ * (normalization * one_plus_z^γ / (1 + (one_plus_z / (1 + z_peak))^exponent))
end

# Total rate in Hz from `volume`, the all-sky dV_c/dz at `z` in Mpc³, and dz `weights`.
function _integrate_merger_rate(z, weights, merger_rate, volume)
    length(z) == length(weights) == length(merger_rate) ||
        throw(DimensionMismatch(
            "got $(length(z)) redshifts, $(length(weights)) weights and " *
                "$(length(merger_rate)) merger rates",
        ))
    return 1.0e-9 * sum(@. weights * merger_rate / (1 + z) * volume) / JULIAN_YEAR_SEC
end

"""
    total_merger_rate(z, weights, merger_rate, c::AbstractCosmology) -> Real

Total merger rate in mergers per second by quadrature over the nodes `z` with `weights`,
`1e-9 Σⱼ wⱼ ψ(zⱼ)/(1+zⱼ) dV_c/dz(zⱼ) / yr`, where `merger_rate` is `ψ` at `z` in
Gpc⁻³ yr⁻¹. The same quantity as `total_merger_rate(::RedshiftDistribution)` with no
distribution or table, and a plain number even when `c` carries units.
"""
function total_merger_rate(
    z::AbstractVector{<:Real},
    weights::AbstractVector{<:Real},
    merger_rate::AbstractVector{<:Real},
    c::AbstractCosmology,
)
    volume = @. 4π * comoving_volume_element(ustrip(c), z)
    return _integrate_merger_rate(z, weights, merger_rate, volume)
end

"""
    total_merger_rate(sol::CosmologySolution, weights, merger_rate) -> Real

Total merger rate in mergers per second by quadrature over the nodes `sol.grid`, reusing the
distances tabulated in `sol`. `weights` are for `dz`, including the Jacobian of any change of
variable, and `merger_rate` is `ψ` at the nodes in Gpc⁻³ yr⁻¹. The result is a plain number
even when `sol` carries units. `sol` must have its distance integral.

    sol = solve(cosmology(params); grid = z)
    total_merger_rate(sol, weights, source_frame_density(MadauDickinson(), z, params))
"""
function total_merger_rate(
    sol::CosmologySolution,
    weights::AbstractVector{<:Real},
    merger_rate::AbstractVector{<:Real},
)
    volume = 4π .* ustrip.(comoving_volume_element(sol))
    return _integrate_merger_rate(sol.grid, weights, merger_rate, volume)
end

"""
    MadauDickinson()

Madau–Dickinson source-frame rate model. [`source_frame_density`](@ref) reads
`γ`, `κ`, `z_peak` and optionally `R₀` (default 1) from `params`.

`R₀` is the local rate in Gpc⁻³ yr⁻¹. It accepts a plain number or a
DynamicQuantities quantity with the same dimensions, converted once per
redshift table. The rate is always a plain number in Gpc⁻³ yr⁻¹.

    RedshiftDistribution(MadauDickinson(); params)
"""
struct MadauDickinson <: AbstractSourceFrameDensity end

function source_frame_density(model::MadauDickinson, z::Real, params)
    return source_frame_density(_prepare_rate(model, params), z, params)
end

# The Madau–Dickinson rate with its amplitude already converted to Gpc⁻³ yr⁻¹.
struct _PreparedMadauDickinsonRate{T <: Real}
    R₀::T
end

function _prepare_rate(::MadauDickinson, params)
    # `R₀` is optional, so the former name would otherwise be ignored and leave `R₀ = 1`.
    haskey(params, :local_merger_rate) &&
        throw(ArgumentError("`local_merger_rate` is now called `R₀`"))
    amplitude = _to_unit(get(params, :R₀, 1.0), _RATE_UNIT)
    return _PreparedMadauDickinsonRate(amplitude)
end

function source_frame_density(p::_PreparedMadauDickinsonRate, z::Real, params)
    return madau_dickinson_rate(z, params.γ, params.κ, params.z_peak, p.R₀)
end
