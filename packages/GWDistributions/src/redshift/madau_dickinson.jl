using DynamicQuantities: ustrip
using Hubble: AbstractCosmology, comoving_volume_element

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
    return 1.0e-9 * sum(@. weights * merger_rate / (1 + z) * volume) / JULIAN_YEAR_SEC
end

"""
    madau_dickinson_source_frame_distribution(z; γ, κ, z_peak) -> Real

Madau–Dickinson shape `ψ` with `ψ(0) = 1`. The denominator exponent is `γ + κ`.
Equal to [`madau_dickinson_rate`](@ref)`(z, γ, κ, z_peak, 1)`.
"""
function madau_dickinson_source_frame_distribution(z::Real; γ::Real, κ::Real, z_peak::Real)
    return madau_dickinson_rate(z, γ, κ, z_peak, 1.0)
end

"""
    MadauDickinsonSourceFrame(; γ, κ, z_peak, R₀)
    MadauDickinsonSourceFrame(γ, κ, z_peak, R₀)

Madau–Dickinson source frame, including the local merger rate `R₀`. `R₀` is a plain number
in Gpc⁻³ yr⁻¹ or a DynamicQuantities quantity with the same dimensions, converted once here
and stored as a plain number. Other dimensions throw a `DimensionError`.
[`source_frame_distribution`](@ref) is `(1e-9 · R₀ / yr) · ψ(z)` in events s⁻¹ Mpc⁻³,
so a detector-frame table built from it has an events/sec [`normalizer`](@ref).

These calls are equivalent:

    MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, z_peak = 2.0, R₀ = 17.0)

    using DynamicQuantities
    R₀ = 17.0us"Constants.Gpc^-3 * yr^-1"
    MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, z_peak = 2.0, R₀)

Rates in other units and expanded inputs (`u"..."`) can round in the last digit.
"""
struct MadauDickinsonSourceFrame{Tγ <: Real, Tκ <: Real, Tz_peak <: Real, TR₀ <: Real} <:
    AbstractSourceFrame
    γ::Tγ
    κ::Tκ
    z_peak::Tz_peak
    R₀::TR₀
    function MadauDickinsonSourceFrame{Tγ, Tκ, Tz_peak, TR₀}(γ, κ, z_peak, R₀) where {Tγ <:
        Real, Tκ <: Real, Tz_peak <: Real, TR₀ <: Real}
        return new{Tγ, Tκ, Tz_peak, TR₀}(γ, κ, z_peak, _to_unit(R₀, _RATE_UNIT))
    end
end

function MadauDickinsonSourceFrame(γ::Real, κ::Real, z_peak::Real, R₀::_RealOrQuantity)
    rate = _to_unit(R₀, _RATE_UNIT)
    return MadauDickinsonSourceFrame{typeof(γ), typeof(κ), typeof(z_peak), typeof(rate)}(
        γ,
        κ,
        z_peak,
        rate,
    )
end

function MadauDickinsonSourceFrame(; γ::Real, κ::Real, z_peak::Real, R₀::_RealOrQuantity)
    γp, κp, z_peakp, R₀p = promote(γ, κ, z_peak, _to_unit(R₀, _RATE_UNIT))
    return MadauDickinsonSourceFrame(γp, κp, z_peakp, R₀p)
end

"""
    source_frame_distribution(model::MadauDickinsonSourceFrame, z) -> Real

Events s⁻¹ Mpc⁻³ at redshift `z`: `(1e-9 · R₀ / JULIAN_YEAR_SEC) · ψ(z)`, with
`ψ(0) = 1`. This is not [`source_frame_distribution(::RedshiftDistribution, z, params)`](@ref),
which stays in Gpc⁻³ yr⁻¹.
"""
function source_frame_distribution(model::MadauDickinsonSourceFrame, z::Real)
    shape = madau_dickinson_source_frame_distribution(
        z;
        γ = model.γ,
        κ = model.κ,
        z_peak = model.z_peak,
    )
    return (1.0e-9 * model.R₀ / JULIAN_YEAR_SEC) * shape
end

# Adapts the `params` NamedTuple to `madau_dickinson_rate`, converting the amplitude of the
# tuple it is given.
function _madau_dickinson_source_frame(z, params)
    prepared_rate = _prepare_rate(_madau_dickinson_source_frame, params)
    return prepared_rate(z, params)
end

# The Madau–Dickinson rate with its amplitude already converted to Gpc⁻³ yr⁻¹.
struct _PreparedMadauDickinsonRate{T <: Real}
    R₀::T
end

function _prepare_rate(::typeof(_madau_dickinson_source_frame), params)
    # `R₀` is optional, so the former name would otherwise be ignored and leave `R₀ = 1`.
    haskey(params, :local_merger_rate) &&
        throw(ArgumentError("`local_merger_rate` is now called `R₀`"))
    amplitude = _to_unit(get(params, :R₀, 1.0), _RATE_UNIT)
    return _PreparedMadauDickinsonRate(amplitude)
end

function (p::_PreparedMadauDickinsonRate)(z, params)
    return madau_dickinson_rate(z, params.γ, params.κ, params.z_peak, p.R₀)
end

"""
    MadauDickinsonRedshiftDistribution(; params, minimum_redshift = 0.0,
        maximum_redshift = 10.0, n_grid = 1000)

[`RedshiftDistribution`](@ref) whose rate is the Madau–Dickinson one, as built by
[`madau_dickinson_redshift_distribution`](@ref).
"""
const MadauDickinsonRedshiftDistribution = RedshiftDistribution{typeof(
    _madau_dickinson_source_frame,
)}

function (::Type{T})(; params::NamedTuple, kwargs...) where {T <:
    MadauDickinsonRedshiftDistribution}
    return RedshiftDistribution(;
        params,
        source_frame_distribution = _madau_dickinson_source_frame,
        kwargs...,
    )
end

"""
    madau_dickinson_redshift_distribution(; params, minimum_redshift = 0.0,
        maximum_redshift = 10.0, n_grid = 1000)

[`RedshiftDistribution`](@ref) for a Madau–Dickinson merger rate. `params` carries `γ`,
`κ`, `z_peak` and optionally `R₀` (default 1), on top of the cosmology keys.

`R₀` is a plain number in Gpc⁻³ yr⁻¹ or a DynamicQuantities quantity with the
same dimensions; other dimensions throw a `DimensionError`. It is converted once per table,
the distribution keeps `params` as given, and every result is a plain number. These
amplitudes are equivalent, up to rounding in the last digit:

    using DynamicQuantities
    R₀ = 17.0
    R₀ = 17.0us"Constants.Gpc^-3 * yr^-1"
    R₀ = 17.0e-9us"Constants.Mpc^-3 * yr^-1"
"""
function madau_dickinson_redshift_distribution(; params::NamedTuple, kwargs...)
    return MadauDickinsonRedshiftDistribution(; params, kwargs...)
end

"""
    madau_dickinson_time_delayed_redshift_distribution(; params, time_delay_distribution,
        n_delay_nodes = 48, maximum_formation_redshift = 20.0, minimum_redshift = 0.0,
        maximum_redshift = 10.0, n_grid = 1000)

Mergers delayed from a Madau–Dickinson *formation* rate; `R₀` stays the
merger rate at `z = 0`, given as a plain number in Gpc⁻³ yr⁻¹ or as a quantity, for example
`17.0us"Constants.Gpc^-3 * yr^-1"`. See [`madau_dickinson_redshift_distribution`](@ref) and
[`TimeDelayedRedshiftDistribution`](@ref).
"""
function madau_dickinson_time_delayed_redshift_distribution(;
    params::NamedTuple,
    time_delay_distribution,
    kwargs...,
)
    return TimeDelayedRedshiftDistribution(;
        params,
        source_frame_distribution = _madau_dickinson_source_frame,
        time_delay_distribution,
        kwargs...,
    )
end
