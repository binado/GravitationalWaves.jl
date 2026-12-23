"""
    Bilby()

The default [`source_parameters`](@ref) convention: a named tuple with bilby's names and units,
as accepted by [`CBCParameters`](@ref).
"""
struct Bilby end

"""
    source_parameters(θ::NamedTuple) -> CBCParameters
    source_parameters(convention, θ::NamedTuple) -> CBCParameters

Convert a sample to a checked compact binary, by default in the [`Bilby`](@ref) convention.

`Bilby` selects the source keys from a joint sample and ignores the others, such as sky position
and arrival time. Misspelled optional keys are ignored too; call the strict
`CBCParameters(θ)` on source-only inputs to detect them. `θ` is left unchanged. A symbolic spin,
tide or eccentricity key such as `χ₁` throws unless `θ` also has its bilby name: translate the
sample with [`to_bilby`](@ref) first.

Add a convention by defining a method on a type you own, which can carry context such as a
cosmology:

```julia
struct LogDistance end

function GWSourceParameters.source_parameters(::LogDistance, θ::NamedTuple)
    return CBCParameters(;
        chirp_mass = θ.Mc, mass_ratio = θ.q,
        luminosity_distance = exp(θ.log_distance),
        theta_jn = acos(θ.cos_inclination), phase = θ.phase,
        chi_1 = θ.χ₁, chi_2 = θ.χ₂,
    )
end
```
"""
source_parameters(θ::NamedTuple) = source_parameters(Bilby(), θ)

# Symbols accepted by `to_bilby` and the bilby names they stand for.
const BILBY_NAMES = (;
    m₁ = :mass_1,
    m₂ = :mass_2,
    ℳ = :chirp_mass,
    M = :total_mass,
    q = :mass_ratio,
    η = :symmetric_mass_ratio,
    χ₁ = :chi_1,
    χ₂ = :chi_2,
    a₁ = :a_1,
    a₂ = :a_2,
    θ₁ = :tilt_1,
    θ₂ = :tilt_2,
    ϕ₁₂ = :phi_12,
    ϕ_JL = :phi_jl,
    Λ₁ = :lambda_1,
    Λ₂ = :lambda_2,
    e = :eccentricity,
    d_L = :luminosity_distance,
    z = :redshift,
    θ_JN = :theta_jn,
    ϕ_c = :phase,
    α = :ra,
    δ = :dec,
    ψ = :psi,
    t_c = :geocent_time,
)

# `φ` (`\varphi`) and `ϕ` (`\phi`) are different identifiers that look alike in many fonts.
const BILBY_LOOKALIKES = (; φ₁₂ = :ϕ₁₂, φ_JL = :ϕ_JL, φ_c = :ϕ_c)

# Keys that default to zero when absent, so dropping their symbol would go unnoticed.
const DEFAULTED_KEYS = (
    ALIGNED_SPIN_KEYS...,
    PRECESSING_SPIN_KEYS...,
    TIDAL_KEYS...,
    ORBIT_KEYS...,
)

"""
    to_bilby(θ::NamedTuple) -> NamedTuple

Rename the symbolic keys of a sample to bilby's names. Values, their order and all other keys are
unchanged, so bilby names can be mixed in and a bilby sample is returned as it is.

| Symbols | bilby names |
|---|---|
| `m₁`, `m₂`, `ℳ`, `M` | `mass_1`, `mass_2`, `chirp_mass`, `total_mass` |
| `q`, `η` | `mass_ratio` (`m₂ / m₁ ≤ 1`), `symmetric_mass_ratio` |
| `χ₁`, `χ₂` | `chi_1`, `chi_2` |
| `a₁`, `a₂`, `θ₁`, `θ₂`, `ϕ₁₂`, `ϕ_JL` | `a_1`, `a_2`, `tilt_1`, `tilt_2`, `phi_12`, `phi_jl` |
| `Λ₁`, `Λ₂`, `e` | `lambda_1`, `lambda_2`, `eccentricity` |
| `d_L`, `z`, `θ_JN`, `ϕ_c` | `luminosity_distance`, `redshift`, `theta_jn`, `phase` |
| `α`, `δ`, `ψ`, `t_c` | `ra`, `dec`, `psi`, `geocent_time` |

The angles use `ϕ` (`\\phi`); the lookalike `φ` (`\\varphi`) throws an `ArgumentError`, and so does
giving a parameter under both names.

Translate the whole sample once, before anything reads it. With a model that takes bilby samples,
`model ∘ to_bilby` takes symbolic ones.

```julia
to_bilby((; ℳ = 28.0, q = 0.8, χ₁ = 0.2, α = 1.2))
# (chirp_mass = 28.0, mass_ratio = 0.8, chi_1 = 0.2, ra = 1.2)
```
"""
@generated function to_bilby(θ::NamedTuple{K}) where {K}
    for k in K
        haskey(BILBY_LOOKALIKES, k) || continue
        message = "unknown parameter `$k`, written with \\varphi; use `$(BILBY_LOOKALIKES[k])` (\\phi)"
        return :(throw(ArgumentError($message)))
    end
    names = Tuple(get(BILBY_NAMES, k, k) for k in K)
    for (k, name) in zip(K, names)
        k !== name && name in K || continue
        message = "`$k` and `$name` are the same parameter; give one of them"
        return :(throw(ArgumentError($message)))
    end
    return :(NamedTuple{$names}(values(θ)))
end

@generated function _check_symbols(::NamedTuple{K}) where {K}
    for k in K
        name = get(BILBY_NAMES, k, k)
        (k !== name && name in DEFAULTED_KEYS && !(name in K)) || continue
        message = "`$k` is not a bilby name and would be ignored; translate the sample with `to_bilby` (`$name`)"
        return :(throw(ArgumentError($message)))
    end
    return nothing
end

function source_parameters(::Bilby, θ::NamedTuple)
    _check_symbols(θ)
    names = filter(in(CBC_KEYS), keys(θ))
    return CBCParameters(NamedTuple{names}(θ))
end
