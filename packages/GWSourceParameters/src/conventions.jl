"""
    Bilby()

The default [`source_parameters`](@ref) convention: a named tuple with bilby's names and units,
as accepted by [`CBCParameters`](@ref).
"""
struct Bilby end

"""
    Symbolic()

The convention of samples written in the usual symbols, such as `(; ℳ = 28.0, q = 0.8, χ₁ = 0.2)`.
Units and definitions are those of [`Bilby`](@ref); only the names differ.

| Symbols | bilby names |
|---|---|
| `m₁`, `m₂`, `ℳ`, `M` | `mass_1`, `mass_2`, `chirp_mass`, `total_mass` |
| `q`, `η` | `mass_ratio` (`m₂ / m₁ ≤ 1`), `symmetric_mass_ratio` |
| `χ₁`, `χ₂` | `chi_1`, `chi_2` |
| `a₁`, `a₂`, `θ₁`, `θ₂`, `ϕ₁₂`, `ϕ_JL` | `a_1`, `a_2`, `tilt_1`, `tilt_2`, `phi_12`, `phi_jl` |
| `Λ₁`, `Λ₂`, `e` | `lambda_1`, `lambda_2`, `eccentricity` |
| `d_L`, `z`, `θ_JN`, `ϕ_c` | `luminosity_distance`, `redshift`, `theta_jn`, `phase` |
| `α`, `δ`, `ψ`, `t_c` | `ra`, `dec`, `psi`, `geocent_time` |
"""
struct Symbolic end

"""
    Catalog()

The convention of event catalogs, such as draws of a GWDistributions `Population`. Units are those
of [`Bilby`](@ref) and other columns, such as the sky position, are ignored.

- Masses come from the first pair present among `detector_frame_mass_1/2`,
  `source_frame_mass_1/2` with `redshift`, and detector-frame `mass_1/2`.
- `spin_1z` and `spin_2z` are the aligned spins `chi_1` and `chi_2`. With a precessing spin column
  present they set that component's magnitude and tilt instead. They take precedence over the
  bilby columns.
- `theta_jn` falls back to `inclination`, then to face-on (`0`).
- `phase` is `coa_phase` if present and defaults to `0`.

Other spin, tide and eccentricity columns have their bilby names.
"""
struct Catalog end

"""
    source_parameters(θ::NamedTuple) -> CBCParameters
    source_parameters(convention, θ::NamedTuple) -> CBCParameters

Convert a sample to a checked compact binary, by default in the [`Bilby`](@ref) convention.

[`Bilby`](@ref) selects the source keys from a joint sample and ignores the others, such as sky position
and arrival time. Misspelled optional keys are ignored too; call the strict
`CBCParameters(θ)` on source-only inputs to detect them. `θ` is left unchanged. A symbolic spin,
tide or eccentricity key such as `χ₁` throws unless `θ` also has its bilby name: convert
the sample with [`convert_parameters`](@ref) or pass [`Symbolic`](@ref) as the convention.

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

# The symbols of `Symbolic` and the bilby names they stand for.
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

const SYMBOLIC_NAMES = NamedTuple{values(BILBY_NAMES)}(keys(BILBY_NAMES))

convention_names(::Type{Bilby}) = BILBY_NAMES
convention_names(::Type{Symbolic}) = SYMBOLIC_NAMES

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
    convert_parameters(convention, θ::NamedTuple) -> NamedTuple
    convert_parameters(convention)

Rename the keys of `θ` to those of `convention`, which is [`Bilby`](@ref)`()` or
[`Symbolic`](@ref)`()`. Unlike the method that takes `targets`, this one replaces keys and derives
nothing: values, their order and unrelated keys are unchanged. Names of both conventions can be
mixed in `θ`, and a sample already in `convention` is returned as it is.

Throws an `ArgumentError` when a parameter is given under both names, and for the symbols written
with `φ` (`\\varphi`) in place of `ϕ` (`\\phi`).

The one-argument form returns the conversion as a function. With a model that takes bilby samples,
`model ∘ convert_parameters(Bilby())` takes symbolic ones.

```julia
convert_parameters(Bilby(), (; ℳ = 28.0, q = 0.8, χ₁ = 0.2, α = 1.2))
# (chirp_mass = 28.0, mass_ratio = 0.8, chi_1 = 0.2, ra = 1.2)
```
"""
@generated function convert_parameters(::C, θ::NamedTuple{K}) where {C <:
    Union{Bilby, Symbolic}, K}
    for k in K
        haskey(BILBY_LOOKALIKES, k) || continue
        message = "unknown parameter `$k`, written with \\varphi; use `$(BILBY_LOOKALIKES[k])` (\\phi)"
        return :(throw(ArgumentError($message)))
    end
    table = convention_names(C)
    names = Tuple(get(table, k, k) for k in K)
    for (k, name) in zip(K, names)
        k !== name && name in K || continue
        message = "`$k` and `$name` are the same parameter; give one of them"
        return :(throw(ArgumentError($message)))
    end
    return :(NamedTuple{$names}(values(θ)))
end
convert_parameters(convention::Union{Bilby, Symbolic}) = Base.Fix1(
    convert_parameters,
    convention,
)

@generated function _check_symbols(::NamedTuple{K}) where {K}
    for k in K
        name = get(BILBY_NAMES, k, k)
        (k !== name && name in DEFAULTED_KEYS && !(name in K)) || continue
        message = "`$k` is not a bilby name and would be ignored; use `$name`, or convert the sample with `convert_parameters(Bilby(), θ)`"
        return :(throw(ArgumentError($message)))
    end
    return nothing
end

function source_parameters(::Bilby, θ::NamedTuple)
    _check_symbols(θ)
    names = filter(in(CBC_KEYS), keys(θ))
    return CBCParameters(NamedTuple{names}(θ))
end

source_parameters(::Symbolic, θ::NamedTuple) = source_parameters(
    Bilby(),
    convert_parameters(Bilby(), θ),
)

function _catalog_masses(θ::NamedTuple)
    if haskey(θ, :detector_frame_mass_1)
        return θ.detector_frame_mass_1, θ.detector_frame_mass_2
    elseif haskey(θ, :source_frame_mass_1)
        z = θ.redshift
        return detector_mass(θ.source_frame_mass_1, z),
            detector_mass(θ.source_frame_mass_2, z)
    end
    return θ.mass_1, θ.mass_2
end

function source_parameters(::Catalog, θ::NamedTuple)
    mass_1, mass_2 = _catalog_masses(θ)
    names = filter(in(DEFAULTED_KEYS), keys(θ))
    params = (;
        mass_1,
        mass_2,
        luminosity_distance = θ.luminosity_distance,
        theta_jn = get(θ, :theta_jn, get(θ, :inclination, 0.0)),
        phase = get(θ, :coa_phase, get(θ, :phase, 0.0)),
        NamedTuple{names}(θ)...,
    )
    precessing = any(in(PRECESSING_SPIN_KEYS), names)
    if haskey(θ, :spin_1z)
        spin = θ.spin_1z
        params = precessing ?
            merge(params, (; a_1 = abs(spin), tilt_1 = spin < 0 ? Float64(π) : 0.0)) :
            merge(params, (; chi_1 = spin))
    end
    if haskey(θ, :spin_2z)
        spin = θ.spin_2z
        params = precessing ?
            merge(params, (; a_2 = abs(spin), tilt_2 = spin < 0 ? Float64(π) : 0.0)) :
            merge(params, (; chi_2 = spin))
    end
    return source_parameters(Bilby(), params)
end
