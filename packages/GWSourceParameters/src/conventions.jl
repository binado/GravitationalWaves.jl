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
`CBCParameters(θ)` on source-only inputs to detect them. `θ` is left unchanged.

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

function source_parameters(::Bilby, θ::NamedTuple)
    names = filter(in(CBC_KEYS), keys(θ))
    return CBCParameters(NamedTuple{names}(θ))
end
