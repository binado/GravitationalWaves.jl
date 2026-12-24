# Physical coordinate domains are caller preconditions; only structure is checked.
function _check_coordinate_keys(p::NamedTuple, keys::Tuple)
    length(p) == length(keys) && all(k -> haskey(p, k), keys) ||
        throw(ArgumentError("expected exactly the coordinate keys $keys"))
    all(x -> x isa Number, values(p)) || throw(ArgumentError("coordinates must be Number"))
    return nothing
end

"""
    masses_from_chirp(p::NamedTuple)

Change `(; chirp_mass, mass_ratio)` to `(; mass_1, mass_2)`. Accepts exactly these
input keys in either order, with finite positive chirp mass and `0 < mass_ratio ≤ 1`.
These physical conditions are caller preconditions, not runtime checks.
The two-positional-argument method instead returns an ordinary tuple.

Loading ChangesOfVariables enables `with_logabsdet_jacobian(f, p)` for this method;
loading InverseFunctions registers [`chirp_and_ratio`](@ref)
as its inverse on this domain.
"""
function masses_from_chirp(p::NamedTuple)
    _check_coordinate_keys(p, (:chirp_mass, :mass_ratio))
    mass_1, mass_2 = masses_from_chirp(p.chirp_mass, p.mass_ratio)
    return (; mass_1, mass_2)
end

"""
    masses_from_total(p::NamedTuple)

Change `(; total_mass, mass_ratio)` to `(; mass_1, mass_2)`. Accepts exactly these
input keys in either order, with finite positive total mass and `0 < mass_ratio ≤ 1`.
These physical conditions are caller preconditions, not runtime checks.
The two-positional-argument method instead returns an ordinary tuple.

Loading ChangesOfVariables enables `with_logabsdet_jacobian(f, p)` for this method;
loading InverseFunctions registers [`total_and_ratio`](@ref)
as its inverse on this domain.
"""
function masses_from_total(p::NamedTuple)
    _check_coordinate_keys(p, (:total_mass, :mass_ratio))
    mass_1, mass_2 = masses_from_total(p.total_mass, p.mass_ratio)
    return (; mass_1, mass_2)
end

"""
    chirp_and_ratio(m₁, m₂) -> (chirp_mass, mass_ratio)
    chirp_and_ratio(p::NamedTuple)

Change component masses to chirp mass and mass ratio using the existing scalar
conversions. The NamedTuple method accepts exactly `mass_1` and `mass_2` in either
order, assumes finite `mass_1 ≥ mass_2 > 0`, and returns `(; chirp_mass, mass_ratio)`.
The positional method returns an ordinary tuple without structural validation.

The NamedTuple method supports ChangesOfVariables Jacobians and is the registered
InverseFunctions inverse of [`masses_from_chirp`](@ref).
"""
function chirp_and_ratio(m₁::Number, m₂::Number)
    return chirp_mass(m₁, m₂), mass_ratio(m₁, m₂)
end

function chirp_and_ratio(p::NamedTuple)
    _check_coordinate_keys(p, (:mass_1, :mass_2))
    ℳ, q = chirp_and_ratio(p.mass_1, p.mass_2)
    return (; chirp_mass = ℳ, mass_ratio = q)
end

"""
    total_and_ratio(m₁, m₂) -> (total_mass, mass_ratio)
    total_and_ratio(p::NamedTuple)

Change component masses to total mass and mass ratio using the existing scalar
conversions. The NamedTuple method accepts exactly `mass_1` and `mass_2` in either
order, assumes finite `mass_1 ≥ mass_2 > 0`, and returns `(; total_mass, mass_ratio)`.
The positional method returns an ordinary tuple without structural validation.

The NamedTuple method supports ChangesOfVariables Jacobians and is the registered
InverseFunctions inverse of [`masses_from_total`](@ref).
"""
function total_and_ratio(m₁::Number, m₂::Number)
    return total_mass(m₁, m₂), mass_ratio(m₁, m₂)
end

function total_and_ratio(p::NamedTuple)
    _check_coordinate_keys(p, (:mass_1, :mass_2))
    M, q = total_and_ratio(p.mass_1, p.mass_2)
    return (; total_mass = M, mass_ratio = q)
end
