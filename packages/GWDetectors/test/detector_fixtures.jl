struct FixtureVersions
    astropy::String
    bilby::String
    numpy::String
end

struct GmstReference
    gps::Float64
    wrapped::Float64
    turns::Int
    unwrapped::Float64
end

struct ResponseReference
    name::String
    ra::Float64
    dec::Float64
    psi::Float64
    gmst::Float64
    plus::Float64
    cross::Float64
    delay::Float64
end

struct SkyReference
    ra::Float64
    dec::Float64
    psi::Float64
    geocent_time::Float64
end

struct BilbyReference
    strain::Vector{Vector{Float64}}
    delay::Float64
end

struct ProjectionReference
    name::String
    f::Vector{Float64}
    plus::Vector{Vector{Float64}}
    cross::Vector{Vector{Float64}}
    sky::SkyReference
    gmst_time::Float64
    start_time::Float64
    antenna::Vector{Float64}
    delay::Float64
    strain::Vector{Vector{Float64}}
    bilby::BilbyReference
end

JSON.@defaults struct DetectorFixtures
    schema_version::Int
    generator::String
    versions::FixtureVersions
    gmst::Vector{GmstReference}
    responses::Vector{ResponseReference}
    projections::Vector{ProjectionReference}
    lal_version::Union{Missing, String} = missing
end

complex_vector(v) = [complex(x[1], x[2]) for x in v]

sky_reference(s::SkyReference) = (; s.ra, s.dec, s.psi, s.geocent_time)
