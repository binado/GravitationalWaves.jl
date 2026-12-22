const AlignedGenerator = Union{TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3}
const NativeGenerator = Union{AlignedGenerator, XPGenerator}

# What a generator evaluates from one checked source. `T` is the element type of the source, which
# sets that of the output. `values` holds the source in the kernel precision, at least `Float64`,
# and `model` the derived values that do not depend on the frequency grid.
struct PreparedParameters{
    T,
    G <: AbstractWaveformGenerator{FrequencyDomain},
    P <: NamedTuple,
    M <: NamedTuple,
}
    generator::G
    values::P
    model::M

    function PreparedParameters{T}(generator::G, values::P, model::M) where {
        T,
        G <: AbstractWaveformGenerator{FrequencyDomain},
        P <: NamedTuple,
        M <: NamedTuple,
    }
        return new{T, G, P, M}(generator, values, model)
    end
end

"""
    waveform_parameters(generator, params)

Check `params` and compute the coefficients of the generator that do not depend on the frequency
grid. `params` is a `NamedTuple` with bilby's names and units, from which
`GWSourceParameters.source_parameters` selects the source keys, or a `CBCParameters`.

All models need a circular orbit. `IMRPhenomXP` and `IMRPhenomXPHM` take aligned or precessing
spins, which they convert at the reference frequency; the others need spins along the orbital
angular momentum. Exactly aligned `PrecessingSpins`, zero `Tides` and zero `Eccentric` orbits are
narrowed where the model drops them. Other values throw `ArgumentError`, as do sources outside the
range of the model. `IMRPhenomXAS_NRTidalv3` keeps the tides and reads absent ones as zero.

A prepared value is returned unchanged by the generator that made it and is an `ArgumentError`
for any other. Frequency grids and cutoffs are checked when the waveform is evaluated: before any
sample is written, a grid, a `maximum_frequency` or a model cutoff that does not exceed the
starting frequency throws `ArgumentError`. A valid grid above the cutoff or `maximum_frequency`
gives zeros.
"""
function waveform_parameters(g::NativeGenerator, params::NamedTuple)
    return waveform_parameters(g, source_parameters(params))
end

function waveform_parameters(g::AlignedGenerator, source::CBCParameters)
    check_generator(g)
    T, p = promote_parameters(aligned_values(g, source))
    values = promote_kernel_parameters(p)
    return PreparedParameters{T}(g, values, prepare_model(values, g))
end

function waveform_parameters(g::NativeGenerator, p::PreparedParameters)
    require(
        p.generator === g,
        "parameters were prepared for another generator; prepare them again from the source",
    )
    return p
end

function mode_angles(p::PreparedParameters, ::AlignedGenerator)
    return (p.values.theta_jn, zero(p.values.theta_jn))
end

# The coefficients are fixed at the reference frequency, or at the starting frequency instead.
function check_generator(g)
    require(g.reference_frequency >= 0, "reference frequency must not be negative")
    require(
        start_frequency(g, g.minimum_frequency) > 0,
        "minimum frequency must be positive",
    )
    return nothing
end

# The narrowing constructors reject every nonzero component they would drop.
function aligned_values(g, source::CBCParameters)
    spins = AlignedSpins(source.spins)
    QuasiCircular(source.orbit)
    values = (;
        source.mass_1,
        source.mass_2,
        source.luminosity_distance,
        source.theta_jn,
        source.phase,
        spins.chi_1,
        spins.chi_2,
    )
    if supports_tides(g)
        return merge(values, tidal_values(source.tides, zero(source.mass_1)))
    end
    NoTides(source.tides)
    return values
end

tidal_values(::NoTides, z) = (; lambda_1 = z, lambda_2 = z)
tidal_values(tides::Tides, z) = (; tides.lambda_1, tides.lambda_2)
