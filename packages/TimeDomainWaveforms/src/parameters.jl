# Everything an evaluation takes from the source: the viewing angles, and the calibrated model with
# its start time and reference phase. `harmonics` holds the coefficients of the subdominant modes.
struct PreparedParameters{G <: PhenomTGenerator, T <: Number, M <: NamedTuple, H <: Tuple}
    generator::G
    theta_jn::T
    phase::T
    model::M
    harmonics::H
end

"""
    waveform_parameters(generator::Union{IMRPhenomT, IMRPhenomTHM}, params)

Check `params` and compute every model value that does not depend on the time grid. `params` is a
`NamedTuple` with bilby's names and units, from which `GWSourceParameters.source_parameters` selects
the source keys, or a `CBCParameters`.

Throws `ArgumentError` for in-plane spins, nonzero tides or eccentricity, and when the generator's
minimum or reference frequency lies above the peak frequency of the binary. Time grids and `dt` are
checked at evaluation.

A prepared value is returned unchanged by the generator that made it and is an `ArgumentError`
for any other.
"""
function waveform_parameters(g::PhenomTGenerator, params::NamedTuple)
    return waveform_parameters(g, source_parameters(params))
end

function waveform_parameters(g::PhenomTGenerator, source::CBCParameters)
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    m = model(source, AlignedSpins(source.spins), g)
    return PreparedParameters(g, source.theta_jn, source.phase, m, harmonic_models(m, g))
end

function waveform_parameters(g::PhenomTGenerator, p::PreparedParameters)
    require(
        p.generator === g,
        "parameters were prepared for another generator; prepare them again from the source",
    )
    return p
end

function model(source, spins, g)
    m1, m2 = source.mass_1, source.mass_2
    chi1, chi2 = spins.chi_1, spins.chi_2
    mass = m1 + m2
    seconds = mass * MTSUN_SI
    scale = mass * 1476.6250380501247 / (source.luminosity_distance * 1.0e6 * PC_SI)
    delta = (m1 - m2) / mass
    eta = (1 - delta^2) / 4
    S = (m1^2 * chi1 + m2^2 * chi2) / (m1^2 + m2^2)
    args = (eta, S, chi1 - chi2, delta)
    qnm = remnant(m1, m2, chi1, chi2)
    ph = phase_model(args, chi1, chi2, qnm)
    amp = amplitude_model(args, chi1, chi2, qnm, ph)
    start = time_at_frequency(2pi * seconds * g.minimum_frequency, ph)
    ref = g.reference_frequency == g.minimum_frequency ?
        start :
        time_at_frequency(2pi * seconds * g.reference_frequency, ph)
    return (;
        args,
        chi1,
        chi2,
        qnm,
        seconds,
        scale,
        ph,
        amp,
        start,
        offset = phase(ref, ph),
    )
end

# Coefficients in the order of `mode_labels`. Odd-m modes vanish for equal bodies, where their
# complex phase is undefined, so they have none.
harmonic_models(m, ::IMRPhenomT) = ()
function harmonic_models(m, ::IMRPhenomTHM)
    a4 = harmonic_model(m, Val(4))
    if m.args[4] < 1.0e-10 && abs(m.chi1 - m.chi2) < 1.0e-10
        return (nothing, nothing, a4, nothing)
    end
    return (
        harmonic_model(m, Val(1)),
        harmonic_model(m, Val(3)),
        a4,
        harmonic_model(m, Val(5)),
    )
end
