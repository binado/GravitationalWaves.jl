"""
    PySEOBNRGenerator(; fmin = 20.0, fref = fmin, modes = ((2, 2),), settings...)

`SEOBNRv5HM` evaluated by the Python package `pyseobnr`: aligned-spin binary black holes.

`modes` are the positive-`m` modes to compute; their negative-`m` partners are returned too. `settings`
go to `pyseobnr.generate_waveform.GenerateWaveform`, for example `rtol_ode` and `atol_ode`.

The orbit is integrated from the start (`postadiabatic = false`), while upstream by default uses a
postadiabatic approximation of the early inspiral. Pass `postadiabatic = true` for the latter.

Only `hphc(params, g; dt)` and `spherical_modes(params, g; dt)` are available, on upstream's own time
grid without its trailing zeros. Time zero is the peak of all requested modes together.
"""
struct PySEOBNRGenerator{M <: Tuple, S <: NamedTuple} <:
    HigherModesWaveformGenerator{TimeDomain}
    model::Py
    fmin::Float64
    fref::Float64
    modes::M
    settings::S
end

function PySEOBNRGenerator(;
    fmin::Real = 20.0,
    fref::Real = fmin,
    modes = ((2, 2),),
    postadiabatic::Bool = false,
    settings...,
)
    0 < fmin <= fref || throw(ArgumentError("expected 0 < fmin ≤ fref"))
    model = pyimport("pyseobnr.generate_waveform").GenerateWaveform
    options = merge((; postadiabatic), NamedTuple(settings))
    return PySEOBNRGenerator(model, Float64(fmin), Float64(fref), Tuple(modes), options)
end

approximant(::PySEOBNRGenerator) = "SEOBNRv5HM"
fmin(g::PySEOBNRGenerator) = g.fmin
fmax(::PySEOBNRGenerator) = nothing
fref(g::PySEOBNRGenerator) = g.fref
spin_support(::PySEOBNRGenerator) = :aligned
isdifferentiable(::PySEOBNRGenerator) = false
mode_angles(p, ::PySEOBNRGenerator) = (p.source.theta_jn, π / 2 - p.source.phase)

# A checked source, valid only for the generator it was checked for.
struct PreparedSource{G <: PySEOBNRGenerator, C <: CBCParameters}
    generator::G
    source::C
end

function waveform_parameters(g::PySEOBNRGenerator, params::NamedTuple)
    return waveform_parameters(g, source_parameters(params))
end
function waveform_parameters(g::PySEOBNRGenerator, p::PreparedSource)
    require(
        p.generator === g,
        "parameters were prepared for another generator; prepare them again from the source",
    )
    return p
end
function waveform_parameters(g::PySEOBNRGenerator, source::CBCParameters)
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    AlignedSpins(source.spins)
    return PreparedSource(g, source)
end

function spherical_modes(params, g::PySEOBNRGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    source = waveform_parameters(g, params).source
    spins = AlignedSpins(source.spins)
    input = pydict(;
        mass1 = source.mass_1,
        mass2 = source.mass_2,
        spin1z = spins.chi_1,
        spin2z = spins.chi_2,
        distance = source.luminosity_distance,
        f22_start = g.fmin,
        f_ref = g.fref,
        deltaT = dt,
        mode_array = pylist(g.modes),
        approximant = "SEOBNRv5HM",
        g.settings...,
    )
    times, upstream = g.model(input).generate_td_modes()
    mode_indices = Tuple((l, s * m) for (l, m) in g.modes for s in (1, -1))
    modes = stack(pyconvert(Vector{ComplexF64}, upstream[label]) for label in mode_indices)
    n = findlast(!iszero, abs.(modes[:, 1]))
    t = range(pyconvert(Float64, times[0]); step = dt, length = n)
    return (; t, mode_indices, modes = modes[1:n, :])
end
