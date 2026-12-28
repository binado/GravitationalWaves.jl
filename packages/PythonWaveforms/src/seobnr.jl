"""
    PySEOBNRGenerator(; fmin = 20.0, fref = fmin, modes = SEOBNR_MODES, settings...)

`SEOBNRv5HM` evaluated by the Python package `pyseobnr`: aligned-spin binary black holes.

`modes` are the positive-`m` modes to compute; their negative-`m` partners are returned too. The default
is upstream's: (2, 2), (2, 1), (3, 3), (3, 2), (4, 4) and (4, 3). `settings` go to `pyseobnr.generate_waveform.GenerateWaveform`, for example `rtol_ode` and `atol_ode`.

The orbit is integrated from the start (`postadiabatic = false`), while upstream by default uses a
postadiabatic approximation of the early inspiral. Pass `postadiabatic = true` for the latter.

Only `hphc(params, g; dt)` and `spherical_modes(params, g; dt)` are available, on upstream's own time
grid without its trailing zeros. Time zero is the peak of the (2, 2) amplitude, whatever the `modes`;
upstream puts it at the largest sample of the sum of all requested modes.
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
    modes = SEOBNR_MODES,
    postadiabatic::Bool = false,
    settings...,
)
    0 < fmin <= fref || throw(ArgumentError("expected 0 < fmin ≤ fref"))
    model = pyimport("pyseobnr.generate_waveform").GenerateWaveform
    options = merge((; postadiabatic), NamedTuple(settings))
    return PySEOBNRGenerator(model, Float64(fmin), Float64(fref), Tuple(modes), options)
end

const SEOBNR_MODES = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3))

approximant(::PySEOBNRGenerator) = "SEOBNRv5HM"
fmin(g::PySEOBNRGenerator) = g.fmin
fmax(::PySEOBNRGenerator) = nothing
fref(g::PySEOBNRGenerator) = g.fref
spin_support(::PySEOBNRGenerator) = :aligned
isdifferentiable(::PySEOBNRGenerator) = false
mode_angles(p, ::PySEOBNRGenerator) = (p.theta_jn, π / 2 - p.phase)

# The checked source.
function waveform_parameters(g::PySEOBNRGenerator, params::NamedTuple)
    return waveform_parameters(g, CBCParameters(Bilby(), params))
end
function waveform_parameters(g::PySEOBNRGenerator, source::CBCParameters)
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    AlignedSpins(source.spins)
    return source
end

# Steps from the first sample to the vertex of the parabola through the largest one and its neighbours.
function peak_offset(amplitude)
    i = argmax(amplitude)
    before, peak, after = amplitude[(i - 1):(i + 1)]
    return i - 1 + (before - after) / (2 * (before - 2 * peak + after))
end

function spherical_modes(params, g::PySEOBNRGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    source = waveform_parameters(g, params)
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
        # Upstream needs (2, 2) to align the waveform.
        mode_array = pylist(union(((2, 2),), g.modes)),
        approximant = "SEOBNRv5HM",
        g.settings...,
    )
    _, upstream = g.model(input).generate_td_modes()
    mode_indices = Tuple((l, s * m) for (l, m) in g.modes for s in (1, -1))
    modes = stack(pyconvert(Vector{ComplexF64}, upstream[label]) for label in mode_indices)
    amplitude = abs.(pyconvert(Vector{ComplexF64}, upstream[(2, 2)]))
    n = findlast(!iszero, amplitude)
    t = range(-dt * peak_offset(amplitude); step = dt, length = n)
    return (; t, mode_indices, modes = modes[1:n, :])
end
