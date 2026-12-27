const MSUN_IN_SECONDS = 4.925491025543576e-6
const SPEED_OF_LIGHT = 299792458.0
const PARSEC = 3.085677581491367e16

"""
    PyGWSurrogateGenerator(approximant; path, fref, fmin = 0, ℓmax, extrapolate = false)

`NRSur7dq4` or `NRSur7dq4v2` evaluated by the Python package `gwsurrogate`: precessing binary black
holes.

Load the upstream `gwsurrogate` model `approximant` ("NRSur7dq4" or "NRSur7dq4v2", or a `Symbol`)
from the existing HDF5 file `path`. `SurrogateWaveforms.data_path` gives the file that the Julia
package has cached. `ℓmax` defaults to the largest of the model.

Binaries beyond the trained range (`mass_1 / mass_2 ≤ 4`, spin magnitudes up to 0.8) throw an
`ArgumentError`, unless `extrapolate = true` allows `mass_1 / mass_2 ≤ 6` and any spin magnitude up
to 1. Upstream still warns when it extrapolates.
"""
struct PyGWSurrogateGenerator <: HigherModesWaveformGenerator{TimeDomain}
    model::Py
    name::String
    ℓmax::Int
    fref::Float64
    fmin::Float64
    extrapolate::Bool
end

function PyGWSurrogateGenerator(
    approximant::Union{Symbol, AbstractString};
    path::AbstractString,
    ℓmax::Union{Nothing, Integer} = nothing,
    fref::Real,
    fmin::Real = 0.0,
    extrapolate::Bool = false,
)
    name = String(approximant)
    name in ("NRSur7dq4", "NRSur7dq4v2") ||
        throw(ArgumentError("unsupported approximant $name"))
    largest = name == "NRSur7dq4" ? 4 : 5
    ell = something(ℓmax, largest)
    2 <= ell <= largest || throw(ArgumentError("ℓmax out of range"))
    fref >= fmin >= 0 || throw(ArgumentError("need fref >= fmin >= 0"))
    model = getproperty(pyimport("gwsurrogate.surrogate"), Symbol(name))
    return PyGWSurrogateGenerator(
        model(String(path)),
        name,
        Int(ell),
        Float64(fref),
        Float64(fmin),
        extrapolate,
    )
end

"""
    spherical_modes(t, params, generator::PyGWSurrogateGenerator)
    spherical_modes(params, generator::PyGWSurrogateGenerator; dt = nothing)

Return signed inertial modes in seconds and physical strain. `dt = nothing` keeps the native
model grid.

`params` is a named tuple with bilby's names or a `CBCParameters`. Spins refer to the reference
frequency of the generator. Precessing spins need `fref > 0`; aligned spins also accept `fref = 0`,
the start of the model. Tides and eccentricity must be zero.
"""
spherical_modes(
    t::AbstractVector{<:Real},
    params,
    g::PyGWSurrogateGenerator,
) = upstream_modes(waveform_parameters(g, params), g; times = t)
spherical_modes(params, g::PyGWSurrogateGenerator; dt = nothing) = upstream_modes(
    waveform_parameters(g, params),
    g;
    dt,
)

# `values` are the prepared upstream inputs; the time and strain scales are applied here only.
function upstream_modes(values, g; dt = nothing, times = nothing)
    tscale = MSUN_IN_SECONDS * values.total_mass
    ascale = tscale * SPEED_OF_LIGHT / (1.0e6 * values.luminosity_distance * PARSEC)
    upstream_times, upstream, _ = g.model(
        values.mass_ratio,
        numpy_array(values.spin_1),
        numpy_array(values.spin_2);
        f_low = g.fmin * tscale,
        f_ref = g.fref * tscale,
        ellMax = g.ℓmax,
        precessing_opts = pydict(; init_orbphase = 0.0),
        dt = isnothing(dt) ? nothing : dt / tscale,
        times = isnothing(times) ? nothing : numpy_array(times ./ tscale),
    )
    t = pyconvert(Vector{Float64}, upstream_times) .* tscale
    mode_indices = Tuple((l, m) for l in 2:g.ℓmax for m in -l:l)
    modes = stack(pyconvert(Vector{ComplexF64}, upstream[label]) for label in mode_indices)
    return (; t, mode_indices, modes = modes .* ascale)
end

numpy_array(x) = pyimport("numpy").array(pylist(x))

approximant(g::PyGWSurrogateGenerator) = g.name
fref(g::PyGWSurrogateGenerator) = g.fref
fmin(g::PyGWSurrogateGenerator) = g.fmin
fmax(::PyGWSurrogateGenerator) = nothing
spin_support(::PyGWSurrogateGenerator) = :precessing
isdifferentiable(::PyGWSurrogateGenerator) = false

# Preparation of CBC parameters: the only place where upstream's own conventions (heavier over
# lighter mass ratio, Cartesian spins in the LAL source frame) appear.

# Keys of the Cartesian interface this one replaces. They are not source keys, so the default
# convention would drop them silently and evaluate another binary.
const LEGACY_KEYS = (:spin_1, :spin_2, :inclination, :phi_ref, :init_quat, :init_orbphase)

# Upstream inputs of one binary.
function waveform_parameters(g::PyGWSurrogateGenerator, params::NamedTuple)
    for name in LEGACY_KEYS
        haskey(params, name) &&
            throw(ArgumentError(
                "`$name` is not a surrogate parameter; use the CBC names (`theta_jn`, `phase`, and `chi_1`, `chi_2` or `a_1`, `a_2`, `tilt_1`, `tilt_2`, `phi_12`, `phi_jl`)",
            ))
    end
    return waveform_parameters(g, CBCParameters(Bilby(), params))
end

# Upstream's limits with its tolerances: trained up to a mass ratio of 4 and spin magnitudes of 0.8,
# usable up to a mass ratio of 6 and any physical spin.
const TRAINED_MASS_RATIO = 4.01
const TRAINED_SPIN = 0.801
const EXTRAPOLATED_MASS_RATIO = 6.01

untrained(name, value, limit) = ArgumentError(
    "$name must be at most $limit, the trained range of the surrogate, got $value; build the generator with `extrapolate = true` to go beyond it",
)
unsupported(name, value, limit) = ArgumentError(
    "$name must be at most $limit, the extrapolation limit of the surrogate, got $value",
)

spin_magnitudes(spins::AlignedSpins) = (abs(spins.chi_1), abs(spins.chi_2))
spin_magnitudes(spins::PrecessingSpins) = (spins.a_1, spins.a_2)

# `CBCParameters` already bounds the spin magnitudes by one.
function check_range(g::PyGWSurrogateGenerator, mass_ratio, spins)
    name = "`mass_1 / mass_2`"
    require(mass_ratio <= EXTRAPOLATED_MASS_RATIO, unsupported, name, mass_ratio, 6)
    g.extrapolate && return nothing
    require(mass_ratio <= TRAINED_MASS_RATIO, untrained, name, mass_ratio, 4)
    spin_1, spin_2 = spin_magnitudes(spins)
    require(spin_1 <= TRAINED_SPIN, untrained, "the magnitude of spin 1", spin_1, 0.8)
    require(spin_2 <= TRAINED_SPIN, untrained, "the magnitude of spin 2", spin_2, 0.8)
    return nothing
end

function waveform_parameters(g::PyGWSurrogateGenerator, source::CBCParameters)
    # The surrogates model circular binary black holes: narrowing rejects anything else.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    mass_ratio = source.mass_1 / source.mass_2
    check_range(g, mass_ratio, source.spins)
    return (;
        total_mass = source.mass_1 + source.mass_2,
        mass_ratio,
        source.luminosity_distance,
        ϕref = source.phase,
        reference_frame(source.spins, source, g.fref)...,
    )
end

# Inclination and Cartesian spins in the LAL source frame at the reference epoch.
function reference_frame(spins::AlignedSpins, source, f_ref)
    z = zero(spins.chi_1)
    return (;
        inclination = source.theta_jn,
        spin_1 = (z, z, spins.chi_1),
        spin_2 = (z, z, spins.chi_2),
    )
end

function reference_frame(spins::PrecessingSpins, source, f_ref)
    aligned = isaligned(spins.a_1, spins.tilt_1) & isaligned(spins.a_2, spins.tilt_2)
    require(aligned | (f_ref > 0), "precessing spins need a positive `fref`")
    # Selects the exact aligned components itself, whatever the reference frequency.
    frame = spins_to_lal_frame(NamedTuple(source), f_ref)
    return (;
        inclination = frame.iota,
        spin_1 = (frame.s1x, frame.s1y, frame.s1z),
        spin_2 = (frame.s2x, frame.s2y, frame.s2z),
    )
end

function mode_angles(params, g::PyGWSurrogateGenerator)
    (; inclination, ϕref) = waveform_parameters(g, params)
    return (inclination, oftype(float(ϕref), π) / 2 - ϕref)
end
