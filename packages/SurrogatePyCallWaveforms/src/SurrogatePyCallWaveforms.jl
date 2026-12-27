"""
    SurrogatePyCallWaveforms

Experimental PyCall adapter around upstream `gwsurrogate` implementing the
`AbstractWaveforms` time-domain higher-mode interface. Configure PyCall with the
root uv project's `gwsurrogate` extra before building PyCall.
"""
module SurrogatePyCallWaveforms

using PyCall
import AbstractWaveforms
using AbstractWaveforms:
    AbstractPreparedParameters,
    HigherModesWaveformGenerator,
    TimeDomain
import AbstractWaveforms: mode_angles, spherical_modes, waveform_parameters
using GWSourceParameters:
    AlignedSpins,
    CBCParameters,
    NoTides,
    PrecessingSpins,
    QuasiCircular,
    isaligned,
    require,
    source_parameters,
    spins_to_lal_frame

export PyCallGenerator, spherical_modes

const MSUN_IN_SECONDS = 4.925491025543576e-6
const SPEED_OF_LIGHT = 299792458.0
const PARSEC = 3.085677581491367e16

"""A fixed configuration wrapper for an upstream NRSur7dq4 model."""
struct PyCallGenerator{P} <: HigherModesWaveformGenerator{TimeDomain}
    model::P
    name::String
    ℓmax::Int
    fref::Float64
    fmin::Float64
    extrapolate::Bool
end

"""
    PyCallGenerator(approximant; path, fref, fmin = 0, ℓmax,
                    extrapolate = false)

Load the upstream `gwsurrogate` model `approximant` ("NRSur7dq4" or "NRSur7dq4v2", or a `Symbol`)
from the existing HDF5 file `path`. `SurrogateWaveforms.data_path` gives the file that the Julia
package has cached. `ℓmax` defaults to the largest of the model.

Binaries beyond the trained range (`mass_1 / mass_2 ≤ 4`, spin magnitudes up to 0.8) throw an
`ArgumentError`, unless `extrapolate = true` allows `mass_1 / mass_2 ≤ 6` and any spin magnitude up
to 1. Upstream still warns when it extrapolates.
"""
function PyCallGenerator(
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
    top = pyimport("gwsurrogate.surrogate")
    return PyCallGenerator(
        getproperty(top, name)(String(path)),
        name,
        Int(ell),
        Float64(fref),
        Float64(fmin),
        extrapolate,
    )
end

"""
    spherical_modes(t, params, generator::PyCallGenerator)
    spherical_modes(params, generator::PyCallGenerator; dt = nothing)

Return signed inertial modes in seconds and physical strain. `dt = nothing` keeps the native
model grid.

`params` is a named tuple with bilby's names, a `CBCParameters`, or the value
`waveform_parameters(generator, params)` returns. Spins refer to the reference frequency of the
generator. Precessing spins need `fref > 0`; aligned spins also accept
`fref = 0`, the start of the model. Tides and eccentricity must be zero.
"""
spherical_modes(t::AbstractVector{<:Real}, params, g::PyCallGenerator) = upstream_modes(
    waveform_parameters(g, params).values,
    g;
    times = t,
)
spherical_modes(params, g::PyCallGenerator; dt = nothing) = upstream_modes(
    waveform_parameters(g, params).values,
    g;
    dt,
)

# `values` are the prepared upstream inputs; the time and strain scales are applied here only.
function upstream_modes(values, g; dt = nothing, times = nothing)
    M = values.total_mass
    tscale = MSUN_IN_SECONDS * M
    ascale = tscale * SPEED_OF_LIGHT / (1.0e6 * values.luminosity_distance * PARSEC)
    opts = PyDict()
    opts["init_orbphase"] = 0.0
    kw = Dict{Symbol, Any}(
        :f_low => g.fmin * tscale,
        :f_ref => g.fref * tscale,
        :ellMax => g.ℓmax,
        :precessing_opts => opts,
    )
    dt === nothing || (kw[:dt] = dt / tscale)
    times === nothing || (kw[:times] = collect(times) ./ tscale)
    spin_1, spin_2 = collect(values.spin_1), collect(values.spin_2)
    result = pycall(g.model, PyAny, values.mass_ratio, spin_1, spin_2; kw...)
    t = Vector{Float64}(result[1]) .* tscale
    hdict = result[2]
    labels = Tuple((l, m) for l in 2:g.ℓmax for m in -l:l)
    modes = Matrix{ComplexF64}(undef, length(t), length(labels))
    for (j, label) in enumerate(labels)
        modes[:, j] .= Vector{ComplexF64}(hdict[label]) .* ascale
    end
    return (; t, mode_indices = labels, modes)
end

AbstractWaveforms.approximant(g::PyCallGenerator) = g.name
AbstractWaveforms.fref(g::PyCallGenerator) = g.fref
AbstractWaveforms.fmin(g::PyCallGenerator) = g.fmin
AbstractWaveforms.fmax(::PyCallGenerator) = nothing
AbstractWaveforms.spin_support(::PyCallGenerator) = :precessing
AbstractWaveforms.isdifferentiable(::PyCallGenerator) = false

include("parameters.jl")

end
