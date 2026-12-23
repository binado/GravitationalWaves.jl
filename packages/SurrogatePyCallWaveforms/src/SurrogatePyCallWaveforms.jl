"""
    SurrogatePyCallWaveforms

Experimental PyCall adapter around upstream `gwsurrogate` implementing the
`AbstractWaveforms` time-domain higher-mode interface. Configure PyCall with the
root uv project's `gwsurrogate` extra before building PyCall.
"""
module SurrogatePyCallWaveforms

using PyCall
import AbstractWaveforms
using AbstractWaveforms: HigherModesWaveformGenerator, TimeDomain
import AbstractWaveforms: mode_angles, spherical_modes, waveform_parameters
using GWSourceParameters:
    AlignedSpins,
    CBCParameters,
    NoTides,
    PrecessingSpins,
    QuasiCircular,
    is_aligned,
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
    ell_max::Int
    reference_frequency::Float64
    minimum_frequency::Float64
    extrapolate::Bool
end

"""
    PyCallGenerator(approximant; path, reference_frequency, minimum_frequency = 0, ell_max,
                    extrapolate = false)

Load the upstream `gwsurrogate` model `approximant` ("NRSur7dq4" or "NRSur7dq4v2", or a `Symbol`)
from the existing HDF5 file `path`. `SurrogateWaveforms.data_path` gives the file that the Julia
package has cached. `ell_max` defaults to the largest of the model.

Binaries beyond the trained range (`mass_1 / mass_2 ≤ 4`, spin magnitudes up to 0.8) throw an
`ArgumentError`, unless `extrapolate = true` allows `mass_1 / mass_2 ≤ 6` and any spin magnitude up
to 1. Upstream still warns when it extrapolates.
"""
function PyCallGenerator(
    approximant::Union{Symbol, AbstractString};
    path::AbstractString,
    ell_max::Union{Nothing, Integer} = nothing,
    reference_frequency::Real,
    minimum_frequency::Real = 0.0,
    extrapolate::Bool = false,
)
    name = String(approximant)
    name in ("NRSur7dq4", "NRSur7dq4v2") ||
        throw(ArgumentError("unsupported approximant $name"))
    largest = name == "NRSur7dq4" ? 4 : 5
    ell = something(ell_max, largest)
    2 <= ell <= largest || throw(ArgumentError("ell_max out of range"))
    reference_frequency >= minimum_frequency >= 0 ||
        throw(ArgumentError("need reference_frequency >= minimum_frequency >= 0"))
    top = pyimport("gwsurrogate.surrogate")
    return PyCallGenerator(
        getproperty(top, name)(String(path)),
        name,
        Int(ell),
        Float64(reference_frequency),
        Float64(minimum_frequency),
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
generator. Precessing spins need `reference_frequency > 0`; aligned spins also accept
`reference_frequency = 0`, the start of the model. Tides and eccentricity must be zero.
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
        :f_low => g.minimum_frequency * tscale,
        :f_ref => g.reference_frequency * tscale,
        :ellMax => g.ell_max,
        :precessing_opts => opts,
    )
    dt === nothing || (kw[:dt] = dt / tscale)
    times === nothing || (kw[:times] = collect(times) ./ tscale)
    spin_1, spin_2 = collect(values.spin_1), collect(values.spin_2)
    result = pycall(g.model, PyAny, values.mass_ratio, spin_1, spin_2; kw...)
    t = Vector{Float64}(result[1]) .* tscale
    hdict = result[2]
    labels = Tuple((l, m) for l in 2:g.ell_max for m in -l:l)
    modes = Matrix{ComplexF64}(undef, length(t), length(labels))
    for (j, label) in enumerate(labels)
        modes[:, j] .= Vector{ComplexF64}(hdict[label]) .* ascale
    end
    return (; t, mode_indices = labels, modes)
end

AbstractWaveforms.approximant(g::PyCallGenerator) = g.name
AbstractWaveforms.reference_frequency(g::PyCallGenerator) = g.reference_frequency
AbstractWaveforms.minimum_frequency(g::PyCallGenerator) = g.minimum_frequency
AbstractWaveforms.maximum_frequency(::PyCallGenerator) = nothing
AbstractWaveforms.spin_support(::PyCallGenerator) = :precessing
AbstractWaveforms.is_differentiable(::PyCallGenerator) = false

include("parameters.jl")

end
