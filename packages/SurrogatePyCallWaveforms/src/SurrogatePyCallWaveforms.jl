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

export PyCallGenerator, load_generator, spherical_modes

const MSUN_IN_SECONDS = 4.925491025543576e-6
const SPEED_OF_LIGHT = 299792458.0
const PARSEC = 3.085677581491367e16

"""A fixed configuration wrapper for an upstream NRSur7dq4 model."""
struct PyCallGenerator{P} <: HigherModesWaveformGenerator{TimeDomain}
    model::P
    name::String
    ell_max::Int
    f_ref::Float64
    f_low::Float64
    extrapolate::Bool
end

"""
    load_generator(path; model=:NRSur7dq4, ell_max=4, f_ref, f_low=0, extrapolate=false)

Load an upstream `gwsurrogate` model from an existing HDF5 file. Pass the same file
path used by `SurrogateWaveforms.data_path` to share the Julia package's cached model data.

Binaries beyond the trained range (`mass_1 / mass_2 ≤ 4`, spin magnitudes up to 0.8) throw an
`ArgumentError`, unless `extrapolate = true` allows `mass_1 / mass_2 ≤ 6` and any spin magnitude up
to 1. Upstream still warns when it extrapolates.
"""
function load_generator(
    path::AbstractString;
    model::Symbol = :NRSur7dq4,
    ell_max::Integer = 4,
    f_ref::Real,
    f_low::Real = 0.0,
    extrapolate::Bool = false,
)
    model in (:NRSur7dq4, :NRSur7dq4v2) || throw(ArgumentError("unsupported model $model"))
    2 <= ell_max <= (model === :NRSur7dq4 ? 4 : 5) ||
        throw(ArgumentError("ell_max out of range"))
    f_ref >= f_low >= 0 || throw(ArgumentError("need f_ref >= f_low >= 0"))
    top = pyimport("gwsurrogate.surrogate")
    py_model = getproperty(top, String(model))(String(path))
    return PyCallGenerator(
        py_model,
        String(model),
        Int(ell_max),
        Float64(f_ref),
        Float64(f_low),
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
generator. Precessing spins need `f_ref > 0`; aligned spins also accept `f_ref = 0`, the start of
the model. Tides and eccentricity must be zero.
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
        :f_low => g.f_low * tscale,
        :f_ref => g.f_ref * tscale,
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
AbstractWaveforms.reference_frequency(g::PyCallGenerator) = g.f_ref
AbstractWaveforms.minimum_frequency(g::PyCallGenerator) = g.f_low
AbstractWaveforms.maximum_frequency(::PyCallGenerator) = nothing
AbstractWaveforms.spin_support(::PyCallGenerator) = :precessing
AbstractWaveforms.is_differentiable(::PyCallGenerator) = false

include("parameters.jl")

end
