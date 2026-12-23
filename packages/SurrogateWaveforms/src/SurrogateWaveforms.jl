"""
    SurrogateWaveforms

Differentiable Julia ports of the NRSur7dq4 family of numerical-relativity surrogates from
`gwsurrogate` (MIT). The model data is CC-BY-4.0 (Zenodo 10.5281/zenodo.22257361).

[`NRSur7dq4`](@ref) and [`NRSur7dq4v2`](@ref) build the generators. Constructing one reads the model
data (HDF5) from a cache, which is filled from Zenodo on first use unless `GWSURROGATES_DATA_DIR`
points at a local copy.

The kernels (natural cubic splines, quaternion Wigner-D rotations, guarded norms) are written
for ForwardDiff and Mooncake: no `try`/`catch`, no `Dict`, and branches only through
`ifelse` on values.
"""
module SurrogateWaveforms

using StaticArrays: SVector
import AbstractWaveforms
using AbstractWaveforms: HigherModesWaveformGenerator, TimeDomain
import AbstractWaveforms: spherical_modes, waveform_parameters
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

export NRSur7dq4, NRSur7dq4v2
public NaturalCubicSpline,
    spline_eval,
    wigner_D,
    wigner_D_element,
    guarded_sqrt,
    rescale_to_norm
public FitSettings,
    FitSet,
    fit_powers!,
    eval_fit,
    fit_params,
    NRSur7dq4Params,
    NRSur7dq4v2Params
public CoorbitalSurrogate, coorbital_modes, load_coorbital, data_path
public DynamicsSurrogate, dynamics, output_times, t_ref_from_omega, load_dynamics
public PrecessingSurrogate,
    load_surrogate,
    inertial_modes,
    mode_sum,
    PrecessingGenerator,
    spherical_modes

include("spline.jl")
include("wignerd.jl")
include("norms.jl")
include("fits.jl")
include("coorbital.jl")
include("dynamics.jl")
include("precessing.jl")
include("parameters.jl")
include("data.jl")

end
