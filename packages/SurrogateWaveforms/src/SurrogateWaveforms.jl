"""
    SurrogateWaveforms

Differentiable Julia ports of the NRSur7dq4 family of numerical-relativity surrogates from
`gwsurrogate` (MIT). The model data is CC-BY-4.0 (Zenodo 10.5281/zenodo.22257361).

[`NRSur7dq4`](@ref) and [`NRSur7dq4v2`](@ref) build the generators. Constructing one reads the model
data (HDF5) from a cache, which is filled from Zenodo on first use unless `GWSURROGATES_DATA_DIR`
points at a local copy.

The kernels (mode fits, Wigner-D rotations, guarded norms) are written
for ForwardDiff and Mooncake: no `try`/`catch`, no `Dict`, and branches only through
`ifelse` on values. OrdinaryDiffEq evolves the orbit and FastInterpolations resamples it; Mooncake sees
both through rules.
"""
module SurrogateWaveforms

using FastInterpolations: DerivOp, ExtendExtrap, Series, ZeroCurvBC, cubic_interp
using ForwardDiff: ForwardDiff
using OrdinaryDiffEqAdamsBashforthMoulton: ODEProblem, VCABM4, solve
using PrecompileTools: @compile_workload
using StaticArrays: SVector
import AbstractWaveforms
using AbstractWaveforms:
    AbstractPreparedParameters,
    HigherModesWaveformGenerator,
    TimeDomain,
    hphc
import AbstractWaveforms: spherical_modes, waveform_parameters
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

export NRSur7dq4, NRSur7dq4v2
public guarded_sqrt, rescale_to_norm
public FitSettings, FitSet, fit_powers!, fit_params, NRSur7dq4Params, NRSur7dq4v2Params
public CoorbitalSurrogate, coorbital_modes, data_path
public DynamicsSurrogate, dynamics, output_times, t_ref_from_omega
public PrecessingSurrogate, inertial_modes, mode_sum, PrecessingGenerator, spherical_modes

include("spline.jl")
include("norms.jl")
include("fits.jl")
include("coorbital.jl")
include("dynamics.jl")
include("precessing.jl")
include("parameters.jl")
include("data.jl")
include("precompile.jl")

end
