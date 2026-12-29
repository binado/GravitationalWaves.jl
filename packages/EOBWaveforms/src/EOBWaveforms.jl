"""
    EOBWaveforms

Native, differentiable effective-one-body waveforms. [`SEOBNRv5HM`](@ref) returns the modes of
aligned-spin binary black holes.
"""
module EOBWaveforms

# Halves the compile time of the derivatives. The run time stays the same.
Base.Experimental.@compiler_options optimize = 1

using Base.MathConstants: eulergamma
using FastChebInterp: chebinterp
using FastInterpolations:
    DerivOp,
    ExtendExtrap,
    ZeroCurvBC,
    cubic_interp,
    hermite_interp,
    linear_interp
using ForwardDiff: ForwardDiff
using GWSourceParameters:
    AlignedSpins,
    Bilby,
    CBCParameters,
    MRSUN_SI,
    MTSUN_SI,
    NoTides,
    PC_SI,
    QuasiCircular,
    require
using LinearAlgebra: Diagonal, dot
using NonlinearSolve: ITP, IntervalNonlinearProblem, NewtonRaphson, NonlinearProblem
using OrdinaryDiffEqVerner: ContinuousCallback, ODEProblem, Vern7, solve, terminate!
using PrecompileTools: @compile_workload
using SciMLBase: SciMLBase
using SpecialFunctions: digamma, loggamma, polygamma
using StaticArrays: @SMatrix, SMatrix, SVector
using Symbolics: Symbolics
using AbstractWaveforms: FourierTransformed, HigherModesWaveformGenerator, hphc, hphc!
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    approximant,
    fmax,
    fmin,
    fref,
    isdifferentiable,
    mode_angles,
    spherical_modes,
    spin_support

using AbstractWaveforms: polarizations, polarizations!
export polarizations, polarizations!
export domain, TimeDomain, FrequencyDomain
export SEOBNRv5HM
export spherical_modes, hphc, hphc!, FourierTransformed

include("derivatives.jl")
include("hamiltonian.jl")
include("hamiltonian_derivatives.jl")
include("multipole_coefficients.jl")
include("multipoles.jl")
include("mode_fits.jl")
include("remnant.jl")
include("qnm_data.jl")
include("qnm.jl")
include("dynamics.jl")
include("postadiabatic.jl")
include("merger.jl")
include("generator.jl")

# The derivatives of the orbital evolution take more than a minute to compile, so compile them once at
# installation.
@compile_workload begin
    let g = SEOBNRv5HM(; fmin = 30.0),
        source = (;
            mass_1 = 40.0,
            mass_2 = 30.0,
            chi_1 = 0.1,
            chi_2 = 0.0,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 0.1,
        )
        hphc(source, g; dt = 1 / 2048)
        mode_table_jacobian((40.0, 30.0, 0.1, 0.0), g)
    end
end

end
