"""
    PhenomWaveforms

Pure-Julia phenomenological compact-binary waveforms, and the post-Newtonian `TaylorF2` and
`TaylorT3`, with the AbstractWaveforms interface. All models provide plus and cross
polarizations through `polarizations` and `polarizations!`, for bilby-style named tuples and typed `CBCParameters`.
They are ports of LALSimulation, except for the phases of `TaylorF2` and `TaylorT3`, which use the
highest published post-Newtonian orders. `domain` tells the domain of a generator, and `FourierTransformed`
evaluates it in the other one.

Frequency domain, on a uniform frequency range or vector: `TaylorF2`, `IMRPhenomD`, `IMRPhenomXAS`,
`IMRPhenomXAS_NRTidalv3` (aligned spins, with analytic amplitude and phase), and `IMRPhenomXP` and
`IMRPhenomXPHM` (precessing spins). They implement `AbstractWaveforms.raw_polarizations` and
`AbstractWaveforms.raw_polarizations!` natively. All support ForwardDiff. The four aligned generators
also support Mooncake and Enzyme, and compile on CPU through the optional Reactant extension.

Time domain, for aligned spins: `IMRPhenomT` and `IMRPhenomTHM`, at times relative to the amplitude
peak, and `TaylorT3`, at times relative to the coalescence. They also provide `spherical_modes` and
support ForwardDiff and Mooncake.
"""
module PhenomWaveforms

using StaticArrays: @SMatrix, SMatrix, SVector
using LinearAlgebra: dot, lu

using GWSourceParameters: inverse_mass_ratio
using GWSourceParameters: MRSUN_SI, MSUN_SI, MTSUN_SI, PC_SI, require, spins_to_lal_frame
using GWSourceParameters:
    AbstractOrbit,
    AbstractSpins,
    AbstractTides,
    AlignedSpins,
    Bilby,
    CBCParameters,
    Eccentric,
    NoTides,
    PrecessingSpins,
    QuasiCircular,
    Tides

using AbstractWaveforms:
    AbstractWaveformGenerator,
    AlignedSpinQuadrupolarWaveformGenerator,
    FourierTransformed,
    HigherModesWaveformGenerator,
    check_frequency_grid,
    frequency_bounds,
    sylm_m2
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    amplitude,
    amplitude_phase,
    amplitude_phase!,
    approximant,
    chirp_time,
    fmax,
    fmin,
    fref,
    hphc,
    hphc!,
    isdifferentiable,
    mode_angles,
    phase,
    raw_polarizations,
    raw_polarizations!,
    spherical_modes,
    spin_support,
    supports_tides

using AbstractWaveforms: polarizations, polarizations!
export polarizations, polarizations!
export domain, TimeDomain, FrequencyDomain
export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export hphc, hphc!, FourierTransformed, amplitude_phase, amplitude_phase!
export amplitude, phase, chirp_time
export approximant, fref, fmin, fmax
export spin_support, supports_tides, isdifferentiable
export IMRPhenomXP, IMRPhenomXPHM
export IMRPhenomT, IMRPhenomTHM, spherical_modes
export TaylorF2, TaylorT3, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3
export CBCParameters,
    AbstractSpins,
    AlignedSpins,
    PrecessingSpins,
    AbstractTides,
    NoTides,
    Tides,
    AbstractOrbit,
    QuasiCircular,
    Eccentric

# Building blocks for later interfaces.
public taylorf2_pn_phasing, taylorf2_phasing, IMRPhenomDCoefficients

include("constants.jl")
include("utils.jl")
include("taylorf2/generator.jl")
include("phenomd/generator.jl")
include("phenomxas/generator.jl")
include("phenomxp/generator.jl")
include("parameters.jl")
include("lal_phasing.jl")
include("pn_coefficients.jl")
include("pn_series.jl")
include("taylorf2/model.jl")
include("phenomd/model.jl")
include("phenomxas/fits.jl")
include("phenomxas/utils.jl")
include("phenomxas/model.jl")
include("nrtidalv3.jl")
include("phenomxas/nrtidalv3.jl")
include("execution.jl")
include("phenomxp/msa.jl")
include("phenomxp/fits.jl")
include("phenomxp/higher_modes.jl")
include("phenomxp/model.jl")
include("phenomt/generator.jl")
include("phenomt/fits.jl")
include("phenomt/remnant.jl")
include("phenomt/phase.jl")
include("phenomt/amplitude.jl")
include("phenomt/higher_fits.jl")
include("phenomt/higher_modes.jl")
include("phenomt/parameters.jl")
include("phenomt/execution.jl")
include("taylort3/generator.jl")
include("taylort3/amplitude.jl")
include("taylort3/model.jl")

end
