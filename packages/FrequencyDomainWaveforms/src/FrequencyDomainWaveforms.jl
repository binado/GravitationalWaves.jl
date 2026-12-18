"""
    FrequencyDomainWaveforms

Pure-Julia frequency-domain compact-binary waveforms with the AbstractWaveforms
interface. All models provide plus and cross polarizations through `hphc` and `hphc!` on
a uniform frequency range or vector, for bilby-style named tuples and typed `CBCParameters`;
they implement the backend hooks `hphc_fd` and `hphc_fd!` natively. `FourierTransformed`
evaluates them at uniform times. The generators are
`TaylorF2`, `IMRPhenomD`, `IMRPhenomXAS`, `IMRPhenomXAS_NRTidalv3` (aligned spins, with analytic
amplitude and phase), and `IMRPhenomXP` and `IMRPhenomXPHM` (precessing spins). They are ports of
LALSimulation. All support ForwardDiff. The four aligned generators also support Mooncake and
Enzyme, and compile on CPU through the optional Reactant extension. The precessing generators
have been verified with ForwardDiff only.
"""
module FrequencyDomainWaveforms

using StaticArrays: SMatrix, SVector
using LinearAlgebra: lu

using GWParameterConversion: MSUN_SI, MTSUN_SI, PC_SI, MASS_KEYS, convert_parameters,
    is_aligned, aligned_spins_to_lal_frame, spins_to_lal_frame
using GWParameterConversion: CBCParameters, AbstractSpins, AlignedSpins, PrecessingSpins,
    AbstractTides, NoTides, Tides, AbstractOrbit, QuasiCircular, Eccentric

using AbstractWaveforms: AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator,
    hphc, hphc!, FourierTransformed, frequency_bounds, sylm_m2
import AbstractWaveforms: domain, TimeDomain, FrequencyDomain
import AbstractWaveforms: hphc_fd, hphc_fd!, amplitude_phase_fd, amplitude_phase_fd!, validate_parameters,
    approximant, reference_frequency, minimum_frequency, maximum_frequency, spin_support, supports_mode_array,
    is_differentiable, supports_tides, supports_amplitude_phase
using AbstractWaveforms: supports_frequency_domain, supports_time_domain

export domain, TimeDomain, FrequencyDomain
export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export hphc, hphc!, FourierTransformed, amplitude_phase_fd, amplitude_phase_fd!, validate_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_mode_array, is_differentiable
export supports_frequency_domain, supports_time_domain, supports_tides, supports_amplitude_phase
export IMRPhenomXP, IMRPhenomXPHM
export TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3
export CBCParameters, AbstractSpins, AlignedSpins, PrecessingSpins, AbstractTides, NoTides, Tides,
    AbstractOrbit, QuasiCircular, Eccentric

# Building blocks for later interfaces: one-frequency evaluation of the models.
public taylorf2_pn_phasing, taylorf2_phasing, phenomd_model, phenomd_amplitude, phenomd_phase

include("constants.jl")
include("utils.jl")
include("taylorf2/generator.jl")
include("phenomd/generator.jl")
include("phenomxas/generator.jl")
include("parameters.jl")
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
include("phenomxp/generator.jl")

end
