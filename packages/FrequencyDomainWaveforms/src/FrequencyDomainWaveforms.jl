"""
    FrequencyDomainWaveforms

Pure-Julia frequency-domain compact-binary waveforms, generic over `Real` and so
differentiable with ForwardDiff, Mooncake and Enzyme, and compilable on CPU through the
optional Reactant extension. Each model is a generator type
(`TaylorF2`, `IMRPhenomD`, `IMRPhenomXAS`, `IMRPhenomXAS_NRTidalv3`) implementing the `AbstractWaveforms` interface (`hphc_fd`, bilby's
parameter names, or typed `CBCParameters` re-exported from `GWParameterConversion`) shared with
`LALWaveforms`. The black-hole models are ports of LALSimulation's
TaylorF2, IMRPhenomD and IMRPhenomXAS. `IMRPhenomXAS_NRTidalv3` adds the NRTidalv3 tidal
phase, amplitude and spin-tidal corrections on the PhenomXAS baseline.
"""
module FrequencyDomainWaveforms

using StaticArrays: SMatrix, SVector
using LinearAlgebra: lu

using GWParameterConversion: MTSUN_SI, PC_SI, MASS_KEYS, convert_parameters,
    is_aligned, aligned_spins_to_lal_frame
using GWParameterConversion: CBCParameters, AbstractSpins, AlignedSpins, PrecessingSpins,
    AbstractTides, NoTides, Tides, AbstractOrbit, QuasiCircular, Eccentric

using AbstractWaveforms: AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator,
    frequency_bounds
import AbstractWaveforms: hphc_fd, hphc_fd!, amplitude_phase_fd, amplitude_phase_fd!, validate_parameters,
    approximant, reference_frequency, minimum_frequency, maximum_frequency, spin_support, supports_mode_array,
    is_differentiable, supports_frequency_domain, supports_time_domain, supports_tides, supports_amplitude_phase

export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export hphc_fd, hphc_fd!, amplitude_phase_fd, amplitude_phase_fd!, validate_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_mode_array, is_differentiable
export supports_frequency_domain, supports_time_domain, supports_tides, supports_amplitude_phase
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

end
