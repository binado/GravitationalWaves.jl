"""
    FrequencyDomainWaveforms

Pure-Julia frequency-domain compact-binary waveforms with the AbstractWaveforms
interface. All models provide plus and cross polarizations through `hphc` and `hphc!` on
a uniform frequency range or vector, for bilby-style named tuples and typed `CBCParameters`;
they implement `AbstractWaveforms.polarizations` and `AbstractWaveforms.polarizations!` natively. `FourierTransformed`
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

using GWSourceParameters:
    MSUN_SI,
    MTSUN_SI,
    PC_SI,
    convert_parameters,
    require,
    source_parameters,
    spins_to_lal_frame
using GWSourceParameters:
    AbstractOrbit,
    AbstractSpins,
    AbstractTides,
    AlignedSpins,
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
    check_frequency_grid,
    frequency_bounds,
    sylm_m2
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    amplitude_phase,
    amplitude_phase!,
    approximant,
    hphc,
    hphc!,
    is_differentiable,
    maximum_frequency,
    minimum_frequency,
    mode_angles,
    polarizations,
    polarizations!,
    reference_frequency,
    spin_support,
    supports_tides,
    waveform_parameters

export domain, TimeDomain, FrequencyDomain
export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export hphc,
    hphc!,
    FourierTransformed,
    amplitude_phase,
    amplitude_phase!,
    waveform_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_tides, is_differentiable
export IMRPhenomXP, IMRPhenomXPHM
export TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3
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

# Building blocks for later interfaces: one-frequency evaluation of the models.
public taylorf2_pn_phasing,
    taylorf2_phasing,
    phenomd_model,
    phenomd_amplitude,
    phenomd_phase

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
