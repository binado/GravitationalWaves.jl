"""Shared contract, reference and gradient test suites for `AbstractWaveforms` generators."""
module AbstractWaveformsTests

using Test
using AbstractWaveforms
using AbstractWaveforms:
    AlignedSpinQuadrupolarWaveformGenerator,
    amplitude_phase,
    amplitude_phase!,
    check_frequency_grid,
    frequency_bounds,
    polarizations,
    polarizations!
using GWSeries
using GWNoise: TabulatedPSD, band_psd, whitening_factor
using GWMatchedFiltering
using GWMatchedFiltering: complex_inner_product, optimal_snr_squared
using ADTypes: AutoFiniteDifferences
using DifferentiationInterface: gradient, jacobian, prepare_gradient, value_and_gradient
using FiniteDifferences: central_fdm

export test_generator_contract,
    test_amplitude_phase_contract,
    test_modes_td_contract,
    test_modes_fd_contract
export test_fourier_transformed_contract
export load_cases, default_cases, applicable_cases, fd_parameters, surrogate_parameters
export scaled_coordinates,
    fd_adapter,
    surrogate_adapter,
    fixture_parameters,
    waveform_adapter
export mismatch, flat_whitening, detector_whitening, test_reference, test_td_reference
export FixedObjective,
    test_gradients,
    test_snr_gradients,
    test_phase_gradients,
    test_waveform_jacobian,
    test_waveform_ad

include("contract.jl")
include("cases.jl")
include("mismatch.jl")
include("reference.jl")
include("gradients.jl")

end
