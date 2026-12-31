using TestItems

@testsnippet Setup_acceptance_snr begin
    using Test
    import AbstractWaveforms
    using AbstractWaveforms:
        mode_sum,
        sylm_m2,
        HigherModesWaveformGenerator,
        spherical_modes,
        hphc
    using DifferentiationInterface
    using FiniteDifferences: central_fdm, grad
    using ForwardDiff: ForwardDiff
    using SurrogateWaveforms
    using Mooncake: Mooncake

    using ADTypes: AutoForwardDiff, AutoMooncake
    using AbstractWaveformsTests
    using FFTW, ChainRulesCore
    include(joinpath(pkgdir(AbstractWaveformsTests), "test", "support", "snr.jl"))

    const SNR_IDS = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_precessing",
    )
    const SNR_BACKENDS = (AutoForwardDiff(), AutoMooncake(; config = nothing))

    # Fixed configuration is global, not captured: Mooncake would otherwise try to
    # copy the TwicePrecision range metadata.
    # Fixed peak-relative physical grid, including merger and a short ringdown.
    const SNR_TIMES = range(-0.2; step = 1 / 2048, length = 432)
    const SNR_WINDOW = AbstractWaveforms.PlanckWindow(
        0.02 / (length(SNR_TIMES) * step(SNR_TIMES)),
        0.005 / (length(SNR_TIMES) * step(SNR_TIMES)),
    ).((0:(length(SNR_TIMES) - 1)) ./ length(SNR_TIMES))
    const SNR_PADDING = zeros(80, 2)
    const SNR_DT = step(SNR_TIMES)
end

@testitem "TD optimal SNR" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_snr,
] begin
    t = SNR_TIMES
    n = length(t) + size(SNR_PADDING, 1)
    f = LinRange(0.0, (n ÷ 2) / (n * step(t)), n ÷ 2 + 1)
    for model in (:NRSur7dq4, :NRSur7dq4v2)
        sur = SurrogateWaveforms.PrecessingSurrogate(model)
        # A zero frequency fixes the reference to the first dynamics node, avoiding a
        # parameter-dependent frequency-to-reference-time search.
        at_start = SurrogateWaveforms.PrecessingGenerator(sur; fref = 0.0)
        # Bilby's precessing angles are only defined at a positive reference frequency.
        at_frequency = SurrogateWaveforms.PrecessingGenerator(sur; fref = 25.0)
        for (id, p) in applicable_cases(at_start; ids = SNR_IDS)
            @testset "$model / $id" begin
                precessing = id == "bbh_precessing"
                generator = precessing ? at_frequency : at_start
                x, scales = precessing ?
                    scaled_coordinates(generator, p) :
                    scaled_coordinates(p)
                adapter = precessing ?
                    waveform_adapter(generator, p, scales) :
                    fd_adapter(p, scales)
                function strain(z)
                    h = hphc(SNR_TIMES, adapter(z), generator)
                    samples = vcat(SNR_WINDOW .* h, SNR_PADDING)
                    return project_strain(SNR_DT .* AbstractWaveforms.column_rfft(samples))
                end
                for name in PSD_NAMES
                    @testset "$name" begin
                        W = snr_whitening(f, name)
                        test_snr_gradients(
                            strain,
                            W,
                            step(f),
                            x;
                            backends = SNR_BACKENDS,
                            rtol = 1.0e-6,
                            finite_difference = precessing,
                        )
                    end
                end
                precessing &&
                    test_phase_gradients(strain, x; backends = SNR_BACKENDS, rtol = 1.0e-6)
            end
        end
    end
end
