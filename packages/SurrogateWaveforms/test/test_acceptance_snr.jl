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
    # A zero frequency fixes the reference to the first dynamics node, avoiding a
    # parameter-dependent frequency-to-reference-time search.
    generator = SurrogateWaveforms.PrecessingGenerator(
        SurrogateWaveforms.PrecessingSurrogate(:NRSur7dq4);
        fref = 0.0,
    )
    p = default_cases()["bbh_aligned"]
    x, scales = scaled_coordinates(p)
    adapter = fd_adapter(p, scales)
    function strain(z)
        h = hphc(SNR_TIMES, adapter(z), generator)
        samples = vcat(SNR_WINDOW .* h, SNR_PADDING)
        return project_strain(SNR_DT .* AbstractWaveforms.column_rfft(samples))
    end
    # The waveform and Fourier transform have their own gradient tests. This one composes them.
    test_snr_gradients(
        strain,
        snr_whitening(f, first(PSD_NAMES)),
        step(f),
        x;
        backends = SNR_BACKENDS,
        rtol = 1.0e-6,
    )
end
