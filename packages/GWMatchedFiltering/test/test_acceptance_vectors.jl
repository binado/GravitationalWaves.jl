using TestItems

@testsnippet Setup_acceptance_vectors begin
    using Test
    using GWMatchedFiltering
    using GWDetectors
    using FrequencyDomainWaveforms
    using GWNoise
    using LinearAlgebra
    using Random
    using ForwardDiff
    using DifferentiationInterface
    # fatou-ignore unused-import: registers the Mooncake backend used below
    using Mooncake: Mooncake

    # Unit PSD with DC and the Nyquist bin (nsamples = 16) inactive.
    const VECTOR_W = [0.0; ones(7); 0.0]
    const VECTOR_DF = 0.5
    const VECTOR_F = collect(0:0.5:4)
    const VECTOR_DATA = complex.(sin.(1:9), cos.(1:9))

    function vector_loss(x)
        signal = x[1] .* VECTOR_DATA .* exp.(1.0im .* x[2] .* VECTOR_F)
        return real(matched_filter_snr(signal, VECTOR_DATA, VECTOR_W, VECTOR_DF)) +
            log_likelihood_ratio(signal, VECTOR_DATA, VECTOR_W, VECTOR_DF) +
            residual_squared(VECTOR_DATA, signal, VECTOR_W, VECTOR_DF)
    end
end

@testitem "Single-channel vector kernels and fixed domains" tags = [
    :integration,
    :ad,
    :slow,
] setup = [Setup_acceptance_vectors] begin
    check_template(VECTOR_DATA, VECTOR_W, VECTOR_DF)
    sample = [0.8, 0.2]
    expected = ForwardDiff.gradient(vector_loss, sample)
    @test DifferentiationInterface.gradient(
        vector_loss,
        AutoMooncake(; config = nothing),
        sample,
    ) ≈
        expected rtol = 1.0e-7 atol = 1.0e-8
end
