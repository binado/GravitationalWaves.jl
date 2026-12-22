using TestItems

@testsnippet Setup_acceptance_ad begin
    include("prototypes.jl")
    using Test
    using GWMatchedFiltering
    using GWSeries
    using GWDetectors
    using FrequencyDomainWaveforms
    using GWNoise
    using LinearAlgebra
    using Random
    using ForwardDiff
    using DifferentiationInterface
    using Mooncake: Mooncake

    include("whitening_helpers.jl")
    include("ad_helpers.jl")

    const PIPE_F = 0.0:1.0:128.0
    const PIPE_H1_DOMAIN = frequency_prototype(;
        frequencies = PIPE_F,
        start_time = 1126259460.0,
        channels = (:H1,),
    )
    const PIPE_L1_DOMAIN = frequency_prototype(;
        frequencies = PIPE_F,
        start_time = 1126259460.0,
        channels = (:L1,),
    )
    const PIPE_GENERATOR = TaylorF2(; minimum_frequency = 20.0, maximum_frequency = 128.0)
    const PIPE_METRIC_domain = frequency_prototype(;
        frequencies = PIPE_F,
        start_time = 1126259460.0,
        channels = (:H1, :L1),
    )
    const PIPE_DF = step(PIPE_F)
    # Correlated H1/L1 noise above 20 Hz; zero blocks mark the inactive bins.
    const PIPE_W = whitening_blocks(cat(
        (
            f >= 20.0 ? ComplexF64[2.0 0.2; 0.2 1.0] .* 1.0e-46 : zeros(ComplexF64, 2, 2)
            for f in PIPE_F
        )...;
        dims = 3,
    ))

    # One joint sample supplies both the source and the sky position.
    function pipeline_signal(x)
        θ = (;
            mass_1 = x[1],
            mass_2 = 29.0,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = x[2],
            ra = x[3],
            dec = x[4],
            psi = 0.7,
            geocent_time = x[5],
        )
        pol = hphc(PIPE_F, θ, PIPE_GENERATOR)
        h1 = project_fd(
            pol,
            θ,
            detectors.H1;
            start_time = epoch(PIPE_H1_DOMAIN),
            channel = :H1,
        )
        l1 = project_fd(
            pol,
            θ,
            detectors.L1;
            start_time = epoch(PIPE_L1_DOMAIN),
            channel = :L1,
        )
        return hcat(parent(h1), parent(l1))
    end

    const PIPE_DATA = pipeline_signal([36.0, 1.3, 1.2, -0.4, 1126259462.25])
    const PIPE_SAMPLE = [35.8, 1.2, 1.25, -0.35, 1126259462.251]
    pipeline_loss(x) = log_likelihood_ratio(pipeline_signal(x), PIPE_DATA, PIPE_W, PIPE_DF)
end

@testitem "GWMatchedFiltering AD integration" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    for (loss, sample) in (
            (diagonal_loss, [0.8, 0.2]),
            (correlated_loss, [0.8, 0.2]),
            (statistics_loss, [0.8, 0.2]),
        )
        @info "Checking GWMatchedFiltering derivatives" objective = string(loss)
        flush(stderr)
        expected = ForwardDiff.gradient(loss, sample)
        @testset "Mooncake" begin
            @test DifferentiationInterface.gradient(
                loss,
                AutoMooncake(; config = nothing),
                sample,
            ) ≈
                expected rtol = 1.0e-7 atol = 1.0e-8
        end
    end
end

@testitem "Waveform/projection/likelihood ForwardDiff and Mooncake" tags = [
    :integration,
    :ad,
    :slow,
] setup = [Setup_acceptance_ad] begin
    sample = PIPE_SAMPLE
    expected = ForwardDiff.gradient(pipeline_loss, sample)
    actual = DifferentiationInterface.gradient(
        pipeline_loss,
        AutoMooncake(; config = nothing),
        sample,
    )
    # Compare each entry: the arrival time dominates the norm.
    @test all(isapprox.(actual, expected; rtol = 1.0e-7, atol = 1.0e-8))
end

@testitem "GWNoise effective PSD composition" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    curve = TabulatedPSD([0.0, 128.0], [2.0, 2.0])
    f = range(0.0; step = 1.0, length = 129)
    S = reshape(band_psd(curve, f; fmin = 20.0), :, 1)
    noise = GaussianNoise(S, step(f))
    W = whitening_factor(noise)
    @test isfinite(optimal_snr(rand(Xoshiro(1), noise), W, step(f)))
end

@testitem "Series metadata at the inference boundary" tags = [
    :integration,
    :ad,
    :slow,
] setup = [Setup_acceptance_ad] begin
    fd = PIPE_METRIC_domain
    a = pipeline_signal(PIPE_SAMPLE)
    b = PIPE_DATA
    GWSeries.check_data(fd, a)
    GWSeries.check_data(fd, b)
    check_template(a, PIPE_W, PIPE_DF)
    @test GWSeries.check_same_grid(
        fd,
        frequency_prototype(;
            frequencies = PIPE_F,
            start_time = epoch(fd),
            channels = channels(fd),
        ),
    ) ===
        nothing
    loss(values) = log_likelihood_ratio(values .* a, b, PIPE_W, PIPE_DF)
    sample = ones(size(a))
    expected = ForwardDiff.gradient(loss, sample)
    @test DifferentiationInterface.gradient(
        loss,
        AutoMooncake(; config = nothing),
        sample,
    ) ≈
        expected rtol = 1.0e-7
end

@testitem "Flatten, raw kernel, and series reconstruction AD" tags = [
    :integration,
    :ad,
    :slow,
] setup = [Setup_acceptance_ad] begin
    data = FrequencySeries(PIPE_DATA; grid_metadata(PIPE_METRIC_domain)...)
    function boundary_loss(values)
        array, meta = flatten(data)
        signal = FrequencySeries(values .* array; meta...)
        return log_likelihood_ratio(parent(signal), array, PIPE_W, PIPE_DF)
    end
    # Stay away from the likelihood maximum, where the exact gradient is zero
    # and a relative-only comparison measures cancellation roundoff.
    sample = fill(0.8, size(data))
    expected = ForwardDiff.gradient(boundary_loss, sample)
    @test DifferentiationInterface.gradient(
        boundary_loss,
        AutoMooncake(; config = nothing),
        sample,
    ) ≈
        expected rtol = 1.0e-7
end
