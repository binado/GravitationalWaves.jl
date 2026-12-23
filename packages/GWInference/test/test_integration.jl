# fatou-ignore-file unused-import: imports load the Mooncake/FFTW backends the test items use
using TestItems

@testitem "Turing likelihood contribution" tags = [:integration] begin
    using Random, Turing, GWMatchedFiltering, ForwardDiff
    waveform(p) = [p.a + im * p.b]
    ℓ = GaussianLikelihood(waveform, [1.0 + 2im], NoiseMetric([1.0], 0.25))
    @model function posterior(likelihood, b)
        a ~ Normal()
        @addlogprob! likelihood((; a, b))
    end
    model = posterior(ℓ, 2.0)
    contribution(a) = loglikelihood(model, (; a))
    @test contribution(0.3) ≈ ℓ((; a = 0.3, b = 2.0))
    @test ForwardDiff.derivative(contribution, 0.3) ≈ 0.7
    chain = sample(Xoshiro(42), model, NUTS(10, 0.8), 5; progress = false)
    @test length(chain[:a]) == 5
    @test all(isfinite, chain[:a])
end

@testitem "TaylorF2 network with correlated noise" tags = [:integration] begin
    using AbstractWaveforms,
        GWDetectors,
        GWSeries,
        FrequencyDomainWaveforms,
        GWMatchedFiltering
    using DifferentiationInterface, ForwardDiff, LinearAlgebra
    import FiniteDiff
    import Mooncake

    grid = SpectralGrid(1.0, 129, 1126259460.0, nothing)
    g = TaylorF2(; minimum_frequency = 20.0, maximum_frequency = 128.0)
    network = (detectors.H1, detectors.L1)
    model = DetectorSignal(g, network, grid)
    θ = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        ra = 1.2,
        dec = -0.4,
        psi = 0.7,
        geocent_time = 1126259462.25,
    )
    data = model(θ)
    @test size(data) == (length(grid), 2)
    prototype = FrequencySeries(
        data;
        frequencies = parent(grid),
        channels = (:H1, :L1),
        start_time = start_time(grid),
        reference_time = reference_time(grid),
    )
    @test DetectorSignal(g, network, prototype)(θ) ≈ data
    band = prototype[21:101, :]
    @test DetectorSignal(g, network, band)(θ) ≈ data[21:101, :]
    @test DetectorSignal(
        g,
        (detectors.H1,),
        parent(grid);
        start_time = start_time(grid),
        reference_time = reference_time(grid),
    )(θ) ≈
        data[:, 1:1]
    pol = parent(hphc(parent(grid), θ, g; time_samples = time_samples(grid)))
    for (i, d) in pairs(network)
        @test data[:, i] ≈
            project_fd(
                pol,
                θ,
                d;
                frequencies = parent(grid),
                start_time = start_time(grid),
                reference_time = reference_time(grid),
            )
    end
    W = repeat(1.0e23 .* ComplexF64[1 0; 0.2im 0.7], 1, 1, length(grid))
    metric = NoiseMetric(W, step(grid))
    ℓ = GaussianLikelihood(model, data, metric)
    loss(x) = ℓ(merge(θ, (; mass_1 = x[1], phase = x[2])))
    x = [35.8, 1.2]
    @test gradient(loss, AutoMooncake(; config = nothing), x) ≈
        ForwardDiff.gradient(loss, x) rtol = 1.0e-7
    Γ = fisher(ℓ, θ; parameters = (:mass_1, :phase))
    @test Γ ≈ -ForwardDiff.hessian(loss, [θ.mass_1, θ.phase]) rtol = 1.0e-8

    # Every coordinate of the joint sample. Rescale to a unit diagonal, because the arrival time
    # would otherwise hide errors in the other entries.
    names = keys(θ)
    joint = parent(fisher(ℓ, θ))
    scale = Diagonal(inv.(sqrt.(diag(joint))))
    joint_loss(x) = ℓ(NamedTuple{names}(Tuple(x)))
    hessian = ForwardDiff.hessian(joint_loss, collect(values(θ)))
    @test scale * joint * scale ≈ -scale * hessian * scale rtol = 1.0e-7
    # A finite step relative to a GPS time is far too large, so leave the arrival time out.
    parameters = filter(!=(:geocent_time), names)
    kept = [name in parameters for name in names]
    # Forward differences lose too many digits in the masses, whose phase varies fast.
    backend = AutoFiniteDiff(; fdjtype = Val(:central))
    differences = parent(fisher(ℓ, θ; parameters, backend))
    @test scale[kept, kept] * differences * scale[kept, kept] ≈
        scale[kept, kept] * joint[kept, kept] * scale[kept, kept] rtol = 1.0e-5
end

@testitem "Wrapped PhenomT network" tags = [:integration] begin
    using AbstractWaveforms, GWDetectors, GWSeries, TimeDomainWaveforms, GWMatchedFiltering
    using ForwardDiff, LinearAlgebra
    import FiniteDiff
    using FFTW: FFTW

    # A 4 s segment at 512 Hz; the band starts above DC and records the segment length.
    grid = SpectralGrid(20.0:0.25:256.0; reference = 1126259460.0, time_samples = 2048)
    g = FourierTransformed(IMRPhenomT(reference_frequency = 30.0))
    network = (detectors.H1, detectors.L1)
    model = DetectorSignal(g, network, grid)
    θ = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        chi_1 = 0.1,
        chi_2 = -0.1,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        ra = 1.2,
        dec = -0.4,
        psi = 0.7,
        geocent_time = 1126259462.25,
    )
    data = model(θ)
    @test size(data) == (length(grid), 2)
    @test all(isfinite, data) && !iszero(data)
    pol = parent(hphc(parent(grid), θ, g; time_samples = time_samples(grid)))
    for (i, d) in pairs(network)
        @test data[:, i] ==
            project_fd(
                pol,
                θ,
                d;
                frequencies = parent(grid),
                start_time = start_time(grid),
                reference_time = reference_time(grid),
            )
    end
    prototype = FrequencySeries(data, grid, (:H1, :L1))
    @test DetectorSignal(g, network, prototype)(θ) == data
    ranged = (; start_time = 0.0, reference_time = reference_time(grid))
    @test DetectorSignal(
        g,
        network,
        parent(grid);
        ranged...,
        time_samples = time_samples(grid),
    )(θ) ==
        data
    @test_throws "FFT length" DetectorSignal(g, network, parent(grid); ranged...)(θ)
    @test_throws ArgumentError DetectorSignal(g.generator, network, grid)(θ)

    metric = NoiseMetric(fill(1.0e23, length(grid), 2), step(grid))
    ℓ = GaussianLikelihood(model, prototype, metric)
    loss(x) = ℓ(merge(θ, (; mass_1 = x[1], phase = x[2])))
    x = [35.8, 1.2]
    @test ForwardDiff.gradient(loss, x) ≈
        FiniteDiff.finite_difference_gradient(loss, x) rtol = 1.0e-5
    Γ = fisher(ℓ, θ; parameters = (:mass_1, :phase))
    @test Γ ≈ -ForwardDiff.hessian(loss, [θ.mass_1, θ.phase]) rtol = 1.0e-8
    # Source and sky coordinates of the same sample.
    parameters = (:mass_1, :ra, :dec)
    sky_loss(x) = ℓ(merge(θ, NamedTuple{parameters}(Tuple(x))))
    @test fisher(ℓ, θ; parameters) ≈
        -ForwardDiff.hessian(sky_loss, [θ.mass_1, θ.ra, θ.dec]) rtol = 1.0e-8
end
