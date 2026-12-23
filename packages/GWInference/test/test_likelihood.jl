using TestItems

@testitem "Gaussian ratio and expected information" begin
    using GWMatchedFiltering, LinearAlgebra, ForwardDiff, DifferentiationInterface
    # fatou-ignore unused-import: loading FiniteDiff registers the AutoFiniteDiff backend
    import FiniteDiff
    import DimensionalData as DD

    waveform(p) = [p.a^2 + im * p.b, p.scale * p.a + (1 + im) * p.b, p.b]
    θ = (; a = 1.5, b = -0.2, scale = 2.0)
    metric = NoiseMetric([0.5, 1.5, 0.0], 0.125)
    data = waveform(θ)
    ℓ = GaussianLikelihood(waveform, data, metric)
    p = merge(θ, (; a = 0.7))
    @test GWInference.signal(ℓ, p) == waveform(p)
    @test GWInference.residual(ℓ, p) == data - waveform(p)
    @test ℓ(p) ==
        log_likelihood_ratio(ℓ, p) ==
        log_likelihood_ratio(waveform(p), data, metric)
    parameters = (:b, :a)
    derivatives = ([im, 1 + im, 1], [2θ.a, θ.scale, 0])
    expected = [real(dot(u, metric, v)) for u in derivatives, v in derivatives]
    Γ = fisher(waveform, θ, metric; parameters)
    @test parent(Γ) isa Symmetric
    @test DD.val(DD.dims(Γ, :row)) == [:b, :a]
    @test DD.val(DD.dims(Γ, :column)) == [:b, :a]
    @test Γ ≈ expected
    @test Γ[row = DD.At(:b), column = DD.At(:a)] ≈ expected[1, 2]
    @test fisher(ℓ, θ; parameters, backend = AutoFiniteDiff()) ≈ Γ rtol = 1.0e-6
    @test fisher(ℓ, θ)[[2, 1], [2, 1]] ≈ Γ
    loss(x) = ℓ((; b = x[1], a = x[2], scale = θ.scale))
    @test -ForwardDiff.hessian(loss, [θ.b, θ.a]) ≈ Γ
    @test fisher(ℓ, p; parameters = (:b,)) ≈ Γ[1:1, 1:1]

    # Fisher information is not the Hessian away from the injection: the data term contributes.
    off = merge(θ, (; a = 0.7))
    @test !(fisher(ℓ, off; parameters) ≈ -ForwardDiff.hessian(loss, [off.b, off.a]))

    @test_throws ArgumentError fisher(ℓ, θ; parameters = ())
    @test_throws ArgumentError fisher(ℓ, θ; parameters = (:a, :a))
    @test_throws ArgumentError fisher(ℓ, θ; parameters = (:a, :nope))
    @test_throws ArgumentError fisher(
        ℓ,
        merge(θ, (; label = "x"));
        parameters = (:a, :label),
    )
    bad = GaussianLikelihood(waveform, reshape(data, :, 1), metric)
    @test_throws DimensionMismatch bad(θ)
    @test_throws DimensionMismatch GaussianLikelihood(waveform, data[1:2], metric)
end

@testitem "Joint sample drives waveform, projection and Fisher derivatives" begin
    using FrequencyDomainWaveforms, GWDetectors, GWMatchedFiltering, GWSeries
    using LinearAlgebra
    import DimensionalData as DD

    grid = SpectralGrid(1.0, 129, 1126259460.0, nothing)
    network = (detectors.H1, detectors.L1)
    source = (;
        chirp_mass = 28.0,
        mass_ratio = 0.8,
        chi_1 = 0.3,
        chi_2 = -0.2,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    θ = merge(sky, source)
    f = parent(grid)
    epochs = (; start_time = start_time(grid), reference_time = reference_time(grid))
    # The same sample works for every generator, whatever it needs from the source.
    for g in (
            TaylorF2(; minimum_frequency = 20.0),
            IMRPhenomD(; minimum_frequency = 20.0),
            IMRPhenomXP(; minimum_frequency = 20.0),
        )
        strain = DetectorSignal(g, network, grid)(θ)
        @test all(isfinite, strain) && !iszero(strain)
        # Reference: the source and the sky position kept apart.
        for params in (source, CBCParameters(source), waveform_parameters(g, θ))
            pol = parent(hphc(f, params, g))
            for (i, d) in pairs(network)
                @test strain[:, i] == project_fd(pol, sky, d; frequencies = f, epochs...)
            end
        end
    end

    g = IMRPhenomD(; minimum_frequency = 20.0)
    model = DetectorSignal(g, network, grid)
    W = [x >= 20 ? 1.0e23 : 0.0 for x in grid, _ in network]
    metric = NoiseMetric(W, step(grid))
    Γ = fisher(model, θ, metric)
    @test DD.val(DD.dims(Γ, :row)) == collect(keys(θ))
    @test all(isfinite, Γ)
    @test all(>(0), diag(parent(Γ)))
    # The strain scales as the inverse distance, and a delay adds the phase -2πft. The Earth's
    # rotation changes the antenna factors too, about 1e-6 times slower than the phase.
    h = model(θ)
    entry(name) = Γ[row = DD.At(name), column = DD.At(name)]
    @test entry(:luminosity_distance) ≈
        optimal_snr_squared(h, metric) / θ.luminosity_distance^2 rtol = 1.0e-10
    @test entry(:geocent_time) ≈ optimal_snr_squared(2π .* f .* h, metric) rtol = 1.0e-5
end

@testitem "DetectorSignal validation and display" begin
    using GWDetectors, GWSeries, GWMatchedFiltering
    g = nothing
    @test_throws ArgumentError DetectorSignal(g, (), SpectralGrid(1.0:1.0:4.0))
    @test_throws MethodError DetectorSignal(g, [detectors.H1], SpectralGrid(1.0:1.0:4.0))
    @test_throws MethodError DetectorSignal(
        g,
        [detectors.H1],
        1.0:1.0:4.0;
        start_time = 0.0,
    )
    model = DetectorSignal(g, (detectors.H1,), 1.0:1.0:4.0; start_time = 0.0)
    series = FrequencySeries(
        ones(4);
        frequencies = parent(model.grid),
        start_time = 0,
        channels = (:H1,),
    )
    metric = NoiseMetric(ones(4), 1.0)
    @test GaussianLikelihood(model, series, metric).data === parent(series)
    @test_throws ArgumentError GaussianLikelihood(model, series, NoiseMetric(ones(4), 0.5))
    shifted = FrequencySeries(ones(4); grid_metadata(series)..., minimum_frequency = 2.0)
    @test_throws ArgumentError GaussianLikelihood(model, shifted, metric)
    @test_throws ArgumentError GaussianLikelihood(
        model,
        FrequencySeries(ones(4); grid_metadata(series)..., start_time = 1),
        metric,
    )
    # GPS-scale references must not absorb a sub-microsecond start offset.
    gps = 1126259460.0
    gps_model = DetectorSignal(
        g,
        (detectors.H1,),
        1.0:1.0:4.0;
        start_time = 1.0e-7,
        reference_time = gps,
    )
    gps_data = FrequencySeries(
        ones(4);
        frequencies = parent(gps_model.grid),
        start_time = 0.0,
        reference_time = gps,
        channels = (:H1,),
    )
    @test_throws ArgumentError GaussianLikelihood(gps_model, gps_data, metric)
    # Equal absolute epochs split differently between reference and start are accepted.
    split_model = DetectorSignal(
        g,
        (detectors.H1,),
        1.0:1.0:4.0;
        start_time = 0.0,
        reference_time = gps + 1,
    )
    split_data = FrequencySeries(
        ones(4);
        frequencies = parent(split_model.grid),
        start_time = 1.0,
        reference_time = gps,
        channels = (:H1,),
    )
    @test GaussianLikelihood(split_model, split_data, metric).data === parent(split_data)
    shown = sprint(show, MIME("text/plain"), model)
    @test occursin("1 detector(s)", shown) && occursin("4 frequency bins", shown)
    ℓ = GaussianLikelihood(identity, ComplexF64[1, 2, 3], NoiseMetric([1.0, 1.0, 1.0], 0.5))
    @test occursin("(3,)", sprint(show, MIME("text/plain"), ℓ))
    @test !occursin("1.0 + 0.0im", sprint(show, MIME("text/plain"), ℓ))
end

@testitem "DetectorSignal stores one SpectralGrid" begin
    using GWDetectors, GWSeries
    g = nothing
    network = (detectors.H1, detectors.L1)
    gps = 1126259460.0
    grid = SpectralGrid(20.0:0.25:256.0; start = 0.5, reference = gps, time_samples = 2048)
    @test DetectorSignal(g, network, grid).grid === grid
    # A range records no time length; its epoch comes from the keywords.
    ranged = DetectorSignal(
        g,
        network,
        parent(grid);
        start_time = 0.5,
        reference_time = gps,
    ).grid
    @test ranged isa SpectralGrid
    @test parent(ranged) === parent(grid)
    @test (start_time(ranged), reference_time(ranged), time_samples(ranged)) ==
        (0.5, gps, nothing)
    @test reference_time(DetectorSignal(g, network, parent(grid); start_time = 0.5).grid) ==
        0.0
    # A series supplies its whole grid, including the recorded time length, also on a band.
    series = FrequencySeries(zeros(ComplexF64, length(grid), 2), grid, (:H1, :L1))
    @test DetectorSignal(g, network, series).grid == grid
    band = DetectorSignal(g, network, series[21:101, :]).grid
    @test band == grid[21:101]
    @test time_samples(band) == 2048
    @test (start_time(band), reference_time(band)) == (0.5, gps)
end
