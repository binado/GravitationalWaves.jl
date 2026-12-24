using TestItems

@testitem "Gaussian ratio and expected information" begin
    using GWMatchedFiltering, LinearAlgebra, ForwardDiff, DifferentiationInterface
    # fatou-ignore unused-import: loading FiniteDiff registers the AutoFiniteDiff backend
    import FiniteDiff
    import DimensionalData as DD

    waveform(p) = [p.a^2 + im * p.b, p.scale * p.a + (1 + im) * p.b, p.b]
    θ = (; a = 1.5, b = -0.2, scale = 2.0)
    metric = NoiseMetric([4.0, 4.0 / 9.0, 0.0], 0.125)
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
    @test_throws DimensionMismatch GWInference.residual(bad, θ)
    # A one-channel model does not broadcast against a two-channel metric.
    two_channel = NoiseMetric([4.0 1.0; 4.0 / 9.0 1.0; 0.0 0.0], 0.125)
    @test_throws DimensionMismatch fisher(waveform, θ, two_channel)
    @test_throws DimensionMismatch GaussianLikelihood(waveform, data[1:2], metric)
end

@testitem "Joint sample drives waveform, network projection and Fisher derivatives" begin
    using FrequencyDomainWaveforms, GWDetectors, GWMatchedFiltering, GWSeries
    using LinearAlgebra
    import DimensionalData as DD

    struct NetworkModel{G, N, F, S, R}
        generator::G
        network::N
        frequencies::F
        start_time::S
        reference_time::R
    end
    function (m::NetworkModel)(θ)
        pol = hphc(m.frequencies, θ, m.generator)
        return project(
            pol,
            θ,
            m.network;
            start_time = m.start_time,
            reference_time = m.reference_time,
        )
    end

    f = 20.0:1.0:128.0
    start_t = 1126259460.0
    network = (; detectors.H1, detectors.L1)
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
    # The same sample works for every generator, whatever it needs from the source.
    for g in (
            TaylorF2(; fmin = 20.0),
            IMRPhenomD(; fmin = 20.0),
            IMRPhenomXP(; fmin = 20.0),
        )
        strain = NetworkModel(g, network, f, start_t, 0.0)(θ)
        @test strain isa FrequencySeries
        @test channels(strain) == (:H1, :L1)
        @test all(isfinite, strain) && !iszero(strain)
        for params in (source, CBCParameters(source), waveform_parameters(g, θ))
            pol = parent(hphc(f, params, g))
            for (i, d) in enumerate(values(network))
                @test parent(strain)[:, i] ==
                    project(pol, sky, d; frequencies = f, start_time = start_t)
            end
        end
    end

    g = IMRPhenomD(; fmin = 20.0)
    model = NetworkModel(g, network, f, start_t, 0.0)
    # Different PSDs, so that exchanging the detectors changes the result.
    metric = NoiseMetric((; H1 = _ -> 1.0e-46, L1 = _ -> 4.0e-46), f)
    Γ = fisher(model, θ, metric)
    @test DD.val(DD.dims(Γ, :row)) == collect(keys(θ))
    @test all(isfinite, Γ)
    @test all(>(0), diag(parent(Γ)))
    h = model(θ)
    entry(name) = Γ[row = DD.At(name), column = DD.At(name)]
    @test entry(:luminosity_distance) ≈
        optimal_snr²(h, metric) / θ.luminosity_distance^2 rtol = 1.0e-10
    @test entry(:geocent_time) ≈
        optimal_snr²(2π .* collect(f) .* parent(h), metric) rtol = 1.0e-5
    single(name) = fisher(
        NetworkModel(g, NamedTuple{(name,)}(network), f, start_t, 0.0),
        θ,
        metric[(name,)],
    )
    @test parent(Γ) ≈ parent(single(:H1)) + parent(single(:L1))
    # A model on another band with as many bins is rejected as well.
    offset = NetworkModel(g, network, f .+ 5, start_t, 0.0)
    @test_throws "origins differ" fisher(offset, θ, metric)
    @test_throws "origins differ" GaussianLikelihood(offset, parent(h), metric)(θ)
    reversed = NetworkModel(g, (; detectors.L1, detectors.H1), f, start_t, 0.0)
    @test_throws "do not match NoiseMetric channels" fisher(reversed, θ, metric)
end

@testitem "FrequencySeries validation and display" begin
    using GWSeries, GWMatchedFiltering

    f = 1.0:1.0:4.0
    series = FrequencySeries(
        ones(ComplexF64, 4, 2);
        frequencies = f,
        start_time = 0.0,
        channels = (:H1, :L1),
    )
    metric = NoiseMetric((; H1 = ones(4), L1 = ones(4)), 1.0)
    ℓ = GaussianLikelihood(identity, series, metric)
    @test ℓ.data === series
    @test ℓ(series) ≈ log_likelihood_ratio(series, series, metric)
    @test GWInference.residual(ℓ, series) isa FrequencySeries
    @test all(iszero, GWInference.residual(ℓ, series))

    # Spacing and channel mismatches are caught at construction.
    @test_throws ArgumentError GaussianLikelihood(
        identity,
        series,
        NoiseMetric((; H1 = ones(4), L1 = ones(4)), 0.5),
    )
    @test_throws ArgumentError GaussianLikelihood(
        identity,
        series[Var = At([:L1, :H1])],
        metric,
    )
    # Epoch mismatch between model output and data is caught on evaluation.
    shifted = FrequencySeries(
        ones(ComplexF64, 4, 2);
        grid_metadata(series)...,
        start_time = 1.0,
    )
    @test_throws ArgumentError ℓ(shifted)
    # Plain-array model with FrequencySeries data works seamlessly.
    plain_ℓ = GaussianLikelihood(_ -> ones(ComplexF64, 4, 2), series, metric)
    @test plain_ℓ((;)) ≈
        log_likelihood_ratio(ones(ComplexF64, 4, 2), parent(series), metric)

    # The origin, reference time and sub-microsecond epoch offsets are compared as well.
    relabelled(; kwargs...) = FrequencySeries(
        ones(ComplexF64, 4, 2);
        grid_metadata(series)...,
        kwargs...,
    )
    @test_throws "origins differ" ℓ(relabelled(; fmin = 2.0))
    @test_throws "reference times differ" ℓ(relabelled(; reference_time = 1.0))
    gps = relabelled(; reference_time = 1126259460.0)
    gps_ℓ = GaussianLikelihood(identity, gps, metric)
    @test_throws "epochs differ" gps_ℓ(relabelled(;
        reference_time = 1126259460.0,
        start_time = 1.0e-7,
    ))

    # A labelled model is checked against the metric when the data are a plain array.
    values = ComplexF64[1 10; 1 10; 1 10; 1 10]
    named = NoiseMetric((; H1 = ones(4), L1 = fill(4.0, 4)), 1.0)
    signal = FrequencySeries(values, f, (:H1, :L1))
    raw_ℓ = GaussianLikelihood(identity, values, named)
    @test raw_ℓ(signal) == log_likelihood_ratio(values, values, named)
    @test GWInference.residual(raw_ℓ, signal) == zero(values)
    mislabelled = signal[Var = At([:L1, :H1])]
    wide = FrequencySeries(values, 1.0:0.5:2.5, (:H1, :L1))
    for g in (raw_ℓ, Base.Fix1(GWInference.residual, raw_ℓ))
        @test_throws "do not match NoiseMetric channels" g(mislabelled)
        @test_throws "spacings differ" g(wide)
    end

    shown = sprint(
        show,
        MIME("text/plain"),
        GaussianLikelihood(
            identity,
            ComplexF64[1, 2, 3],
            NoiseMetric([1.0, 1.0, 1.0], 0.5),
        ),
    )
    @test occursin("(3,)", shown)
    @test !occursin("1.0 + 0.0im", shown)
end
