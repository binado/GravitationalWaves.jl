using TestItems

@testitem "Gaussian ratio and expected information" begin
    using GWMatchedFiltering, LinearAlgebra, ForwardDiff, DifferentiationInterface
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
    @test ℓ(p) == log_likelihood_ratio(ℓ, p) == log_likelihood_ratio(waveform(p), data, metric)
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
    @test_throws ArgumentError fisher(ℓ, merge(θ, (; label = "x")); parameters = (:a, :label))
    bad = GaussianLikelihood(waveform, reshape(data, :, 1), metric)
    @test_throws DimensionMismatch bad(θ)
    @test_throws DimensionMismatch GaussianLikelihood(waveform, data[1:2], metric)
end

@testitem "DetectorSignal validation and display" begin
    using GWDetectors, GWSeries, GWMatchedFiltering
    g = nothing
    @test_throws ArgumentError DetectorSignal(g, (), 1.0:1.0:4.0, 0.0, 0.0)
    @test_throws MethodError DetectorSignal(g, [detectors.H1], 1.0:1.0:4.0, 0.0, 0.0)
    model = DetectorSignal(g, (detectors.H1,), 1.0:1.0:4.0; start_time = 0.0)
    series = FrequencySeries(ones(4); frequencies = model.frequencies, start_time = 0, channels = (:H1,))
    metric = NoiseMetric(ones(4), 1.0)
    @test GaussianLikelihood(model, series, metric).data === parent(series)
    @test_throws ArgumentError GaussianLikelihood(model, series, NoiseMetric(ones(4), 0.5))
    shifted = FrequencySeries(ones(4); grid_metadata(series)..., minimum_frequency = 2.0)
    @test_throws ArgumentError GaussianLikelihood(model, shifted, metric)
    @test_throws ArgumentError GaussianLikelihood(model, FrequencySeries(ones(4); grid_metadata(series)..., start_time = 1), metric)
    # GPS-scale references must not absorb a sub-microsecond start offset.
    gps = 1126259460.0
    gps_model = DetectorSignal(g, (detectors.H1,), 1.0:1.0:4.0; start_time = 1.0e-7, reference_time = gps)
    gps_data = FrequencySeries(ones(4); frequencies = gps_model.frequencies, start_time = 0.0, reference_time = gps, channels = (:H1,))
    @test_throws ArgumentError GaussianLikelihood(gps_model, gps_data, metric)
    # Equal absolute epochs split differently between reference and start are accepted.
    split_model = DetectorSignal(g, (detectors.H1,), 1.0:1.0:4.0; start_time = 0.0, reference_time = gps + 1)
    split_data = FrequencySeries(ones(4); frequencies = split_model.frequencies, start_time = 1.0, reference_time = gps, channels = (:H1,))
    @test GaussianLikelihood(split_model, split_data, metric).data === parent(split_data)
    shown = sprint(show, MIME("text/plain"), model)
    @test occursin("1 detector(s)", shown) && occursin("4 frequency bins", shown)
    ℓ = GaussianLikelihood(identity, ComplexF64[1, 2, 3], NoiseMetric([1.0, 1.0, 1.0], 0.5))
    @test occursin("(3,)", sprint(show, MIME("text/plain"), ℓ))
    @test !occursin("1.0 + 0.0im", sprint(show, MIME("text/plain"), ℓ))
end
