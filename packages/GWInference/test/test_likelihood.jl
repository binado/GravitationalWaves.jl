using TestItems

@testitem "Gaussian ratio and expected information" begin
    using GWMatchedFiltering, LinearAlgebra, ForwardDiff, DifferentiationInterface
    import FiniteDiff

    waveform(p) = [p.a^2 + im * p.b, p.scale * p.a + (1 + im) * p.b, p.b]
    θ = (; a = 1.5, b = -0.2, scale = 2.0)
    metric = NoiseMetric([0.5, 1.5, 0.0], 0.125)
    data = waveform(θ)
    ℓ = GaussianLikelihood(waveform, data, metric)
    p = merge(θ, (; a = 0.7))
    @test signal(ℓ, p) == waveform(p)
    @test residual(ℓ, p) == data - waveform(p)
    @test ℓ(p) == log_likelihood_ratio(ℓ, p) == log_likelihood_ratio(waveform(p), data, metric)
    parameters = (:b, :a)
    derivatives = ([im, 1 + im, 1], [2θ.a, θ.scale, 0])
    expected = [real(dot(u, metric, v)) for u in derivatives, v in derivatives]
    Γ = fisher(waveform, θ, metric; parameters)
    @test Γ isa Symmetric
    @test Γ ≈ expected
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
end
