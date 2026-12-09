using TestItems

@testsnippet Setup_spins begin
    using Distributions
    using ForwardDiff
    using Random
end

@testitem "UniformAlignedSpin is Uniform(-a_max, a_max)" setup = [Common, Setup_spins] begin
    d = UniformAlignedSpin()
    @test d.a_max == 0.05
    @test minimum(d) == -0.05 && maximum(d) == 0.05
    # AlignedSpinChiSimple keeps its own default. This law does not replace it.
    @test AlignedSpinChiSimple().a_max == BNS_SPIN_A_MAX == 0.99

    law = Uniform(-d.a_max, d.a_max)
    for x in (-0.05, -0.02, 0.0, 0.04, 0.05, 0.050001, -0.050001)
        @test logpdf(d, x) ≈ logpdf(law, x)
        @test cdf(d, x) ≈ cdf(law, x)
        @test insupport(d, x) == insupport(law, x)
    end
    for q in (0.0, 0.25, 0.5, 1.0)
        @test quantile(d, q) ≈ quantile(law, q)
        @test cdf(d, quantile(d, q)) ≈ q
    end
    samples = rand(MersenneTwister(8), d, 1000)
    @test all(s -> insupport(d, s), samples)
    @test ForwardDiff.derivative(a -> logpdf(UniformAlignedSpin(; a_max = a), 0.01), 0.05) ≈
        -1 / 0.05
    @test_throws ArgumentError UniformAlignedSpin(; a_max = 0.0)
end
