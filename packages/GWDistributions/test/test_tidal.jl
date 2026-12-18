using TestItems

@testsnippet Setup_tidal begin
    using Distributions
    using ForwardDiff
    using Random
end

@testitem "UniformTidal is Uniform(0, lambda_max)" setup = [Common, Setup_tidal] begin
    d = UniformTidal()
    @test d.lambda_max == 2000.0
    @test minimum(d) == 0.0 && maximum(d) == 2000.0
    law = Uniform(0.0, d.lambda_max)
    for x in (0.0, 1.0, 2000.0, -0.1, 2000.1)
        @test logpdf(d, x) ≈ logpdf(law, x)
        @test cdf(d, x) ≈ cdf(law, x)
        @test insupport(d, x) == insupport(law, x)
    end
    for q in (0.0, 0.3, 1.0)
        @test quantile(d, q) ≈ quantile(law, q)
        @test cdf(d, quantile(d, q)) ≈ q
    end
    samples = rand(MersenneTwister(9), d, 1000)
    @test all(s -> insupport(d, s), samples)
    @test ForwardDiff.derivative(
        λ -> logpdf(UniformTidal(; lambda_max = λ), 10.0),
        2000.0,
    ) ≈
        -1 / 2000.0
    @test_throws ArgumentError UniformTidal(; lambda_max = -1.0)
end
