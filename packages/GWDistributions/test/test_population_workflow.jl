using TestItems

@testsnippet Setup_population_workflow begin
    using Distributions
    using Hubble: FlatLCDM
    import QuasiMonteCarlo
    using QuasiMonteCarlo: OwenScramble, SobolSample
    using Random
    using StructArrays
end

@testitem "Intrinsic and extrinsic population workflow" setup = [
    Common,
    Setup_population_workflow,
] begin
    rate = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0)
    intrinsic = Population(
        OrderedGaussianMassPair(; μ = 1.33, σ = 0.09);
        spin = UniformAlignedSpin(),
        inclination = UniformCosine(),
    )
    sky = extrinsic(RedshiftDistribution(rate, FlatLCDM(67.66, 0.30966)))
    pop = merge(intrinsic, sky)
    names = (
        :source_frame_mass_1,
        :source_frame_mass_2,
        :spin,
        :inclination,
        :redshift,
        :right_ascension,
        :declination,
        :polarization_angle,
        :coa_phase,
    )
    @test colnames(pop) == names

    n = 1024
    iid = rand(Xoshiro(1), pop, n)
    scramble = OwenScramble(; base = 2, rng = Xoshiro(2))
    for alg in (SobolSample(), SobolSample(; R = scramble))
        net = QuasiMonteCarlo.sample(n, pop, alg)
        @test typeof(net) == typeof(iid)
        for events in (iid, net)
            @test length(events) == n
            @test propertynames(events) == names
            scores = logpdf(pop, events)
            @test length(scores) == n
            @test all(isfinite, scores)
            @test scores ≈ logpdf(intrinsic, events) .+ logpdf(sky, events)
            @test logpdf(pop, StructArrays.components(events)) == scores
            @test logpdf(pop, last(events)) ≈ last(scores)
        end
    end
end
