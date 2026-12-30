using TestItems

@testsnippet Setup_population_workflow begin
    using Distributions
    using Hubble: FlatLCDM
    import QuasiMonteCarlo
    using QuasiMonteCarlo: OwenScramble, SobolSample
    using Random
    using StructArrays
end

@testitem "Documented population example" setup = [Common, Setup_population_workflow] begin
    rng = Xoshiro(42)
    pop = Population(
        OrderedUniformSourceMassPair(; low = 1.0, high = 2.5);
        inclination = UniformCosine(),
    )
    @test keys(pop) == (:source_frame_mass_1, :source_frame_mass_2, :inclination)
    @test colnames(pop) == (:source_frame_mass_1, :source_frame_mass_2, :inclination)
    @test length(pop) == 3
    @test pop[:inclination] == UniformCosine()
    masses = pop[(:source_frame_mass_1, :source_frame_mass_2)]
    @test colnames(merge(masses, pop[(:inclination,)])) == colnames(pop)

    row = rand(rng, pop)
    @test row isa NamedTuple
    @test keys(row) == colnames(pop)
    @test logpdf(pop, row) isa Real

    events = rand(rng, pop, 1024)
    @test events isa StructVector
    @test length(events) == 1024
    @test propertynames(events) == colnames(pop)
    @test events[1].source_frame_mass_1 == events.source_frame_mass_1[1]
    @test StructArrays.components(events).source_frame_mass_1 === events.source_frame_mass_1
    @test length(logpdf(masses, events)) == 1024

    net = QuasiMonteCarlo.sample(1024, pop, SobolSample())
    @test typeof(net) == typeof(events)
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
