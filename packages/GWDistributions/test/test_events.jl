using TestItems

@testsnippet Setup_events begin
    using Distributions
    using Hubble: FlatLCDM
    using Random
    using StructArrays

    const _EV_REDSHIFT = RedshiftDistribution(
        MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0),
        FlatLCDM(67.66, 0.30966);
        maximum_redshift = 5.0,
        n_grid = 201,
    )
    const _EV_COLUMNS = (
        :redshift,
        :right_ascension,
        :declination,
        :polarization_angle,
        :coa_phase,
    )
end

@testitem "extrinsic entries" setup = [Common, Setup_events] begin
    pop = extrinsic(_EV_REDSHIFT)
    @test pop isa Population
    @test keys(pop) == _EV_COLUMNS
    @test colnames(pop) == _EV_COLUMNS
    @test pop[:redshift] === _EV_REDSHIFT
    @test pop[:right_ascension] == Uniform(0, 2π)
    @test pop[:polarization_angle] == Uniform(0, π)
    @test pop[:coa_phase] == Uniform(0, 2π)
end

@testitem "extrinsic declination" setup = [Common, Setup_events] begin
    law = extrinsic(_EV_REDSHIFT)[:declination]
    @test minimum(law) ≈ -π / 2
    @test maximum(law) ≈ π / 2
    @test insupport(law, 0.0)
    @test !insupport(law, -1.6) && !insupport(law, 1.6)
    @test logpdf(law, -1.6) == -Inf && logpdf(law, 1.6) == -Inf

    # Asymmetric points, so a flipped sign fails.
    δ = [-1.5, -0.7, 0.0, 0.3, 1.2]
    @test cdf.(law, δ) ≈ (sin.(δ) .+ 1) ./ 2
    @test logpdf.(law, δ) ≈ log.(cos.(δ) ./ 2)
    @test cdf(law, -π / 2) ≈ 0.0 atol = 1.0e-15
    @test cdf(law, π / 2) ≈ 1.0

    p = [0.0, 0.1, 0.5, 0.8, 1.0]
    @test quantile.(law, p) ≈ asin.(2 .* p .- 1)

    rng = Xoshiro(11)
    u = [rand(rng) for _ in 1:64]
    @test rand(Xoshiro(11), law, 64) ≈ asin.(2 .* u .- 1)
end

@testitem "extrinsic merged with an intrinsic population" setup = [
    Common,
    Setup_events,
] begin
    intrinsic = Population(
        OrderedUniformSourceMassPair(; low = 1.0, high = 2.5);
        inclination = UniformCosine(),
    )
    outer = extrinsic(_EV_REDSHIFT)
    pop = merge(intrinsic, outer)
    @test colnames(pop) == (colnames(intrinsic)..., _EV_COLUMNS...)
    @test colnames(merge(outer, intrinsic)) ==
        (:source_frame_mass_1, :source_frame_mass_2, _EV_COLUMNS..., :inclination)

    events = rand(Xoshiro(12), pop, 128)
    @test propertynames(events) == colnames(pop)
    @test all(column -> all(isfinite, column), StructArrays.components(events))
    scores = logpdf(pop, events)
    @test length(scores) == 128
    @test all(isfinite, scores)
    @test scores ≈ logpdf(intrinsic, events) .+ logpdf(outer, events)
end
