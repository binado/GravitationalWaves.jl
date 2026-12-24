using TestItems

@testsnippet Setup_population begin
    using Distributions
    using ForwardDiff
    using Random
    using StructArrays

    const _POP_MASSES = OrderedUniformSourceMassPair(; low = 1.0, high = 2.5)
    const _POP_COLUMNS = (:source_frame_mass_1, :source_frame_mass_2, :inclination, :spin)

    _population(masses = _POP_MASSES) = Population(
        masses;
        inclination = UniformCosine(),
        spin = Normal(0.0, 0.1),
    )
end

@testitem "Population construction and lookup" setup = [Common, Setup_population] begin
    pop = _population()
    @test keys(pop) == (:source_frame_mass_1, :source_frame_mass_2, :inclination, :spin)
    @test colnames(pop) == _POP_COLUMNS
    @test length(pop) == 4
    @test pop[:source_frame_mass_1] === _POP_MASSES
    @test pop[:source_frame_mass_2] === _POP_MASSES
    @test pop[:inclination] === UniformCosine()

    law = MvNormal([1.0 0.0; 0.0 1.0])
    @test_throws ArgumentError Named{(:a,)}(law)
    @test_throws ArgumentError Population(_POP_MASSES, _POP_MASSES)
    @test_throws ArgumentError Population(_POP_MASSES; source_frame_mass_1 = Uniform())
    @test_throws ArgumentError Population()
    @test_throws ArgumentError Population((;))
    @test_throws ArgumentError Population(; w = Wishart(3, [1.0 0.0; 0.0 1.0]))
    nested = product_distribution((; a = Uniform()))
    @test_throws ArgumentError Population(; nested)
    @test_throws ArgumentError Population(product_distribution((; nested)))
    @test_throws ArgumentError Population(; nested = pop)
end

@testitem "Population selection and merge" setup = [Common, Setup_population] begin
    pop = _population()
    sub = pop[(:source_frame_mass_1, :source_frame_mass_2, :spin)]
    @test sub isa Population
    @test keys(sub) == (:source_frame_mass_1, :source_frame_mass_2, :spin)
    @test sub[:spin] === pop[:spin]

    @test_throws ArgumentError pop[()]
    @test_throws ArgumentError pop[(:source_frame_mass_1,)]
    @test_throws ArgumentError pop[(:spin, :unknown)]
    @test_throws KeyError pop[:unknown]
    joined = merge(pop[(:spin,)], pop[(:source_frame_mass_1, :source_frame_mass_2)])
    @test colnames(joined) == (:source_frame_mass_1, :source_frame_mass_2, :spin)
    @test_throws ArgumentError merge(pop, pop[(:spin,)])
    # Distinct entries can still collide once flattened.
    @test_throws ArgumentError merge(pop, Population(; source_frame_mass_1 = Uniform()))
end

@testitem "Population draws" setup = [Common, Setup_population] begin
    pop = _population()
    events = rand(Xoshiro(1), pop, 16)
    @test events isa StructVector{<:NamedTuple}
    @test length(events) == 16
    @test propertynames(events) == _POP_COLUMNS
    @test events[3] == map(column -> column[3], StructArrays.components(events))
    @test events.spin === StructArrays.components(events).spin

    # Each law consumes the shared stream in declaration order.
    rng = Xoshiro(1)
    masses = rand(rng, pop[:source_frame_mass_1], 16)
    @test events.source_frame_mass_1 == getproperty.(masses, :source_frame_mass_1)
    @test events.source_frame_mass_2 == getproperty.(masses, :source_frame_mass_2)
    @test events.inclination == rand(rng, pop[:inclination], 16)
    @test events.spin == rand(rng, pop[:spin], 16)

    row = rand(Xoshiro(2), pop)
    @test row isa NamedTuple{_POP_COLUMNS, NTuple{4, Float64}}
    @test row == only(rand(Xoshiro(2), pop, 1))

    Random.seed!(3)
    default_row, default_events = rand(pop), rand(pop, 4)
    Random.seed!(3)
    rng = Random.default_rng()
    @test default_row == rand(rng, pop)
    @test default_events == rand(rng, pop, 4)

    @test_throws ArgumentError rand(Xoshiro(1), pop, -1)
    @test_throws ArgumentError rand(pop, -1)

    # Columns keep the element types of their laws.
    mixed = rand(Xoshiro(4), Population(; count = Poisson(3.0), x = Normal()), 4)
    @test eltype(mixed.count) == Int
    @test eltype(mixed.x) == Float64
end

@testitem "Population zero draws" setup = [Common, Setup_population] begin
    pop = _population()
    events = rand(Xoshiro(1), pop, 0)
    @test isempty(events)
    @test propertynames(events) == _POP_COLUMNS
    @test all(isconcretetype ∘ eltype, StructArrays.components(events))
    scores = logpdf(pop, events)
    @test scores isa AbstractVector{Float64}
    @test isempty(scores)
end

@testitem "Population log density" setup = [Common, Setup_population] begin
    pop = _population()
    events = rand(Xoshiro(5), pop, 32)
    masses = [
        logpdf(_POP_MASSES, (e.source_frame_mass_1, e.source_frame_mass_2))
        for e in events
    ]
    inclination = logpdf.(pop[:inclination], events.inclination)
    spin = logpdf.(pop[:spin], events.spin)

    scores = logpdf(pop, events)
    @test scores ≈ masses .+ inclination .+ spin
    @test scores ≈
        [
            logpdf(_POP_MASSES, e) +
                logpdf(UniformCosine(), e.inclination) +
                logpdf(Normal(0.0, 0.1), e.spin)
            for e in events
        ]
    @test logpdf(pop[(:source_frame_mass_1, :source_frame_mass_2)], events) == masses
    @test logpdf(pop[(:spin, :inclination)], events) ≈ inclination .+ spin
    @test logpdf(pop, events[[3, 1]]) == scores[[3, 1]]

    # A correlated law is scored with its joint density, not its marginals.
    law = MvNormal([1.0, -1.0], [2.0 0.9; 0.9 1.2])
    correlated = Population(Named{(:xy_1, :xy_2)}(law))
    draws = rand(Xoshiro(6), correlated, 8)
    @test logpdf(correlated, draws) ≈ [logpdf(law, [e.xy_1, e.xy_2]) for e in draws]

    # Columns of a named tuple, with an unrelated column of another length.
    columns = StructArrays.components(events)
    @test logpdf(pop, columns) == scores
    @test logpdf(pop, merge((; other = [1.0]), columns)) == scores
    outside = merge(columns, (; source_frame_mass_2 = fill(10.0, 32)))
    @test all(==(-Inf), logpdf(pop, outside))

    # One row gives a scalar.
    row = events[7]
    @test logpdf(pop, row) isa Float64
    @test logpdf(pop, row) == only(logpdf(pop, events[7:7]))
    @test logpdf(pop, merge(row, (; other = "label"))) == logpdf(pop, row)

    for absent in (:spin, :source_frame_mass_2)
        kept = filter(!=(absent), _POP_COLUMNS)
        partial = NamedTuple{kept}(columns)
        @test_throws ArgumentError logpdf(pop, partial)
        @test_throws ArgumentError logpdf(pop, StructArray(partial))
        @test_throws ArgumentError logpdf(pop, NamedTuple{kept}(row))
    end
end

@testitem "Population ForwardDiff" setup = [Common, Setup_population] begin
    events = rand(Xoshiro(7), _population(), 8)
    # Every event is inside the support, so the log density is -2 log(high - low) + const.
    score(low) = logpdf(
        _population(OrderedUniformSourceMassPair(; low, high = 2.5)),
        events,
    )
    @test eltype(score(ForwardDiff.Dual(1.0, 1.0))) <: ForwardDiff.Dual
    @test ForwardDiff.derivative(sum ∘ score, 1.0) ≈ 8 * 2 / 1.5

    row = events[1]
    row_score(low) = logpdf(
        _population(OrderedUniformSourceMassPair(; low, high = 2.5)),
        row,
    )
    @test ForwardDiff.derivative(row_score, 1.0) ≈ 2 / 1.5
end

@testitem "Inference for named laws" setup = [Common, Setup_population] begin
    for low in (1.0, ForwardDiff.Dual(1.0, 1.0))
        pair = OrderedUniformSourceMassPair(; low, high = 2.5)
        pop = @inferred Population(pair; spin = Normal(0.0f0, 1.0f0))
        @test (@inferred colnames(pop)) == keys(pop)
        row = @inferred rand(Xoshiro(1), pop)
        events = @inferred rand(Xoshiro(1), pop, 8)
        cols = merge(
            StructArrays.components(events),
            (; source_frame_mass_1 = fill(2.0f0, 8), source_frame_mass_2 = fill(1.5, 8)),
        )
        @test (@inferred logpdf(pop, cols)) isa Vector
        @test (@inferred logpdf(pop, events)) isa Vector
        @test (@inferred logpdf(pop, row)) isa Real
    end
    gaussian = OrderedGaussianMassPair(; μ = 1.4, σ = 0.1)
    mixed = (; source_frame_mass_1 = [1.5f0, 1.0f0], source_frame_mass_2 = [1.25, 1.5])
    @test (@inferred logpdf(Population(gaussian), mixed)) ==
        [logpdf(gaussian, (1.5, 1.25)), -Inf]
    law = Named{(:a, :b)}(MvNormal([1.0 0.2; 0.2 1.0]))
    pop = Population(law)
    events = @inferred rand(pop, 8)
    @test (@inferred logpdf(pop, events)) ≈ [logpdf(law, x) for x in events]
end

@testitem "Joint law batches and densities" setup = [Common, Setup_population] begin
    normal = MvNormal([1.0 0.2; 0.2 1.0])
    for law in (_POP_MASSES, Named{(:a, :b)}(normal))
        draws = @inferred rand(Xoshiro(1), law, 4)
        rng = Xoshiro(1)
        @test draws == [rand(rng, law) for _ in 1:4]
        @test length(rand(law, 3)) == 3
        @test isempty(rand(law, 0))
        @test pdf(law, first(draws)) ≈ exp(logpdf(law, first(draws)))
    end
    @test pdf(Named{(:a, :b)}(normal), (; b = 0.3, a = 0.1)) ≈ pdf(normal, [0.1, 0.3])
end
