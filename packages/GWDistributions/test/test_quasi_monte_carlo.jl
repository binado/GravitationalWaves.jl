using TestItems

@testsnippet Setup_quasi_monte_carlo begin
    using Distributions
    import QuasiMonteCarlo
    using QuasiMonteCarlo: OwenScramble, RandomSample, SobolSample
    using Random
    using StructArrays

    _sobol(seed) = SobolSample(; R = OwenScramble(; base = 2, rng = Xoshiro(seed)))

    const _QMC_COLUMNS = (:source_frame_mass_1, :source_frame_mass_2, :spin, :inclination)

    _qmc_population(masses = OrderedUniformSourceMassPair(;
        low = 1.0,
        high = 2.5,
    )) = Population(masses; spin = UniformAlignedSpin(), inclination = UniformCosine())

    # Every corner of the unit square, one per column.
    const _CORNERS = [0.0 0.0 1.0 1.0; 0.0 1.0 0.0 1.0]
end

@testitem "QuasiMonteCarlo extension loading" setup = [Common] begin
    # Fresh processes, because this test session already imports QuasiMonteCarlo. Hubble also
    # loads it indirectly, so the extension can be active before the import.
    core = """
    using GWDistributions, Distributions, Random
    extension() = Base.get_extension(GWDistributions, :GWDistributionsQuasiMonteCarloExt)
    pop = Population(OrderedUniformSourceMassPair(; low = 1.0, high = 2.5);
        inclination = UniformCosine(),
    )
    """
    draw_and_score = """
    events = rand(Xoshiro(1), pop, 8)
    @assert length(events) == 8
    @assert all(isfinite, logpdf(pop, events))
    """
    active = """
    @assert extension() !== nothing
    net = QuasiMonteCarlo.sample(8, pop, QuasiMonteCarlo.SobolSample())
    @assert typeof(net) == typeof(rand(pop, 8))
    """
    qmc = "import QuasiMonteCarlo\n"
    for script in (core * draw_and_score, core * qmc * active, qmc * core * active)
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $script`
        @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end
end

@testitem "QuasiMonteCarlo draws" setup = [Common, Setup_quasi_monte_carlo] begin
    pop = _qmc_population()
    n = 2^12
    events = QuasiMonteCarlo.sample(n, pop, _sobol(42))
    @test typeof(events) == typeof(rand(Xoshiro(1), pop, n))
    @test length(events) == n
    @test propertynames(events) == colnames(pop) == _QMC_COLUMNS
    @test all(isfinite, logpdf(pop, events))
    @test all(events.source_frame_mass_1 .>= events.source_frame_mass_2)

    @test QuasiMonteCarlo.sample(16, pop, _sobol(7)) ==
        QuasiMonteCarlo.sample(16, pop, _sobol(7))
    @test QuasiMonteCarlo.sample(16, pop, _sobol(7)) !=
        QuasiMonteCarlo.sample(16, pop, _sobol(8))

    # The smaller and larger of two uniforms on [1, 2.5].
    @test mean(events.source_frame_mass_1) ≈ 2.0 atol = 5.0e-3
    @test mean(events.source_frame_mass_2) ≈ 1.5 atol = 5.0e-3
    @test var(events.source_frame_mass_1) ≈ 1.5^2 / 18 atol = 5.0e-3
    @test var(events.source_frame_mass_2) ≈ 1.5^2 / 18 atol = 5.0e-3
    @test cov(events.source_frame_mass_1, events.source_frame_mass_2) ≈
        1.5^2 / 36 atol = 5.0e-3
    @test mean(events.spin) ≈ 0.0 atol = 1.0e-3
    @test mean(abs2, cos.(events.inclination)) ≈ 1 / 3 atol = 5.0e-3

    # The smaller and larger of two normals have means μ ∓ σ/√π, variances σ²(1 - 1/π) and
    # covariance σ²/π.
    μ, σ = 1.4, 0.1
    gaussian = _qmc_population(OrderedGaussianMassPair(; μ, σ))
    events = QuasiMonteCarlo.sample(n, gaussian, _sobol(99))
    m1, m2 = events.source_frame_mass_1, events.source_frame_mass_2
    @test all(m1 .>= m2)
    @test all(isfinite, logpdf(gaussian, events))
    @test mean(m1) ≈ μ + σ / sqrt(π) atol = 1.0e-3
    @test mean(m2) ≈ μ - σ / sqrt(π) atol = 1.0e-3
    @test var(m1) ≈ σ^2 * (1 - 1 / π) atol = 2.0e-4
    @test var(m2) ≈ σ^2 * (1 - 1 / π) atol = 2.0e-4
    @test cov(m1, m2) ≈ σ^2 / π atol = 2.0e-4
end

@testitem "QuasiMonteCarlo sample types" setup = [Common, Setup_quasi_monte_carlo] begin
    pop = Population(
        OrderedUniformSourceMassPair(; low = 1.0f0, high = 2.0f0);
        flag = Bernoulli(0.2),
        x = Normal(0.0f0, 1.0f0),
    )
    iid = rand(Xoshiro(1), pop, 8)
    for alg in (SobolSample(), QuasiMonteCarlo.HaltonSample())
        events = QuasiMonteCarlo.sample(Int32(8), pop, alg)
        @test typeof(events) == typeof(iid)
        @test length(events) == 8
        @test all(isfinite, logpdf(pop, events))
    end
end

@testitem "QuasiMonteCarlo prefix selection" setup = [Common, Setup_quasi_monte_carlo] begin
    pop = _qmc_population()
    full = QuasiMonteCarlo.sample(16, pop, SobolSample())
    for names in (
            (:source_frame_mass_1, :source_frame_mass_2),
            (:spin, :source_frame_mass_1, :source_frame_mass_2),
        )
        prefix = QuasiMonteCarlo.sample(16, pop[names], SobolSample())
        columns = StructArrays.components(prefix)
        @test keys(columns) == _QMC_COLUMNS[1:length(columns)]
        @test columns == StructArrays.components(full)[keys(columns)]
    end
end

@testitem "QuasiMonteCarlo sample counts" setup = [Common, Setup_quasi_monte_carlo] begin
    pop = _qmc_population()
    for n in (0, -4, 3, 10)
        @test_throws ArgumentError QuasiMonteCarlo.sample(n, pop, SobolSample())
    end
    for n in (0, -4)
        @test_throws ArgumentError QuasiMonteCarlo.sample(n, pop, RandomSample(Xoshiro(1)))
    end
    for n in (1, 10)
        events = QuasiMonteCarlo.sample(n, pop, RandomSample(Xoshiro(1)))
        @test length(events) == n
        @test all(isfinite, logpdf(pop, events))
    end
    @test length(QuasiMonteCarlo.sample(1, pop, SobolSample())) == 1
end

@testitem "Built-in unit transforms" setup = [Common, Setup_quasi_monte_carlo] begin
    U = QuasiMonteCarlo.sample(2^12, 2, _sobol(123))

    @test unit_transform(Uniform(1.0, 3.0), [0.25 0.5]) ≈ [1.5 2.0]
    @test unit_transform(UniformCosine(), [0.5;;]) ≈ [π / 2;;]
    @test all(isfinite, unit_transform(Normal(), [0.0 1.0]))

    μ, Σ = [1.5, -0.5], [2.0 0.9; 0.9 1.2]
    for law in (
            MvNormal(zeros(2), [1.0 0.0; 0.0 1.0]),
            MvNormal(μ, Σ),
            MvNormalCanon([1.0, -2.0], [2.0 0.5; 0.5 1.5]),
        )
        x = unit_transform(law, U)
        @test size(x) == size(U)
        @test vec(mean(x; dims = 2)) ≈ mean(law) atol = 1.0e-2
        @test cov(x; dims = 2) ≈ cov(law) atol = 3.0e-2
        @test all(isfinite, unit_transform(law, _CORNERS))
    end

    normal = MvNormal([0.0, 0.2], [0.1 0.02; 0.02 0.15])
    lognormal = MvLogNormal(normal)
    positive = unit_transform(lognormal, U)
    @test positive == exp.(unit_transform(normal, U))
    @test vec(mean(positive; dims = 2)) ≈ mean(lognormal) atol = 1.0e-2
    @test all(isfinite, unit_transform(lognormal, _CORNERS))

    components = (Uniform(-1.0, 3.0), Normal(2.0, 0.5))
    product = product_distribution(collect(components))
    @test product isa Product
    tuple_product = product_distribution(components...)
    @test tuple_product isa Distributions.ProductDistribution{1, 0}
    expected = [quantile.(components[1], U[1:1, :]); quantile.(components[2], U[2:2, :])]
    named_normal = Population(Named{(:x, :y)}(normal))
    net = QuasiMonteCarlo.sample(8, named_normal, SobolSample())
    @test hcat(net.x, net.y) ==
        transpose(unit_transform(normal, QuasiMonteCarlo.sample(8, 2, SobolSample())))
    for law in (product, tuple_product)
        @test unit_transform(law, U) ≈ expected
        @test all(isfinite, unit_transform(law, _CORNERS))
        events = QuasiMonteCarlo.sample(
            8,
            Population(Named{(:xy_1, :xy_2)}(law)),
            SobolSample(),
        )
        @test propertynames(events) == (:xy_1, :xy_2)
    end

    uniform_pair = OrderedUniformSourceMassPair(; low = 1.0, high = 2.0)
    @test unit_transform(uniform_pair, [0.25; 0.5;;]) ≈ [1.5; 1.25;;]
    @test unit_transform(uniform_pair, _CORNERS) ≈ [1.0 1.0 2.0 2.0; 1.0 1.0 1.0 2.0]

    # P(m₁ ≤ x) = Φ(x)², and Φ(m₂) is uniform on (0, Φ(m₁)).
    component = Normal(1.33, 0.09)
    gaussian_pair = OrderedGaussianMassPair(; μ = 1.33, σ = 0.09)
    @test unit_transform(gaussian_pair, [0.25; 0.5;;]) ≈ quantile.(component, [0.5; 0.25;;])

    # A second coordinate of 1 puts both masses at the same quantile, up to rounding.
    edge = [range(0, 1; length = 10_001)'; ones(1, 10_001)]
    for law in (uniform_pair, gaussian_pair), points in (U, _CORNERS, edge)
        x = unit_transform(law, points)
        @test all(isfinite, x)
        @test all(x[1, :] .>= x[2, :])
    end

    # Laws without a transform or a quantile fail by dispatch.
    bbh = DefaultBBHMassPair(;
        α₁ = 1.5,
        α₂ = 4.0,
        m_break = 35.0,
        μ₁ = 10.0,
        σ₁ = 2.0,
        μ₂ = 35.0,
        σ₂ = 6.0,
        m₁_low = 5.0,
        δm₁ = 4.0,
        λ₀ = 0.55,
        λ₁ = 0.25,
        βq = 1.2,
        m₂_low = 4.0,
        δm₂ = 3.0,
    )
    @test_throws MethodError unit_transform(bbh, U)
    @test_throws MethodError unit_transform(AlignedSpinChiSimple(), U[1:1, :])
end

@testitem "Custom unit transforms" setup = [Common, Setup_quasi_monte_carlo] begin
    abstract type CustomPair <: ContinuousMultivariateDistribution end
    Base.length(::CustomPair) = 2

    struct SumPair <: CustomPair end
    GWDistributions.unit_transform(::SumPair, U::AbstractMatrix{<:Real}) = cumsum(
        U;
        dims = 1,
    )
    struct WrongSizePair <: CustomPair end
    GWDistributions.unit_transform(::WrongSizePair, U::AbstractMatrix{<:Real}) = U[1:1, :]
    struct MissingPair <: CustomPair end

    sample(law) = QuasiMonteCarlo.sample(
        8,
        Population(Named{(:xy_1, :xy_2)}(law); z = Uniform()),
        SobolSample(),
    )

    U = QuasiMonteCarlo.sample(8, 3, SobolSample())
    events = sample(SumPair())
    @test propertynames(events) == (:xy_1, :xy_2, :z)
    @test events.z == U[3, :]
    @test events.xy_1 == U[1, :]
    @test events.xy_2 == U[1, :] .+ U[2, :]

    @test_throws MethodError sample(MissingPair())
    @test_throws DimensionMismatch sample(WrongSizePair())
    @test_throws "returned size (1, 8), expected (2, 8)" sample(WrongSizePair())
end
