using TestItems

@testsnippet Setup_conventions begin
    # The design example: a convention on a caller-owned type.
    struct LogDistance end

    function GWSourceParameters.source_parameters(::LogDistance, θ::NamedTuple)
        return CBCParameters(;
            chirp_mass = θ.Mc,
            mass_ratio = θ.q,
            luminosity_distance = exp(θ.log_distance),
            theta_jn = acos(θ.cos_inclination),
            phase = θ.phase,
            chi_1 = θ.χ₁,
            chi_2 = θ.χ₂,
        )
    end

    # A convention can carry context.
    struct ScaledDistance{T}
        unit::T
    end

    function GWSourceParameters.source_parameters(c::ScaledDistance, θ::NamedTuple)
        distance = c.unit * θ.luminosity_distance
        return source_parameters(merge(θ, (; luminosity_distance = distance)))
    end
end

@testitem "source_parameters" setup = [Common, Setup_conventions] begin
    source = (;
        chirp_mass = 28.0,
        mass_ratio = 0.8,
        chi_1 = 0.2,
        luminosity_distance = 400.0,
        theta_jn = 0.3,
        phase = 0.0,
    )
    joint = merge((; ra = 1.2), source, (; dec = 0.4, geocent_time = 10, label = "a"))

    @testset "joint samples are filtered" begin
        original = deepcopy(joint)
        p = @inferred source_parameters(joint)
        @test p === CBCParameters(source)
        @test p === @inferred source_parameters(Bilby(), joint)
        @test joint === original
        @test_throws "unknown parameter `ra`" CBCParameters(joint)
    end

    @testset "filtering keeps the other checks" begin
        @test_throws ArgumentError source_parameters(Base.structdiff(joint, (; phase = 0)))
        @test_throws ArgumentError source_parameters(merge(joint, (; a_1 = 0.1)))
        @test_throws InconsistentParametersError source_parameters(merge(
            joint,
            (; total_mass = 10.0),
        ))
    end

    @testset "symbols that would be dropped" begin
        symbols = (;
            χ₁ = :chi_1,
            a₂ = :a_2,
            θ₁ = :tilt_1,
            Λ₂ = :lambda_2,
            e = :eccentricity,
        )
        for (key, name) in pairs(symbols)
            θ = merge(Base.structdiff(source, (; chi_1 = 0)), NamedTuple{(key,)}((0.1,)))
            @test_throws "use `$name`" source_parameters(θ)
            @test source_parameters(Symbolic(), θ) isa CBCParameters
        end
        # A sample that also has the bilby name loses nothing.
        @test source_parameters(merge(joint, (; χ₁ = 0.2))) === CBCParameters(source)
        # Other symbols can be unrelated parameters.
        @test source_parameters(merge(joint, (; α = 2.0, z = 1.0))) ===
            CBCParameters(source)
    end

    @testset "custom conventions" begin
        θ = (;
            Mc = 28.0,
            q = 0.8,
            log_distance = log(400.0),
            cos_inclination = cos(0.3),
            phase = 0.1,
            χ₁ = 0.2,
            χ₂ = -0.1,
        )
        p = @inferred source_parameters(LogDistance(), θ)
        @test p isa CBCParameters{Float64, AlignedSpins{Float64}, NoTides, QuasiCircular}
        @test p.luminosity_distance ≈ 400.0
        @test p.theta_jn ≈ 0.3
        @test p.spins === AlignedSpins(0.2, -0.1)
        @test_throws "chi_1" source_parameters(LogDistance(), merge(θ, (; χ₁ = 1.5)))
        @test source_parameters(ScaledDistance(1000.0), joint).luminosity_distance == 4.0e5
    end
end

@testitem "Bilby and Symbolic names" setup = [Common] begin
    θ = (;
        ℳ = 28.0,
        q = 0.8f0,
        χ₁ = 0.2,
        d_L = 400.0,
        θ_JN = 0.3,
        ϕ_c = 0.0,
        α = 1.2,
        δ = -0.4,
        ψ = 0.7,
        t_c = 1126259462,
        label = "a",
    )
    expected = (;
        chirp_mass = 28.0,
        mass_ratio = 0.8f0,
        chi_1 = 0.2,
        luminosity_distance = 400.0,
        theta_jn = 0.3,
        phase = 0.0,
        ra = 1.2,
        dec = -0.4,
        psi = 0.7,
        geocent_time = 1126259462,
        label = "a",
    )
    @test expected === @inferred convert_parameters(Bilby(), θ)
    @test θ === @inferred convert_parameters(Symbolic(), expected)
    @test convert_parameters(Bilby(), expected) === expected
    @test convert_parameters(Symbolic(), θ) === θ
    @test convert_parameters(Bilby(), merge(θ, (; psi_0 = 1))).psi_0 === 1
    @test convert_parameters(Bilby(), (;)) === (;)
    @test expected === @inferred convert_parameters(Bilby())(θ)
    @test source_parameters(expected) === @inferred source_parameters(Symbolic(), θ)
    @test source_parameters(Symbolic(), θ).spins === AlignedSpins(0.2, 0.0)

    # Every source parameter without a `_source` suffix has one symbol.
    names = GWSourceParameters.BILBY_NAMES
    @test allunique(values(names))
    plain = filter(k -> !endswith(String(k), "_source"), GWSourceParameters.CBC_KEYS)
    @test issubset(plain, values(names))
    @test isdisjoint(keys(names), GWSourceParameters.CBC_KEYS)

    @test_throws "same parameter" convert_parameters(Bilby(), (; χ₁ = 0.1, chi_1 = 0.1))
    @test_throws "same parameter" convert_parameters(Symbolic(), (; χ₁ = 0.1, chi_1 = 0.1))
    @test_throws "use `ϕ_c`" convert_parameters(Bilby(), (; φ_c = 0.1))
end
