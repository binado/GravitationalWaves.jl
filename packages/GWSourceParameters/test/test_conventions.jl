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
