using TestItems

@testsnippet Setup_conventions begin
    # The design example: a convention on a caller-owned type.
    struct LogDistance end

    function GWSourceParameters.CBCParameters(::LogDistance, θ::NamedTuple)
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

    function GWSourceParameters.CBCParameters(c::ScaledDistance, θ::NamedTuple)
        distance = c.unit * θ.luminosity_distance
        return CBCParameters(Bilby(), merge(θ, (; luminosity_distance = distance)))
    end
end

@testitem "conventions" setup = [Common, Setup_conventions] begin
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
        p = @inferred CBCParameters(Bilby(), joint)
        @test p === CBCParameters(source)
        @test p === @inferred CBCParameters(Bilby(), joint)
        @test joint === original
        @test_throws "unknown parameter `ra`" CBCParameters(joint)
    end

    @testset "filtering keeps the other checks" begin
        @test_throws ArgumentError CBCParameters(
            Bilby(),
            Base.structdiff(joint, (; phase = 0)),
        )
        @test_throws ArgumentError CBCParameters(Bilby(), merge(joint, (; a_1 = 0.1)))
        @test_throws InconsistentParametersError CBCParameters(
            Bilby(),
            merge(joint, (; total_mass = 10.0)),
        )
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
            @test_throws "use `$name`" CBCParameters(Bilby(), θ)
            @test CBCParameters(Symbolic(), θ) isa CBCParameters
        end
        # A sample that also has the bilby name loses nothing.
        @test CBCParameters(Bilby(), merge(joint, (; χ₁ = 0.2))) === CBCParameters(source)
        # Other symbols can be unrelated parameters.
        @test CBCParameters(Bilby(), merge(joint, (; α = 2.0, z = 1.0))) ===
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
        p = @inferred CBCParameters(LogDistance(), θ)
        @test p isa CBCParameters{Float64, AlignedSpins{Float64}, NoTides, QuasiCircular}
        @test p.luminosity_distance ≈ 400.0
        @test p.theta_jn ≈ 0.3
        @test p.spins === AlignedSpins(0.2, -0.1)
        @test_throws "chi_1" CBCParameters(LogDistance(), merge(θ, (; χ₁ = 1.5)))
        @test CBCParameters(ScaledDistance(1000.0), joint).luminosity_distance == 4.0e5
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
    @test CBCParameters(Bilby(), expected) === @inferred CBCParameters(Symbolic(), θ)
    @test CBCParameters(Symbolic(), θ).spins === AlignedSpins(0.2, 0.0)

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

@testitem "Catalog names" setup = [Common] begin
    base = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 400.0)
    expected = (; base..., theta_jn = 0.0, phase = 0.0)
    catalog(; columns...) = CBCParameters(Catalog(), merge(base, values(columns)))

    @testset "defaults and ignored columns" begin
        @test CBCParameters(expected) === @inferred CBCParameters(Catalog(), base)
        @test catalog(; right_ascension = 1.2, arrival_time = 3.0) ===
            CBCParameters(expected)
        @test_throws "luminosity_distance" CBCParameters(
            Catalog(),
            Base.structdiff(base, (; luminosity_distance = 0)),
        )
    end

    @testset "masses" begin
        masses = (; source_frame_mass_1 = 30.0, source_frame_mass_2 = 25.0, redshift = 0.2)
        θ = (; masses..., luminosity_distance = 400.0)
        p = @inferred CBCParameters(Catalog(), θ)
        @test (p.mass_1, p.mass_2) == (36.0, 30.0)
        # Source-frame masses win over `mass_1/2`, and detector-frame masses over both.
        @test catalog(; masses...) === p
        detector = (; detector_frame_mass_1 = 50.0, detector_frame_mass_2 = 40.0)
        q = catalog(; masses..., detector...)
        @test (q.mass_1, q.mass_2) == (50.0, 40.0)
    end

    @testset "angles" begin
        @test catalog(; inclination = 0.7).theta_jn == 0.7
        @test catalog(; inclination = 0.7, theta_jn = 0.3).theta_jn == 0.3
        @test catalog(; phase = 0.2).phase == 0.2
        @test catalog(; phase = 0.2, coa_phase = 0.4).phase == 0.4
    end

    @testset "spins, tides and eccentricity" begin
        θ = merge(base, (; spin_1z = -0.3, spin_2z = 0.1, chi_1 = 0.5))
        p = @inferred CBCParameters(Catalog(), θ)
        @test p.spins === AlignedSpins(-0.3, 0.1)
        precessing = (; a_1 = 0.5, a_2 = 0.2, tilt_1 = 0.4, tilt_2 = 0.6)
        @test catalog(; precessing..., spin_1z = -0.3).spins ===
            CBCParameters(;
                expected...,
                precessing...,
                a_1 = 0.3,
                tilt_1 = Float64(π),
            ).spins
        @test catalog(; lambda_1 = 400.0, lambda_2 = 600.0, eccentricity = 0.1) ===
            CBCParameters(;
                expected...,
                lambda_1 = 400.0,
                lambda_2 = 600.0,
                eccentricity = 0.1,
            )
        @test_throws ArgumentError catalog(; spin_1z = 1.1)
    end
end
