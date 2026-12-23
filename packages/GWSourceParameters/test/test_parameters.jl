using TestItems

@testsnippet Setup_parameters begin
    using ForwardDiff

    const BASE = (luminosity_distance = 400.0, theta_jn = 0.3, phase = 1.0)
end

@testitem "CBCParameters construction" setup = [Common, Setup_parameters] begin
    m1, m2 = 36.0, 29.0

    @testset "components follow the keys" begin
        p = @inferred CBCParameters(merge((mass_1 = m1, mass_2 = m2), BASE))
        @test p isa CBCParameters{Float64, AlignedSpins{Float64}, NoTides, QuasiCircular}
        @test p.spins === AlignedSpins(0.0, 0.0)

        p = @inferred CBCParameters(merge((mass_1 = m1, mass_2 = m2, chi_2 = -0.2), BASE))
        @test p.spins === AlignedSpins(0.0, -0.2)

        p = @inferred CBCParameters(merge(
            (mass_1 = m1, mass_2 = m2, a_1 = 0.3, tilt_1 = 1.0),
            BASE,
        ))
        @test p.spins === PrecessingSpins(0.3, 0.0, 1.0, 0.0, 0.0, 0.0)

        p = @inferred CBCParameters(merge(
            (mass_1 = 1.5, mass_2 = 1.3, lambda_2 = 300.0),
            BASE,
        ))
        @test p.tides === Tides(0.0, 300.0)

        p = @inferred CBCParameters(merge(
            (mass_1 = m1, mass_2 = m2, eccentricity = 0.1),
            BASE,
        ))
        @test p.orbit === Eccentric(0.1)
    end

    @testset "keyword form and mass conversions" begin
        p = CBCParameters(;
            chirp_mass = chirp_mass(m1, m2),
            mass_ratio = mass_ratio(m1, m2),
            BASE...,
        )
        @test p.mass_1 ≈ m1
        @test p.mass_2 ≈ m2
        z = 0.1
        p = CBCParameters(; mass_1_source = m1, mass_2_source = m2, redshift = z, BASE...)
        @test p.mass_1 ≈ m1 * (1 + z)
    end

    @testset "positional promotion" begin
        p = CBCParameters(36, 29.0f0, 400.0, 0.3, 1.0, AlignedSpins(0.1f0, 0))
        @test p isa CBCParameters{Float64, AlignedSpins{Float32}}
        @test p.tides === NoTides() && p.orbit === QuasiCircular()
    end

    @testset "errors" begin
        @test_throws ArgumentError CBCParameters(merge(
            (mass_1 = m1, mass_2 = m2, spin = 0.1),
            BASE,
        ))
        @test_throws ArgumentError CBCParameters((
            mass_1 = m1,
            mass_2 = m2,
            theta_jn = 0.3,
            phase = 1.0,
        ))
        @test_throws ArgumentError CBCParameters(merge(
            (mass_1 = m1, mass_2 = m2, chi_1 = 0.1, a_2 = 0.1),
            BASE,
        ))
        @test_throws ArgumentError CBCParameters(merge((chirp_mass = 28.0,), BASE))
        @test_throws ArgumentError CBCParameters(;
            chirp_mass = 30.0,
            total_mass = 50.0,
            BASE...,
        )
        binary = (; BASE..., mass_1 = 30.0, mass_2 = 20.0, redshift = 1.0)
        @test CBCParameters(; binary..., total_mass_source = 25.0).mass_1 == 30.0
        conflict = (; binary..., total_mass_source = 100.0)
        @test_throws InconsistentParametersError CBCParameters(conflict)
        @test CBCParameters(conflict; check_consistency = false).mass_1 == 30.0
        @test_throws InconsistentParametersError CBCParameters(;
            binary...,
            chirp_mass_source = 10.0,
        )
        bad = merge((mass_1 = m1, mass_2 = m2, chirp_mass = 20.0), BASE)
        @test_throws InconsistentParametersError CBCParameters(bad)
        @test CBCParameters(bad; check_consistency = false).mass_1 == m1
    end

    @testset "NamedTuple round trip" begin
        for extra in (
                (;),
                (chi_1 = 0.2, chi_2 = -0.1),
                (a_1 = 0.3, tilt_2 = 2.0),
                (lambda_1 = 100.0, lambda_2 = 0.0),
                (eccentricity = 0.05,),
            )
            p = CBCParameters(merge((mass_1 = m1, mass_2 = m2), BASE, extra))
            @test CBCParameters(NamedTuple(p)) === p
        end
    end

    @testset "replacing components" begin
        p = CBCParameters(merge((mass_1 = m1, mass_2 = m2), BASE))
        q = CBCParameters(p; tides = Tides(0.0, 400.0), orbit = Eccentric(0.1))
        @test q.tides === Tides(0.0, 400.0) && q.orbit === Eccentric(0.1)
        @test q.spins === p.spins && q.mass_1 === p.mass_1
    end

    @testset "ForwardDiff through the keyword form" begin
        function component_sum(x)
            p = CBCParameters(; chirp_mass = x[1], mass_ratio = x[2], chi_1 = x[3], BASE...)
            return p.mass_1 + p.mass_2 + p.spins.chi_1
        end
        x = [28.0, 0.8, 0.1]
        expected = ForwardDiff.gradient(
            y -> sum(chirp_mass_and_mass_ratio_to_component_masses(y[1], y[2])) + y[3],
            x,
        )
        @test ForwardDiff.gradient(component_sum, x) ≈ expected
    end
end

@testitem "component conversions" setup = [Common] begin
    @testset "spins" begin
        aligned = AlignedSpins(-0.3, 0.2)
        wide = PrecessingSpins(aligned)
        @test wide === PrecessingSpins(0.3, 0.2, Float64(π), 0.0, 0.0, 0.0)
        @test AlignedSpins(wide) === aligned
        @test AlignedSpins(aligned) === aligned
        @test PrecessingSpins(wide) === wide
        # A zero magnitude is aligned whatever its tilt.
        @test AlignedSpins(PrecessingSpins(0.0, 0.5, 1.0, 0.0, 0.0, 0.0)) ===
            AlignedSpins(0.0, 0.5)
        @test_throws ArgumentError AlignedSpins(PrecessingSpins(
            0.3,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
        ))
        # Narrow element types keep the exact anti-aligned angle and promote to it.
        for aligned in (AlignedSpins(-0.3f0, 0.2f0), AlignedSpins(-1, 0))
            wide = PrecessingSpins(aligned)
            @test wide.tilt_1 === Float64(π)
            @test AlignedSpins(wide) ==
                AlignedSpins(Float64.((aligned.chi_1, aligned.chi_2))...)
        end
        big_wide = PrecessingSpins(AlignedSpins(big"-0.3", big"0.2"))
        @test big_wide isa PrecessingSpins{BigFloat}
        big_back = AlignedSpins(big_wide)
        @test big_back.chi_1 == big"-0.3" && big_back.chi_2 == big"0.2"
    end

    @testset "tides and orbit" begin
        @test NoTides(Tides(0.0, 0.0)) === NoTides()
        @test_throws ArgumentError NoTides(Tides(0.0, 1.0))
        @test QuasiCircular(Eccentric(0.0)) === QuasiCircular()
        @test_throws ArgumentError QuasiCircular(Eccentric(0.1))
    end
end
