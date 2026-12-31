using TestItems

@testsnippet Setup_masses begin
    using ForwardDiff
end

@testitem "masses" setup = [Common, Setup_masses] begin
    G = GWSourceParameters
    pairs = [(36.0, 29.0), (50.0, 20.0), (30.0, 30.0), (10.5, 1.4), (1.4, 1.35)]

    @testset "closed forms" begin
        @test chirp_mass(30.0, 30.0) ≈ 30 * 2^(-1 / 5)
        @test total_mass(36.0, 29.0) == 65.0
        @test mass_ratio(40.0, 10.0) == 0.25
        @test inverse_mass_ratio(40.0, 10.0) == 4.0
        @test symmetric_mass_ratio(30.0, 30.0) == 0.25
        @test reduced_mass(40.0, 10.0) == 8.0
        @test symmetric_mass_ratio(1.0, 1.0 + 1.0e-17) <= 0.25
    end

    @testset "round trips" begin
        for (m1, m2) in pairs
            mc, mt, q, eta = chirp_mass(m1, m2),
                total_mass(m1, m2),
                mass_ratio(m1, m2),
                symmetric_mass_ratio(m1, m2)
            @test all(masses_from_total(mt, q) .≈ (m1, m2))
            @test all(masses_from_chirp(mc, q) .≈ (m1, m2))
            @test total_from_chirp(mc, q) ≈ mt
            @test symmetric_from_chirp(mc, mt) ≈ eta
            @test ratio_from_symmetric(eta) ≈ q
            @test ratio_from_m1(m1, mc) ≈ q
            @test 0 < q <= 1 && 0 < eta <= 0.25
        end
    end

    @testset "mass_2 solve" begin
        @test ratio_from_m2(29.0, chirp_mass(36.0, 29.0)) ≈ mass_ratio(36.0, 29.0)
        # No real root in bilby's closed form once (chirp_mass / mass_2)^5 > 27/4.
        @test_throws DomainError ratio_from_m2(1.4, chirp_mass(10.5, 1.4))
    end

    @testset "redshift" begin
        @test detector_mass(30.0, 0.5) == 45.0
        @test source_mass(detector_mass(30.0, 0.3), 0.3) ≈ 30.0
    end

    @testset "automatic differentiation" begin
        d(f, x) = ForwardDiff.derivative(f, x)
        # ∂Mc/∂m1 = Mc (2m1 + 3m2) / (5 m1 (m1 + m2)) at fixed m2.
        exact = chirp_mass(36.0, 29.0) * (2 * 36.0 + 3 * 29.0) / (5 * 36.0 * (36.0 + 29.0))
        @test d(m -> chirp_mass(m, 29.0), 36.0) ≈ exact rtol = 1.0e-12
        for f in (
                m -> total_mass(m, 29.0),
                m -> mass_ratio(m, 29.0),
                m -> symmetric_mass_ratio(m, 29.0),
                m -> reduced_mass(m, 29.0),
                m -> masses_from_total(m, 0.8)[2],
                m -> masses_from_chirp(m, 0.8)[1],
                m -> total_from_chirp(m, 0.8),
                m -> symmetric_from_chirp(20.0, m + 30),
                m -> ratio_from_symmetric(m / 100),
                m -> ratio_from_m1(36.0, m),
                m -> ratio_from_m2(m + 29, 28.0),
                m -> detector_mass(m, 0.5),
                m -> source_mass(m, 0.5),
            )
            @test isfinite(d(f, 20.0))
        end
        @test @inferred(chirp_mass(ForwardDiff.Dual(36.0, 1.0), 29.0)) isa ForwardDiff.Dual
    end
end
