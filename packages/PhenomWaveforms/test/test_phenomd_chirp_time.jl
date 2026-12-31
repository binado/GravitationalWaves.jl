using TestItems

@testitem "IMRPhenomD chirp time" begin
    using PhenomWaveforms: chirp_time, IMRPhenomDCoefficients, phenomd_phase
    using ForwardDiff: derivative
    using PhenomWaveforms: IMRPhenomD, CBCParameters
    using GWSourceParameters: Bilby
    source(mass_1, mass_2, chi_1 = 0.0, chi_2 = 0.0) = (;
        mass_1,
        mass_2,
        chi_1,
        chi_2,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    g = IMRPhenomD()

    @testset "LALSuite 8.0.2 SimIMRPhenomDChirpTime" begin
        # Detector-frame solar masses converted with lal.MSUN_SI for the reference.
        for (a, b, s, t, expected) in (
                (
                    36.8,
                    29.7,
                    0.0,
                    0.0,
                    (0.7168179365198981, 0.023156438262480494, 0.008261826139493804),
                ),
                (
                    30.0,
                    20.0,
                    0.5,
                    -0.3,
                    (1.3102643600362136, 0.03410229259851333, 0.010312420947441007),
                ),
                (
                    1.4,
                    1.4,
                    0.0,
                    0.0,
                    (160.68236446312983, 3.9859918663146883, 0.4465405681698928),
                ),
            )
            coeffs = IMRPhenomDCoefficients(a, b, s, t, 50.0, 0.0)
            for (f, ref) in zip((20.0, 80.0, 180.0), expected)
                @test (@inferred chirp_time(f, coeffs)) ≈ ref rtol = 1.0e-11
                @test chirp_time(f, source(a, b, s, t), g) ≈ ref rtol = 1.0e-11
            end
        end
    end

    @testset "phase slopes across all three regions" begin
        coeffs = IMRPhenomDCoefficients(36.8, 29.7, 0.0, 0.0, 50.0, 0.0)
        params = source(36.8, 29.7)
        grid = 10.0:300.0
        expected = chirp_time.(grid, Ref(coeffs); reference = :peak)
        for p in (params, CBCParameters(Bilby(), params))
            @test chirp_time(grid, p, g; reference = :peak) ≈ expected
        end
        peak = coeffs.amp.f_max_calc / coeffs.M_sec
        slope(f) = derivative(x -> phenomd_phase(coeffs, x * coeffs.M_sec), f)
        for f in (20.0, 80.0, 180.0)
            @test chirp_time(f, coeffs; reference = :peak) ≈
                (slope(peak) - slope(f)) / (2π) rtol = 1.0e-11
        end
        @test chirp_time(peak, coeffs) ≈ 0.004556346649455423 rtol = 1.0e-11
        @test iszero(chirp_time(peak, coeffs; reference = :peak))
        @test iszero(chirp_time(300.0, source(36.8, 29.7), g; reference = :peak))
        @test isfinite(derivative(m -> chirp_time(20.0, source(m, 20.0), g), 20.0))
        @test_throws ArgumentError chirp_time(0.0, coeffs)
        @test_throws ArgumentError chirp_time(20.0, coeffs; reference = :unknown)
        @test_throws ArgumentError chirp_time(20.0, source(30.0, 20.0, 1.1), g)
    end
end
