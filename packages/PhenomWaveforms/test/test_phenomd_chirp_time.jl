using TestItems

@testitem "IMRPhenomD chirp time" begin
    using PhenomWaveforms: phenomd_chirp_time, IMRPhenomDCoefficients, phenomd_phase
    using ForwardDiff: derivative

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
                @test (@inferred phenomd_chirp_time(f, coeffs)) ≈ ref rtol = 1.0e-11
                @test phenomd_chirp_time(f, b, a; chi_1 = t, chi_2 = s) ≈ ref rtol = 1.0e-11
            end
        end
    end

    @testset "phase slopes across all three regions" begin
        coeffs = IMRPhenomDCoefficients(36.8, 29.7, 0.0, 0.0, 50.0, 0.0)
        peak = coeffs.amp.f_max_calc / coeffs.M_sec
        slope(f) = derivative(x -> phenomd_phase(coeffs, x * coeffs.M_sec), f)
        for f in (20.0, 80.0, 180.0)
            @test phenomd_chirp_time(f, coeffs; reference = :peak) ≈
                (slope(peak) - slope(f)) / (2π) rtol = 1.0e-11
        end
        @test phenomd_chirp_time(peak, coeffs) ≈ 0.004556346649455423 rtol = 1.0e-11
        @test iszero(phenomd_chirp_time(peak, coeffs; reference = :peak))
        @test iszero(phenomd_chirp_time(300.0, 36.8, 29.7; reference = :peak))
        @test isfinite(derivative(m -> phenomd_chirp_time(20.0, m, 20.0), 20.0))
        @test_throws ArgumentError phenomd_chirp_time(0.0, coeffs)
        @test_throws ArgumentError phenomd_chirp_time(20.0, coeffs; reference = :unknown)
        @test_throws ArgumentError phenomd_chirp_time(20.0, 30.0, 20.0; chi_1 = 1.1)
    end
end
