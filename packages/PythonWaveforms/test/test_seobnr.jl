using TestItems

@testitem "Aqua" setup = [Common] begin
    using Aqua
    Aqua.test_all(PythonWaveforms)
end

@testitem "PySEOBNRGenerator interface" setup = [Common] begin
    using GWSourceParameters: CBCParameters

    g = PySEOBNRGenerator(fref = 30.0)
    # Upstream chooses its own time grid, so the shared contract for explicit times does not apply.
    r = spherical_modes(PARAMS, g; dt = DT)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test size(r.modes) == (length(r.t), 2)
    @test r.modes[:, 2] ≈ conj.(r.modes[:, 1])
    @test abs(r.t[argmax(abs.(r.modes[:, 1]))]) <= DT
    for input in (CBCParameters(PARAMS), waveform_parameters(g, PARAMS))
        @test spherical_modes(input, g; dt = DT) == r
    end
    @test size(hphc(PARAMS, g; dt = DT).h) == (length(r.t), 2)
    higher = PySEOBNRGenerator(fref = 30.0, modes = ((2, 2), (3, 3)))
    @test spherical_modes(PARAMS, higher; dt = DT).mode_indices ==
        ((2, 2), (2, -2), (3, 3), (3, -3))
    # Extra settings reach upstream, whose default is the postadiabatic inspiral.
    @test spherical_modes(
        PARAMS,
        PySEOBNRGenerator(fref = 30.0, postadiabatic = true);
        dt = DT,
    ) !=
        r

    @test_throws ArgumentError waveform_parameters(higher, waveform_parameters(g, PARAMS))
    @test_throws ArgumentError spherical_modes(PARAMS, g; dt = 0.0)
    @test_throws ArgumentError waveform_parameters(g, merge(PARAMS, (; lambda_1 = 1.0)))
    @test_throws ArgumentError waveform_parameters(g, merge(PARAMS, (; eccentricity = 0.1)))
    @test_throws ArgumentError PySEOBNRGenerator(fmin = 20.0, fref = 10.0)
end

@testitem "EOBWaveforms against pySEOBNR" tags = [:reference] setup = [Common] begin
    using EOBWaveforms: SEOBNRv5HM
    # fatou-ignore unused-import: registers the FFT backend used by the comparison
    using FFTW: FFTW
    using GWNoise: InterpolatedPSD

    # Mismatches in the noise of the Einstein Telescope (15 km L) and Cosmic Explorer (40 km).
    # At high spins upstream itself changes by about as much as the looser bounds when its solver
    # tolerances change by a factor of ten.
    bounds = (
        2.0e-6 => (
            "bbh_equal",
            "bbh_unequal",
            "bbh_aligned",
            "bbh_antialigned",
            "bbh_high_ratio",
            "bbh_heavy",
        ),
        3.0e-5 => ("bbh_high_spin",),
        1.5e-4 => ("xas_high_spin",),
    )
    for fmin in (10.0, 20.0), curve in (:ET_COBA_15km, :cosmic_explorer_strain)
        target, reference = SEOBNRv5HM(; fmin), PySEOBNRGenerator(; fmin)
        psd = InterpolatedPSD(curve; interpolation = :loglog)
        for (max_mismatch, ids) in bounds
            cases = applicable_cases(target, reference; ids)
            @test length(cases) == length(ids)
            @testset "$curve from $fmin Hz" begin
                test_td_reference(
                    target,
                    reference,
                    cases;
                    dt = DT,
                    max_mismatch,
                    max_shift = 0.002,
                    whitening = f -> detector_whitening(f, psd; fmin),
                )
            end
        end
    end
end
