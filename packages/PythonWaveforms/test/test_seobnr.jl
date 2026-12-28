using TestItems

@testitem "Aqua" setup = [Common] begin
    using Aqua
    Aqua.test_all(PythonWaveforms)
end

@testitem "PySEOBNRGenerator interface" tags = [:seobnr] setup = [Common] begin
    using EOBWaveforms: SEOBNRv5HM
    using GWSourceParameters: CBCParameters

    @test PySEOBNRGenerator().modes == SEOBNRv5HM().modes
    modes = ((2, 2),)
    g = PySEOBNRGenerator(; fref = 30.0, modes)
    # Upstream chooses its own time grid, so the shared contract for explicit times does not apply.
    r = spherical_modes(PARAMS, g; dt = DT)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test size(r.modes) == (length(r.t), 2)
    @test r.modes[:, 2] ≈ conj.(r.modes[:, 1])
    @test abs(r.t[argmax(abs.(r.modes[:, 1]))]) <= DT
    @test spherical_modes(CBCParameters(PARAMS), g; dt = DT) == r
    @test size(hphc(PARAMS, g; dt = DT).h) == (length(r.t), 2)
    # The time axis does not depend on the selected modes.
    @test spherical_modes(
        PARAMS,
        PySEOBNRGenerator(fref = 30.0, modes = ((3, 3),));
        dt = DT,
    ).t ≈
        r.t
    higher = PySEOBNRGenerator(fref = 30.0, modes = ((2, 2), (3, 3)))
    @test spherical_modes(PARAMS, higher; dt = DT).mode_indices ==
        ((2, 2), (2, -2), (3, 3), (3, -3))
    # Extra settings reach upstream.
    @test spherical_modes(
        PARAMS,
        PySEOBNRGenerator(; fref = 30.0, modes, postadiabatic = false);
        dt = DT,
    ) !=
        r

    @test_throws ArgumentError spherical_modes(PARAMS, g; dt = 0.0)
    @test_throws ArgumentError spherical_modes(
        merge(PARAMS, (; lambda_1 = 1.0)),
        g;
        dt = DT,
    )
    @test_throws ArgumentError spherical_modes(
        merge(PARAMS, (; eccentricity = 0.1)),
        g;
        dt = DT,
    )
    @test_throws ArgumentError PySEOBNRGenerator(fmin = 20.0, fref = 10.0)
end

@testitem "EOBWaveforms against pySEOBNR" tags = [:reference, :seobnr] setup = [
    Common,
] begin
    using EOBWaveforms: SEOBNRv5HM
    # fatou-ignore unused-import: registers the FFT backend used by the comparison
    using FFTW: FFTW
    using GWNoise: InterpolatedPSD

    # Mismatches in the noise of the Einstein Telescope (15 km L) and Cosmic Explorer (40 km).
    # For moderate spins they mostly come from the abrupt start of the time series, and depend on where the
    # samples fall relative to it; they are below 3e-7 with a tapered start.
    # At high spins upstream itself changes by about as much as the looser bounds when its solver
    # tolerances change by a factor of ten.
    bounds = (
        3.0e-6 => (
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
    for fmin in (10.0, 20.0), curve in (
            :ET_COBA_15km,
            :cosmic_explorer_strain,
        ), postadiabatic in (true, false)
        settings = (; fmin, modes = ((2, 2),), postadiabatic)
        target, reference = SEOBNRv5HM(; settings...), PySEOBNRGenerator(; settings...)
        psd = InterpolatedPSD(curve; interpolation = :loglog)
        for (max_mismatch, all_ids) in bounds
            # This one starts too close for the approximation. Upstream then falls back to `false`.
            ids = postadiabatic ? setdiff(all_ids, ("bbh_heavy",)) : all_ids
            cases = applicable_cases(target, reference; ids)
            @test length(cases) == length(ids)
            @testset "$curve from $fmin Hz, postadiabatic = $postadiabatic" begin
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

@testitem "EOBWaveforms higher modes against pySEOBNR" tags = [
    :reference,
    :seobnr,
] setup = [Common] begin
    using EOBWaveforms: SEOBNRv5HM
    # fatou-ignore unused-import: registers the FFT backend used by the comparison
    using FFTW: FFTW
    using GWNoise: InterpolatedPSD

    moderate = (
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_ratio",
        "bbh_heavy",
    )
    # One mode at a time, and all of them for an inclined binary. At high spins the difference in the
    # orbital phase that (2,2) shows is multiplied by m / 2. For equal binaries the odd-m
    # modes vanish. With a tapered start, upstream's postadiabatic inspiral of "bbh_high_ratio" differs from
    # its integrated one by 7e-7 in (3,3) and (4,4), and ours by 1e-11. Upstream's (5,5) itself changes by up to 1e-4 with the tolerances of its solver.
    selections = (
        ((2, 1),) => (
            3.0e-6 => moderate,
            3.0e-5 => ("bbh_high_spin",),
            1.5e-4 => ("xas_high_spin",),
        ),
        ((3, 3),) => (
            2.0e-6 => setdiff(moderate, ("bbh_high_ratio",)),
            5.0e-6 => ("bbh_high_ratio",),
            1.0e-4 => ("bbh_high_spin",),
            5.0e-4 => ("xas_high_spin",),
        ),
        ((4, 4),) => (
            2.0e-6 => ("bbh_equal", setdiff(moderate, ("bbh_high_ratio",))...),
            5.0e-6 => ("bbh_high_ratio",),
            1.0e-4 => ("bbh_high_spin",),
            6.0e-4 => ("xas_high_spin",),
        ),
        ((5, 5),) => (5.0e-5 => moderate, 1.0e-3 => ("bbh_high_spin", "xas_high_spin")),
        ((3, 2),) => (
            3.0e-6 => ("bbh_equal", moderate...),
            1.0e-4 => ("bbh_high_spin",),
            3.0e-4 => ("xas_high_spin",),
        ),
        ((4, 3),) => (
            2.0e-5 => moderate,
            2.0e-4 => ("bbh_high_spin",),
            6.0e-4 => ("xas_high_spin",),
        ),
        ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3), (5, 5)) => (
            3.0e-6 => ("bbh_equal", moderate...),
            3.0e-5 => ("bbh_high_spin",),
            1.5e-4 => ("xas_high_spin",),
        ),
    )
    for fmin in (10.0, 20.0), curve in (:ET_COBA_15km, :cosmic_explorer_strain)
        psd = InterpolatedPSD(curve; interpolation = :loglog)
        for (modes, bounds) in selections, (
                max_mismatch,
                all_ids,
            ) in bounds, postadiabatic in (true, false)
            ids = postadiabatic ? setdiff(all_ids, ("bbh_heavy",)) : all_ids
            settings = (; fmin, modes, postadiabatic)
            target, reference = SEOBNRv5HM(; settings...), PySEOBNRGenerator(; settings...)
            cases = applicable_cases(target, reference; ids)
            @test length(cases) == length(ids)
            @testset "$modes in $curve from $fmin Hz, postadiabatic = $postadiabatic" begin
                test_td_reference(
                    target,
                    reference,
                    cases;
                    dt = DT,
                    max_mismatch,
                    max_shift = 0.002,
                    whitening = f -> detector_whitening(f, psd; fmin),
                    inclinations = (length(modes) == 1 ? nothing : (1.0,)),
                )
            end
        end
    end
end
