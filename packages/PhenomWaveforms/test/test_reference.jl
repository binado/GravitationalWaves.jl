using TestItems

@testsnippet Setup_acceptance_reference begin
    using Test
    using PhenomWaveforms
    using LALWaveforms: LALWaveformGenerator
    using AbstractWaveformsTests
    using AbstractWaveforms: approximant, fref, fmin, fmax

    # The LAL-backed `LALWaveformGenerator` is the reference generator. It needs the LAL shared libraries
    # (`LALWAVEFORMS_LIBDIR` or a saved preference). Missing libraries warn-skip locally in default
    # `Pkg.test()` and fail in CI or explicit `just test-reference-phenom-waveforms` selections.
    include("lal_availability.jl")

    # The LAL generator with the same approximant and options as the native `g`.
    function lal_twin(g)
        common = (; fref = fref(g), fmin = fmin(g), fmax = fmax(g))
        options = g isa TaylorF2 ?
            (;
                g.pn_spin_order,
                g.pn_phase_order,
                g.pn_amplitude_order,
                cutoff = g.cutoff === :isco ? :default : nothing,
            ) :
            g isa Union{IMRPhenomXP, IMRPhenomXPHM} ?
                (; lal_dict = Dict("ThresholdMband" => 0.0, "PrecThresholdMband" => 0.0)) :
                (; pn_amplitude_order = g.pn_amplitude_order)
        return LALWaveformGenerator(approximant(g); common..., options...)
    end

    # The native TaylorF2 goes beyond LAL's. These are the highest orders at which both have all terms.
    reference_options(name) = name == "TaylorF2" ?
        (; pn_phase_order = 7, pn_spin_order = 6) :
        (;)
    function generator(name; kw...)
        options = merge(reference_options(name), values(kw))
        return getproperty(PhenomWaveforms, Symbol(name))(; options...)
    end
    struct FixtureParameters{G}
        generator::G
    end
    (f::FixtureParameters)(case) = fixture_parameters(f.generator, case)

    function report_reference_measurement(
        g,
        twin,
        id,
        params,
        grid;
        pointwise = false,
        whitening = nothing,
    )
        actual = hphc(grid, params, g)
        expected = hphc(grid, params, twin)
        W = AbstractWaveformsTests.resolve_whitening(whitening, grid, 2, (g, twin))
        mm = mismatch(actual, expected, W, grid; maximize = :time_phase)
        if pointwise
            errors = [
                maximum(abs, actual[:, i] .- expected[:, i]) / maximum(abs, expected[:, i])
                for i in axes(actual, 2)
            ]
            @info "LAL reference measurement" model = approximant(g) case = id fref = fref(
                g,
            ) mismatch = mm pointwise = maximum(errors)
        else
            @info "LAL reference measurement" model = approximant(g) case = id mismatch = mm
        end
        return actual, expected
    end

    const CASES_BY_ID = default_cases()
    const BBH = fd_parameters(CASES_BY_ID["bbh_unequal"])
    const BNS = fd_parameters(CASES_BY_ID["bns"])
    const ALIGNED = (chi_1 = 0.5, chi_2 = 0.3)
    const ANTIALIGNED = (chi_1 = -0.5, chi_2 = 0.3)
    const IDS = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_spin",
        "bbh_high_ratio",
        "bbh_light",
        "bns",
        "bns_aligned",
        "nsbh",
    )
    # Pointwise agreement is checked to `rtol` relative to the peak below; `MAX_MISMATCH` is a
    # roundoff-level bound on the time/phase-maximized mismatch.
    const MAX_MISMATCH = 1.0e-14

    # (name, approximant, parameters, generator keywords, rtol)
    const CASES = [
        ("XAS equal mass", "IMRPhenomXAS", merge(BBH, (; mass_2 = 36.0)), (;), 1.0e-10),
        ("XAS unequal mass", "IMRPhenomXAS", BBH, (;), 1.0e-10),
        ("XAS aligned", "IMRPhenomXAS", merge(BBH, ALIGNED), (;), 1.0e-10),
        ("XAS antialigned", "IMRPhenomXAS", merge(BBH, ANTIALIGNED), (;), 1.0e-10),
        (
            "XAS high spin",
            "IMRPhenomXAS",
            merge(BBH, (; chi_1 = 0.99, chi_2 = 0.99)),
            (;),
            1.0e-10,
        ),
        (
            "XAS high ratio",
            "IMRPhenomXAS",
            merge(BBH, (; mass_1 = 100.0, mass_2 = 1.0, chi_1 = 0.2)),
            (;),
            1.0e-10,
        ),
        (
            "XAS light",
            "IMRPhenomXAS",
            merge(BNS, (; mass_1 = 5.0, mass_2 = 3.0)),
            (;),
            1.0e-10,
        ),
        (
            "XAS heavy cutoff",
            "IMRPhenomXAS",
            merge(BBH, (; mass_1 = 180.0, mass_2 = 120.0)),
            (;),
            1.0e-10,
        ),
        (
            "XAS reference zero",
            "IMRPhenomXAS",
            merge(BBH, ALIGNED),
            (; fref = 0.0),
            1.0e-10,
        ),
        (
            "XAS reference alternate",
            "IMRPhenomXAS",
            merge(BBH, ALIGNED),
            (; fref = 30.0),
            1.0e-10,
        ),
        ("XAS amplitude order", "IMRPhenomXAS", BBH, (; pn_amplitude_order = 3), 1.0e-10),
        (
            "XAS noninteger limits",
            "IMRPhenomXAS",
            BBH,
            (; fmin = 20.1, fmax = 200.3),
            1.0e-10,
        ),
        ("D equal mass", "IMRPhenomD", merge(BBH, (; mass_2 = 36.0)), (;), 1.0e-10),
        ("D unequal mass", "IMRPhenomD", BBH, (;), 1.0e-10),
        ("D aligned spins", "IMRPhenomD", merge(BBH, ALIGNED), (;), 1.0e-10),
        ("D anti-aligned spins", "IMRPhenomD", merge(BBH, ANTIALIGNED), (;), 1.0e-10),
        (
            "D high spin",
            "IMRPhenomD",
            merge(BBH, (; chi_1 = 0.9, chi_2 = 0.9)),
            (;),
            1.0e-10,
        ),
        (
            "D extreme mass ratio",
            "IMRPhenomD",
            merge(BBH, (; mass_1 = 60.0, mass_2 = 7.0, chi_1 = 0.4)),
            (;),
            1.0e-10,
        ),
        ("D light", "IMRPhenomD", merge(BNS, (; mass_1 = 5.0, mass_2 = 3.0)), (;), 1.0e-10),
        (
            "D chirp mass and mass ratio",
            "IMRPhenomD",
            (
                chirp_mass = 28.0,
                mass_ratio = 0.8,
                luminosity_distance = 400.0,
                theta_jn = 1.0,
                phase = 0.4,
                a_1 = 0.2,
                a_2 = 0.1,
                tilt_1 = 0.0,
                tilt_2 = 0.0,
            ),
            (;),
            1.0e-10,
        ),
        (
            "D other reference frequency",
            "IMRPhenomD",
            merge(BBH, ALIGNED),
            (; fref = 30.0),
            1.0e-10,
        ),
        (
            "D zero reference frequency",
            "IMRPhenomD",
            merge(BBH, ALIGNED),
            (; fref = 0.0),
            1.0e-10,
        ),
        (
            "D maximum frequency",
            "IMRPhenomD",
            merge(BBH, ALIGNED),
            (; fmax = 300.0),
            1.0e-10,
        ),
        ("D amplitude order", "IMRPhenomD", BBH, (; pn_amplitude_order = 3), 1.0e-10),
        ("F2 BNS", "TaylorF2", BNS, (;), 1.0e-10),
        ("F2 NSBH", "TaylorF2", merge(BNS, (; mass_1 = 8.0, mass_2 = 1.4)), (;), 1.0e-10),
        ("F2 BBH", "TaylorF2", BBH, (;), 1.0e-10),
        (
            "F2 aligned spins",
            "TaylorF2",
            merge(BNS, (; chi_1 = 0.05, chi_2 = 0.02)),
            (;),
            1.0e-10,
        ),
        ("F2 anti-aligned spins", "TaylorF2", merge(BBH, ANTIALIGNED), (;), 1.0e-10),
        (
            "F2 other reference frequency",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; fref = 25.0),
            1.0e-10,
        ),
        ("F2 maximum frequency", "TaylorF2", BNS, (; fmax = 400.0), 1.0e-10),
        (
            "F2 BBH past ISCO",
            "TaylorF2",
            BBH,
            (; fmax = 400.0, cutoff = nothing),
            1.0e-10,
        ),
        ("F2 BBH no cutoff", "TaylorF2", BBH, (; cutoff = nothing), 1.0e-10),
        ("F2 BBH ISCO with higher fmax", "TaylorF2", BBH, (; fmax = 400.0), 1.0e-10),
        ("F2 BBH ISCO with lower fmax", "TaylorF2", BBH, (; fmax = 50.0), 1.0e-10),
        (
            "F2 phase order 7",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_phase_order = 7),
            1.0e-10,
        ),
        (
            "F2 phase order 4",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_phase_order = 4),
            1.0e-10,
        ),
        (
            "F2 phase order 6",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_phase_order = 6),
            1.0e-10,
        ),
        (
            "F2 phase order 0",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_phase_order = 0),
            1.0e-10,
        ),
        (
            "F2 spin order 3",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_spin_order = 3),
            1.0e-10,
        ),
        (
            "F2 spin order 5",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_spin_order = 5),
            1.0e-10,
        ),
        (
            "F2 spin order 0",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_spin_order = 0),
            1.0e-10,
        ),
        (
            "F2 amplitude order 3",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_amplitude_order = 3),
            1.0e-10,
        ),
        (
            "F2 amplitude order -1",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_amplitude_order = -1),
            1.0e-10,
        ),
        (
            "F2 amplitude order 7",
            "TaylorF2",
            merge(BNS, ALIGNED),
            (; pn_amplitude_order = 7),
            1.0e-10,
        ),
    ]
end

@testitem "comparison with LAL" tags = [:reference] setup = [
    Setup_acceptance_reference,
] begin
    if !lal_available()
        if get(ENV, "CI", "") == "true" || "reference" in ARGS || "all" in ARGS
            error(
                "LAL is not configured: set LALWAVEFORMS_LIBDIR before selecting reference tests",
            )
        end
        @warn "Skipping LAL comparisons: set LALWAVEFORMS_LIBDIR to run them"
    else
        grid = range(0.0, 1024.0; step = 0.25)
        for name in ("TaylorF2", "IMRPhenomD", "IMRPhenomXAS")
            g = generator(name; fmax = 1024.0)
            test_reference(
                g,
                lal_twin(g),
                applicable_cases(g, lal_twin(g); ids = IDS);
                grid,
                max_mismatch = MAX_MISMATCH,
                rtol = 1.0e-10,
                exact_support = true,
            )
        end

        @testset "options" begin
            for (name, approximant, params, kw, rtol) in CASES
                g = generator(approximant; kw...)
                test_reference(
                    g,
                    lal_twin(g),
                    [(name, params)];
                    grid,
                    parameters = identity,
                    max_mismatch = MAX_MISMATCH,
                    rtol,
                    exact_support = true,
                )
            end
        end

        @testset "TaylorF2 BNS ISCO cutoff" begin
            bns14 = merge(BNS, (; mass_1 = 1.4, mass_2 = 1.4))
            g = generator("TaylorF2")
            test_reference(
                g,
                lal_twin(g),
                [("BNS 1.4+1.4 ISCO", bns14)];
                grid = range(0.0, 2048.0; step = 0.25),
                parameters = identity,
                max_mismatch = MAX_MISMATCH,
                rtol = 1.0e-10,
                exact_support = true,
            )
        end

        @testset "other grids" begin
            for approximant in ("IMRPhenomD", "TaylorF2", "IMRPhenomXAS"), df in (
                    0.125,
                    1.0 / 3.0,
                    1.0,
                )
                g = generator(approximant)
                test_reference(
                    g,
                    lal_twin(g),
                    [("df = $df", merge(BBH, ALIGNED))];
                    grid = range(0, 512; step = df),
                    parameters = identity,
                    max_mismatch = MAX_MISMATCH,
                    rtol = 1.0e-10,
                )
            end
        end

        # XP aligned/high-ratio: the native MSA init uses factored degenerate-root
        # forms (#176), so it is accurate where LAL's Float64 coefficient
        # differences cancel ~8 digits; pointwise sits ~2.6e-9 (aligned) /
        # ~3.3e-8 (high-ratio) from LAL on macOS, mismatch at roundoff.
        # XPHM aligned is limited by LAL's angle interpolation (native
        # BigFloat-verified to ~2e-9 in #176). That error is roundoff noise:
        # it reaches 3.7e-6 pointwise and 1.7e-11 in mismatch depending on the
        # machine and math library, so its bounds leave room for both.
        # Colored L1/S1 mismatches are asserted at 10x the flat bound: PSD
        # weighting concentrates the norm where the XPHM error lives
        # (measured colored/flat ratio at most ~5; XP stays at roundoff).
        detector_Ws = (
            (:L1, detector_whitening(grid, :L1)),
            (:S1, detector_whitening(grid, :S1)),
        )
        @testset "precessing" begin
            for G in (IMRPhenomXP, IMRPhenomXPHM), ref in (50.0, 30.0)
                g = G(; fref = ref)
                twin = lal_twin(g)
                cases = applicable_cases(
                    g,
                    twin;
                    ids = ("bbh_precessing", "bbh_equal", "bbh_aligned", "bbh_high_ratio"),
                )
                for (id, case) in cases
                    actual, expected = report_reference_measurement(
                        g,
                        twin,
                        id,
                        fixture_parameters(g, case),
                        grid;
                        pointwise = true,
                    )
                    noisy_xphm = G === IMRPhenomXPHM && id == "bbh_aligned"
                    pointwise_bound = G === IMRPhenomXP ?
                        (
                            id == "bbh_high_ratio" ?
                                1.0e-7 :
                                id == "bbh_aligned" ? 1.0e-8 : 1.0e-10
                        ) :
                        (noisy_xphm ? 1.0e-5 : 1.2e-6)
                    mismatch_bound = G === IMRPhenomXP ?
                        1.0e-14 :
                        (noisy_xphm ? 1.0e-10 : 2.0e-12)
                    test_reference(
                        g,
                        twin,
                        [(id, case)];
                        grid,
                        parameters = FixtureParameters(g),
                        max_mismatch = mismatch_bound,
                        rtol = pointwise_bound,
                    )
                    for (detector, W) in detector_Ws
                        colored = mismatch(
                            actual,
                            expected,
                            W,
                            grid;
                            maximize = :time_phase,
                        )
                        @info "LAL reference measurement" model = approximant(
                            g,
                        ) case = id fref = fref(g) detector mismatch = colored
                        @test colored <= 10 * mismatch_bound
                    end
                end
            end
        end

        tidal = IMRPhenomXAS_NRTidalv3()
        tidal_twin = lal_twin(tidal)
        # The macOS maximum 6.09e-7 is dominated by the LAL endpoint; see PR #174.
        for (id, case) in applicable_cases(
                tidal;
                ids = ("bns", "bns_aligned"),
            ), lambdas in (
                nothing,
                (lambda_1 = 1500.0, lambda_2 = 1200.0),
                (lambda_1 = 0.0, lambda_2 = 0.0),
            )
            p = fixture_parameters(tidal, case)
            lambdas === nothing || (p = merge(p, lambdas))
            report_reference_measurement(tidal, tidal_twin, "$id lambdas=$lambdas", p, grid)
            if lambdas !== nothing && iszero(lambdas.lambda_1)
                # LAL's tidal approximant excludes this requested upper bin.
                @test all(iszero, hphc(grid, p, tidal_twin)[end, :])
                @test any(!iszero, hphc(grid, p, tidal)[end, :])
                interior = flat_whitening(
                    grid;
                    nchannels = 2,
                    fmin = fmin(tidal),
                    fmax = last(grid) - step(grid),
                )
                report_reference_measurement(
                    tidal,
                    tidal_twin,
                    "$id zero-tide interior",
                    p,
                    grid;
                    whitening = interior,
                )
                test_reference(
                    tidal,
                    tidal_twin,
                    [("$id zero-tide interior", p)];
                    grid,
                    parameters = identity,
                    whitening = interior,
                    maximize = :time_phase,
                    max_mismatch = 1.0e-12,
                )
            end
            test_reference(
                tidal,
                tidal_twin,
                [("$id lambdas=$lambdas", p)];
                grid,
                parameters = identity,
                maximize = :time_phase,
                max_mismatch = 7.0e-7,
            )
        end
    end
end
