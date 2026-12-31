using TestItems

@testsnippet Setup_ad begin
    using AbstractWaveformsTests

    include("ad_helpers.jl")
end

@testitem "Waveform parameter gradients" tags = [:ad] setup = [Common, Setup_ad] begin
    test_waveform_gradients()
end

@testitem "Shared waveform AD matrix" tags = [:ad] setup = [Common, Setup_ad] begin
    ids = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_heavy",
        "bns",
        "bns_aligned",
    )
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3)
        @testset "$G" begin
            g = G()
            # 180 + 120 M☉ has Schwarzschild ISCO ≈ 14.7 Hz < 20 Hz = fmin(TaylorF2()).
            case_ids = G === TaylorF2 ? filter(!=("bbh_heavy"), ids) : ids
            cases = applicable_cases(g; ids = case_ids)
            # Equal masses and differentiated zero tides are finite-only.
            # The aligned models compare smooth unequal-mass inputs, including
            # zero spin with fixed tilts; NRTidalv3 uses nonzero BNS tides.
            test_waveform_ad(
                g,
                cases;
                grids = (0.0:1.0:512.0, 20.0:1.0:512.0),
                backends = (AutoForwardDiff(),),
            )
            # Merger and taper boundaries on this longer grid are finite-only;
            # smooth short-grid cases above still compare central differences.
            test_waveform_ad(
                g,
                applicable_cases(g; ids = ("bns", "bns_aligned"));
                grids = (0.0:1.0:2048.0,),
                backends = (AutoForwardDiff(),),
                smooth_ids = (),
            )
        end
    end
    @testset "TaylorF2 heavy ISCO and no-cutoff" begin
        test_waveform_ad(
            TaylorF2(; fmin = 10.0),
            applicable_cases(TaylorF2(; fmin = 10.0); ids = ("bbh_heavy",));
            grids = (0.0:0.5:64.0,),
            backends = (AutoForwardDiff(),),
        )
        g_nocut = TaylorF2(; cutoff = nothing)
        test_waveform_ad(
            g_nocut,
            applicable_cases(g_nocut; ids = ("bbh_heavy", "bbh_aligned"));
            grids = (0.0:1.0:512.0,),
            backends = (AutoForwardDiff(),),
        )
    end
end

@testitem "Shared precessing waveform AD matrix" tags = [:ad] setup = [
    Common,
    Setup_ad,
] begin
    ids = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_heavy",
        "bbh_precessing",
        "bns",
        "bns_aligned",
    )
    for G in (IMRPhenomXP, IMRPhenomXPHM)
        @testset "$G" begin
            g = G()
            # Equal masses, and the angle singularities at zero and aligned spins, are
            # finite-only; bbh_precessing supplies the smooth comparison.
            test_waveform_ad(
                g,
                applicable_cases(g; ids);
                grids = (0.0:1.0:512.0, 20.0:1.0:512.0),
                backends = (AutoForwardDiff(),),
            )
            test_waveform_ad(
                g,
                applicable_cases(g; ids = ("bns", "bns_aligned"));
                grids = (0.0:1.0:2048.0,),
                backends = (AutoForwardDiff(),),
                smooth_ids = (),
            )
        end
    end
end
