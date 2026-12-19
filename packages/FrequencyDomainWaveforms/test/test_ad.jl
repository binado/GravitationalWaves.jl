using TestItems

@testsnippet Setup_ad begin
    using AbstractWaveformsTests

    include("ad_helpers.jl")
end

@testitem "Waveform parameter gradients" tags = [:ad] setup = [Common, Setup_ad] begin
    test_waveform_gradients(["ForwardDiff" => AutoForwardDiff()])
end

@testitem "Shared waveform AD matrix" tags = [:ad] setup = [Common, Setup_ad] begin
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
    for G in (
            TaylorF2,
            IMRPhenomD,
            IMRPhenomXAS,
            IMRPhenomXAS_NRTidalv3,
            IMRPhenomXP,
            IMRPhenomXPHM,
        )
        @testset "$G" begin
            g = G()
            cases = applicable_cases(g; ids)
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
end
