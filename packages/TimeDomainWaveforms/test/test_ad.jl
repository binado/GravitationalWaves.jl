using TestItems

@testitem "Shared waveform AD matrix" tags = [:ad] setup = [Common, Setup_ad] begin
    ids = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_spin",
        "bbh_high_ratio",
    )
    for g in (PHENOM_T, PHENOM_THM)
        @testset "$(typeof(g))" begin
            test_waveform_ad(
                g,
                applicable_cases(g; ids);
                grids = (AD_GRID,),
                backends = (AutoForwardDiff(),),
            )
        end
    end
end

@testitem "Fixed-time ForwardDiff derivatives" tags = [:ad] setup = [Common, Setup_ad] begin
    x = collect(values(AD_PARAMS))
    test_gradients(
        higher_sum,
        x;
        backends = (AutoForwardDiff(),),
        rtol = 1.0e-6,
        fd_rtol = 3.0e-5,
    )
    test_gradients(
        strain_sum,
        x;
        backends = (AutoForwardDiff(),),
        rtol = 1.0e-6,
        fd_rtol = 3.0e-5,
    )
    @test all(
        isfinite,
        ForwardDiff.jacobian(strain, [30.0, 30.0, 0.0, 0.0, 0.7, 0.4, 500.0]),
    )
end

@testitem "Shared waveform AD matrix (Mooncake)" tags = [:integration, :ad] setup = [
    Common,
    Setup_ad,
] begin
    ids = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_spin",
        "bbh_high_ratio",
    )
    backends = (AutoForwardDiff(), AutoMooncake(; config = nothing))
    for g in (PHENOM_T, PHENOM_THM)
        @testset "$(typeof(g))" begin
            test_waveform_ad(g, applicable_cases(g; ids); grids = (AD_GRID,), backends)
        end
    end
end

@testitem "Fixed-time gradients" tags = [:integration, :ad] setup = [Common, Setup_ad] begin
    x = collect(values(AD_PARAMS))
    backends = (AutoForwardDiff(), AutoMooncake(; config = nothing))
    test_gradients(higher_sum, x; backends, rtol = 1.0e-6, fd_rtol = 3.0e-5)
    test_gradients(strain_sum, x; backends, rtol = 1.0e-6, fd_rtol = 3.0e-5)
    @test all(
        isfinite,
        ForwardDiff.jacobian(strain, [30.0, 30.0, 0.0, 0.0, 0.7, 0.4, 500.0]),
    )
end

@testitem "Transformed Jacobians" tags = [:integration, :ad] setup = [
    Common,
    Setup_ad,
] begin
    x = collect(values(AD_PARAMS))
    band = SpectralGrid(20.0:0.25:256.0; time_samples = 4096)
    backends = (AutoForwardDiff(), AutoMooncake(; config = nothing))
    for taper in (nothing, (0.2, 0.0))
        w = FourierTransformed(PHENOM_T; taper)
        test_waveform_jacobian(
            w,
            x,
            binary_parameters;
            grid = band,
            backends,
            rtol = 1.0e-6,
            fd_rtol = 1.0e-4,
        )
    end
end
