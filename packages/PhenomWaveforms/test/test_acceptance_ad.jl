using TestItems

@testsnippet Setup_acceptance_ad begin
    using Test
    using PhenomWaveforms
    using AbstractWaveformsTests
    using Mooncake: Mooncake

    include("ad_helpers.jl")
end

@testitem "Shared aligned waveform AD matrix" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    # The ForwardDiff matrix in test_ad.jl covers more binaries.
    ids = ("bbh_equal", "bbh_aligned", "bns_aligned")
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3)
        @testset "$G" begin
            g = G()
            case_ids = G === TaylorF2 ? filter(!=("bbh_heavy"), ids) : ids
            test_waveform_ad(
                g,
                applicable_cases(g; ids = case_ids);
                grids = (0.0:1.0:512.0,),
                backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
            )
        end
    end
end

@testitem "Amplitude and phase gradients" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS)
        @testset "$G" begin
            generator = G(; fmin = 25.0)
            function loss(x)
                a = amplitude_phase(AD_GRID, ad_params(x), generator)
                return 1.0e22 * sum(a.amplitude) + sum(a.phase) / length(AD_GRID)
            end
            g = DifferentiationInterface.gradient(
                loss,
                AutoMooncake(; config = nothing),
                AD_X0,
            )
            @test all(isfinite, g)
            @test g ≈ ForwardDiff.gradient(loss, AD_X0) rtol = 1.0e-10
        end
    end
end

@testitem "Mooncake boundaries and cache reuse" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS)
        generator = G(; fmin = 20.0)
        function loss(x)
            p = (;
                mass_1 = x[1],
                mass_2 = x[2],
                a_1 = x[3],
                a_2 = x[4],
                luminosity_distance = 500.0,
                theta_jn = 0.4,
                phase = 0.2,
            )
            h = hphc(AD_GRID, p, generator)
            return 1.0e22 * (sum(real, h[:, 1]) + sum(imag, h[:, 2]))
        end
        # Cross spline segments, waveform regions and cutoff bins.
        cache = Mooncake.prepare_gradient_cache(loss, [36.0, 29.0, 0.3, 0.2])
        heavy_x = G === TaylorF2 ? [100.0, 80.0, 0.3, 0.2] : [180.0, 120.0, 0.3, 0.2]
        for x in (
                [36.0, 29.0, 0.3, 0.2],
                [30.0, 30.0, 0.6, 0.3],
                [40.0, 12.0, 0.2, 0.3],
                heavy_x,
            )
            expected = ForwardDiff.gradient(loss, x)
            _, tangents = Mooncake.value_and_gradient!!(cache, loss, x)
            @test all(isfinite, tangents[2])
            @test tangents[2] ≈ expected rtol = 1.0e-8
        end
    end
    isco_loss(x) = PhenomWaveforms.xas_isco(x[1])
    cache = Mooncake.prepare_gradient_cache(isco_loss, [0.0])
    for a in (-0.7, -1.0e-7, 0.0, 1.0e-7, 0.7)
        _, tangents = Mooncake.value_and_gradient!!(cache, isco_loss, [a])
        @test tangents[2][1] ≈
            ForwardDiff.derivative(PhenomWaveforms.xas_isco, a) rtol = 1.0e-10
    end
end

@testitem "FourierTransformed IMRPhenomD Jacobian (FD → TD)" tags = [
    :integration,
    :ad,
    :slow,
] setup = [Common] begin
    using AbstractWaveformsTests
    using ADTypes: AutoForwardDiff, AutoMooncake
    using FFTW: FFTW
    using ForwardDiff: ForwardDiff
    using Mooncake: Mooncake

    w = FourierTransformed(IMRPhenomD(; fmin = 20.0, fmax = 200.0))
    p = default_cases()["bbh_aligned"]
    x, scales = scaled_coordinates(p)
    # 1 s at 512 Hz, peak-relative.
    grid = range(-0.75; step = 1 / 512, length = 512)
    test_waveform_jacobian(
        w,
        x,
        fd_adapter(p, scales);
        grid,
        backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
        rtol = 1.0e-8,
        fd_rtol = 1.0e-5,
    )
end

@testitem "FD waveform Jacobian" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS)
        generator = G(; fmin = 20.0, fmax = 1024.0)
        @testset "$G" begin
            p = default_cases()["bbh_aligned"]
            x, scales = scaled_coordinates(p)
            # Forward mode only: the output has thousands of components.
            test_waveform_jacobian(
                generator,
                x,
                fd_adapter(p, scales);
                grid = 0.0:4.0:1024.0,
                backends = (AutoForwardDiff(),),
                rtol = 1.0e-8,
                fd_rtol = 1.0e-5,
            )
        end
    end
end
