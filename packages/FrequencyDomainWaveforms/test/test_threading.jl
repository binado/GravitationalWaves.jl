using TestItems

@testsnippet Setup_threading begin
    using ForwardDiff

    const THREAD_BBH = (
        mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3,
        a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π),
    )
    const THREAD_BNS = (
        mass_1 = 1.5, mass_2 = 1.3, luminosity_distance = 100.0, theta_jn = 0.4, phase = 1.3,
        a_1 = 0.02, a_2 = -0.01, lambda_1 = 400.0, lambda_2 = 300.0,
    )
    function thread_generators()
        return (
            TaylorF2(; minimum_frequency = 20.0),
            IMRPhenomD(; minimum_frequency = 20.0),
            IMRPhenomXAS(; minimum_frequency = 20.0),
            IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0),
        )
    end
    function thread_params(g)
        return g isa IMRPhenomXAS_NRTidalv3 ? THREAD_BNS : THREAD_BBH
    end
end

@testitem "threaded matches serial bit-for-bit" setup = [Common, Setup_threading] begin
    grids = (
        "empty slice" => range(0.0, 10.0; step = 0.5),
        "single bin" => range(0.0, 20.0; step = 1.0),
        "small grid" => range(19.5, 22.0; step = 0.5),
        "nonzero start" => range(18.0, 256.0; step = 0.25),
        "large grid" => range(0.0, 1024.0; step = 0.0625),
    )
    for g in thread_generators()
        params = thread_params(g)
        @testset "$(typeof(g))" begin
            for (label, f) in grids
                @testset "$label" begin
                    a_def = @inferred amplitude_phase_fd(f, params, g)
                    a_ser = @inferred amplitude_phase_fd(f, params, g; threaded = false)
                    a_thr = @inferred amplitude_phase_fd(f, params, g; threaded = true)
                    @test a_ser.amplitude == a_def.amplitude
                    @test a_ser.phase == a_def.phase
                    @test a_thr.amplitude == a_def.amplitude
                    @test a_thr.phase == a_def.phase

                    h_def = @inferred hphc_fd(f, params, g)
                    h_ser = @inferred hphc_fd(f, params, g; threaded = false)
                    h_thr = @inferred hphc_fd(f, params, g; threaded = true)
                    @test h_ser == h_def
                    @test h_thr == h_def

                    if iszero(first(f))
                        prototype = FrequencySeries(zeros(length(f), 1); epoch = 0.0, frequency_spacing = step(f), channels = (:H1,))
                        s_thr = @inferred hphc_fd(prototype, params, g; threaded = true)
                        @test parent(s_thr) == h_def
                    end
                end
            end
        end
    end
end

@testitem "threaded CBCParameters and ForwardDiff" setup = [Common, Setup_threading] begin
    struct ThreadingLoss{F, P, G}
        f::F
        params::P
        generator::G
        threaded::Bool
    end

    function (loss::ThreadingLoss)(x)
        params = merge(
            loss.params,
            (; mass_1 = x[1], mass_2 = x[2], luminosity_distance = x[3], theta_jn = x[4], phase = x[5]),
        )
        h = hphc_fd(loss.f, params, loss.generator; loss.threaded)
        return 1.0e22 * (sum(real, h[:, 1]) + sum(imag, h[:, 2]))
    end

    f = range(0.0, 512.0; step = 0.25)
    bbh_pre = CBCParameters(THREAD_BBH)
    bbh_aligned = CBCParameters(bbh_pre; spins = AlignedSpins(bbh_pre.spins))
    bns_pre = CBCParameters(THREAD_BNS)
    bns_aligned = CBCParameters(bns_pre; spins = AlignedSpins(bns_pre.spins))
    bns_notides = CBCParameters(bns_aligned; tides = NoTides())

    for g in thread_generators()
        typed = g isa IMRPhenomXAS_NRTidalv3 ? bns_aligned : bbh_aligned
        @test hphc_fd(f, typed, g; threaded = true) == hphc_fd(f, typed, g; threaded = false)
        @test amplitude_phase_fd(f, typed, g; threaded = true) == amplitude_phase_fd(f, typed, g; threaded = false)
    end
    g_tidal = IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0)
    @test hphc_fd(f, bns_notides, g_tidal; threaded = true) == hphc_fd(f, bns_notides, g_tidal; threaded = false)

    for g in thread_generators()
        p0 = thread_params(g)
        x0 = [p0.mass_1, p0.mass_2, p0.luminosity_distance, p0.theta_jn, p0.phase]
        g_ser = ForwardDiff.gradient(ThreadingLoss(f, p0, g, false), x0)
        g_thr = ForwardDiff.gradient(ThreadingLoss(f, p0, g, true), x0)
        @test g_thr == g_ser
    end
end
