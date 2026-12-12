using TestItems

@testsnippet PrecessingBBH begin
    const binary = (
        mass_1 = 36.0, mass_2 = 24.0, luminosity_distance = 500.0,
        theta_jn = 1.1, phase = 1.3, a_1 = 0.6, a_2 = 0.4,
        tilt_1 = 0.7, tilt_2 = 1.9, phi_jl = 2.5, phi_12 = 1.1,
    )
end

@testitem "PhenomXP and XPHM polarizations" setup = [Common, PrecessingBBH] begin
    using AbstractWaveformsTests
    f = 0.0:1.0:1024.0
    for G in (IMRPhenomXP, IMRPhenomXPHM)
        g = G()
        test_generator_contract(G(; maximum_frequency = 500); params = binary, f)
        @test spin_support(g) == :precessing
        @test !supports_amplitude_phase(g)
        @test !supports_mode_array(g)
        @test is_differentiable(g)
        h = @inferred hphc_fd(f, binary, g)
        @test all(isfinite, h)
        @test all(iszero, h[1017:end, :])
        @test h[21:201, :] == g(20.0:1.0:200.0, binary)
        buf = fill(complex(NaN, NaN), size(h))
        typed = CBCParameters(binary)
        @test validate_parameters(f, typed, g) === nothing
        @test hphc_fd!(buf, f, typed, g) === buf
        @test buf ≈ h
        @test_throws ArgumentError validate_parameters(f, merge(binary, (; lambda_1 = 1.0)), g)
        @test_throws ArgumentError validate_parameters(f, merge(binary, (; eccentricity = 0.1)), g)
        @test_throws ArgumentError validate_parameters(f, merge(binary, (; a_1 = 1.2)), g)
        @test all(isfinite, g(f, merge(binary, (; a_1 = 0.0, a_2 = 0.0, mass_2 = 36.0))))
    end

    # LALSuite 8.0.2 ChooseFDWaveform, both XHM and XPHM multiband thresholds zero.
    # Complex samples in the inspiral, intermediate and ringdown regions.
    bins = [21, 106, 321, 476]
    xp = [
        -3.8983869424366884 + 1.5838850410429782im 1.4135307891653572 + 3.1994097560441874im
        -0.31271853999159677 - 0.32876804287641246im -0.23067282949192445 + 0.12444944959790545im
        0.0860627388251211 - 0.11473547363109673im -0.0445580796899455 - 0.0964249397862259im
        -0.0005273763800840558 + 0.0009483068735287902im 0.00045175940823490186 + 0.0006664152241726772im
    ]
    xphm = [
        -3.801977053592545 + 1.3609653125424757im 1.2475708688875898 + 3.140279397920683im
        -0.2566665981331849 - 0.30290431567864617im -0.21945335646905675 + 0.09802891394970318im
        0.08441098414730291 - 0.09485877518525442im -0.04637339167526857 - 0.08814812824953942im
        -0.03825130142666799 + 0.0029326201430521795im -0.01099247002151857 + 0.02440054610047511im
    ]
    @test IMRPhenomXP()(f, binary)[bins, :] * 1.0e23 ≈ xp rtol = 1.0e-8
    @test IMRPhenomXPHM()(f, binary)[bins, :] * 1.0e23 ≈ xphm atol = 5.0e-5
end

@testitem "PhenomXP and XPHM ForwardDiff" setup = [Common, PrecessingBBH] begin
    using ForwardDiff
    function strain(x, g)
        f = 20.0:4.0:480.0
        p = merge(binary, (; mass_1 = x[1], tilt_1 = x[2], phi_12 = x[3]))
        return sum(abs2, g(f, p) * 1.0e23)
    end
    for g in (IMRPhenomXP(), IMRPhenomXPHM())
        x = [binary.mass_1, binary.tilt_1, binary.phi_12]
        grad = ForwardDiff.gradient(Base.Fix2(strain, g), x)
        @test all(isfinite, grad)
        for i in eachindex(x)
            step = zeros(3)
            step[i] = 1.0e-4
            fd = (strain(x + step, g) - strain(x - step, g)) / 2.0e-4
            @test grad[i] ≈ fd rtol = 2.0e-3
        end
    end
end

@testitem "Precession compared with LAL" tags = [:integration, :reference, :lal] setup = [Common, PrecessingBBH] begin
    using LALWaveforms: LALWaveformGenerator
    using LinearAlgebra
    f = 0.0:1.0:1024.0
    for g in (IMRPhenomXP(), IMRPhenomXPHM())
        lal = LALWaveformGenerator(approximant(g); reference_frequency = 50.0, minimum_frequency = 20.0)
        for p in (binary, merge(binary, (; mass_2 = 10.0)), merge(binary, (; tilt_1 = 0.0, tilt_2 = 0.0)), merge(binary, (; mass_2 = 36.0)))
            h = g(f, p)
            ref = lal(f, p)
            # LAL interpolates angles and modes in XPHM by default.
            @test norm(h - ref) / norm(ref) < (g isa IMRPhenomXP ? 1.0e-7 : 2.0e-3)
        end
    end
end
