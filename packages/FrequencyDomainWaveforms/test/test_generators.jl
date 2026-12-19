using TestItems

@testsnippet Setup_generators begin
    using AbstractWaveformsTests
end

@testitem "generators and input validation" setup = [Common, Setup_generators] begin
    base = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    f = range(0, 512; step = 0.25)

    @testset "generators" begin
        g = IMRPhenomD()
        @test g isa AbstractWaveformGenerator
        @test minimum_frequency(g) == 20.0
        @test reference_frequency(g) == 50.0
        @test maximum_frequency(g) === nothing
        @test approximant(g) == "IMRPhenomD"
        @test approximant(TaylorF2()) == "TaylorF2"
        @test spin_support(g) === :aligned
        @test is_differentiable(g)
        @test TaylorF2(; reference_frequency = 20).reference_frequency === 20.0
        @test_throws ArgumentError TaylorF2(; pn_amplitude_order = 1)
        @test_throws ArgumentError TaylorF2(; pn_phase_order = 8)
        @test_throws ArgumentError TaylorF2(; pn_spin_order = -2)
        @test_throws ArgumentError IMRPhenomD(; pn_amplitude_order = 1)
        # Options a model does not use are not fields of its generator.
        @test_throws MethodError IMRPhenomD(; mode_array = [(2, 2)])
        @test_throws MethodError IMRPhenomD(; pn_phase_order = 3)
        @test_throws MethodError TaylorF2(; pn_tidal_order = 3)
        @test sprint(show, TaylorF2(; maximum_frequency = 300)) ==
            "TaylorF2(\"TaylorF2\"; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=300.0)"
        @test_throws ArgumentError IMRPhenomXAS(; pn_amplitude_order = 1)
        @test_throws MethodError IMRPhenomXAS(; mode_array = [(2, 2)])
        for G in (IMRPhenomXP, IMRPhenomXPHM)
            @test_throws ArgumentError G(; minimum_frequency = 0.0)
            @test_throws ArgumentError G(; minimum_frequency = NaN)
            @test_throws ArgumentError G(; reference_frequency = -1.0)
            @test_throws ArgumentError G(; maximum_frequency = 10.0)
            @test_throws ArgumentError G(; maximum_frequency = Inf)
        end
    end

    @testset "parameters" begin
        s = IMRPhenomD()
        @test validate_parameters(f, base, s) === nothing
        @test_throws ArgumentError validate_parameters(f, merge(base, (; foo = 1.0)), s)
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; lambda_1 = 400.0, lambda_2 = 400.0)),
            s,
        )
        tidal = IMRPhenomXAS_NRTidalv3()
        @test approximant(tidal) == "IMRPhenomXAS_NRTidalv3"
        @test validate_parameters(
            f,
            merge(base, (; lambda_1 = 400.0, lambda_2 = 50.0)),
            tidal,
        ) ===
            nothing
        @test validate_parameters(f, base, tidal) === nothing
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; lambda_1 = -1.0)),
            tidal,
        )
        @test_throws ArgumentError validate_parameters(
            f,
            Base.structdiff(base, (; phase = 0.0)),
            s,
        )
        # Precessing spins and eccentricity are outside both models.
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; a_1 = 0.5, tilt_1 = 0.7)),
            s,
        )
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; eccentricity = 0.1)),
            s,
        )
        @test validate_parameters(f, merge(base, (; a_1 = 0.5, tilt_1 = Float64(π))), s) ===
            nothing
        # A spin of zero is aligned whatever its tilt.
        @test hphc(f, merge(base, (; a_1 = 0.0, tilt_1 = 0.7)), s)[:, 1] ==
            hphc(f, base, s)[:, 1]
        # Other mass parameterisations convert.
        q = base.mass_2 / base.mass_1
        mc = (base.mass_1 * base.mass_2)^(3 / 5) / (base.mass_1 + base.mass_2)^(1 / 5)
        alt = (;
            chirp_mass = mc,
            mass_ratio = q,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 1.3,
        )
        @test hphc(f, alt, s)[:, 1] ≈ hphc(f, base, s)[:, 1] rtol = 1.0e-12

        # Tidal deformabilities change the NRTidalv3 waveform.
        bns = (
            mass_1 = 1.4,
            mass_2 = 1.2,
            luminosity_distance = 100.0,
            theta_jn = 0.3,
            phase = 0.4,
            a_1 = 0.05,
            a_2 = -0.02,
            tilt_2 = Float64(π),
            lambda_1 = 500.0,
            lambda_2 = 400.0,
        )
        ft = range(0, 1024; step = 1.0)
        tidal_generator = IMRPhenomXAS_NRTidalv3(;
            reference_frequency = 50.0,
            minimum_frequency = 20.0,
        )
        @test is_differentiable(tidal_generator)
        @test spin_support(tidal_generator) === :aligned
        quiet = merge(bns, (; lambda_1 = 0.0, lambda_2 = 0.0))
        loud = merge(bns, (; lambda_1 = 1500.0, lambda_2 = 1200.0))
        h_ref = hphc(ft, bns, tidal_generator)
        h_quiet = hphc(ft, quiet, tidal_generator)
        h_loud = hphc(ft, loud, tidal_generator)
        band = 20 .<= ft .<= 1024
        @test all(isfinite, h_ref)
        @test maximum(abs, h_ref[band, 1] .- h_quiet[band, 1]) > 1.0e-25
        @test maximum(abs, h_loud[band, 1] .- h_ref[band, 1]) >
            maximum(abs, h_ref[band, 1] .- h_quiet[band, 1])
        @test_throws ArgumentError validate_parameters(ft, bns, IMRPhenomXAS())
    end

    @testset "parameter values" begin
        for G in (IMRPhenomD, TaylorF2, IMRPhenomXAS)
            g = G(; minimum_frequency = 30.0, maximum_frequency = 400.0)
            @test validate_parameters(f, base, g) === nothing
            @test_throws ArgumentError validate_parameters(
                f,
                merge(base, (; mass_2 = -1.0)),
                g,
            )
            @test_throws ArgumentError validate_parameters(
                f,
                merge(base, (; luminosity_distance = 0.0)),
                g,
            )
            @test validate_parameters(range(1, 512; step = 0.25), base, g) === nothing
            # Parameter checks are explicit through `validate_parameters`.
            @test_throws ArgumentError validate_parameters(
                f,
                base,
                G(; minimum_frequency = 0.0),
            )
            @test_throws ArgumentError validate_parameters(
                f,
                base,
                G(; minimum_frequency = 450.0, maximum_frequency = 400.0),
            )
            @test_throws ArgumentError validate_parameters(
                f,
                base,
                G(; reference_frequency = -1.0),
            )
        end
        g = IMRPhenomD()
        for G in (IMRPhenomD, IMRPhenomXAS)
            @test_throws ArgumentError validate_parameters(
                f,
                merge(base, (; a_1 = 1.5)),
                G(),
            )
        end
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; mass_1 = 5000.0, mass_2 = 5000.0)),
            g,
        )
        # The default cutoff depends on the masses, which the static path does not support.
        for z in (TaylorF2(; maximum_frequency = 0), IMRPhenomD(; maximum_frequency = 0))
            @test_throws ArgumentError validate_parameters(f, base, z)
        end
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; mass_1 = 29.0, mass_2 = 36.0)),
            IMRPhenomD(),
        )
        @test_throws ArgumentError validate_parameters(
            f,
            merge(base, (; mass_1 = 1001.0, mass_2 = 1.0)),
            IMRPhenomXAS(),
        )
    end

    @testset "precessing validation" begin
        binary = (
            mass_1 = 36.0,
            mass_2 = 24.0,
            luminosity_distance = 500.0,
            theta_jn = 1.1,
            phase = 1.3,
            a_1 = 0.6,
            a_2 = 0.4,
            tilt_1 = 0.7,
            tilt_2 = 1.9,
            phi_jl = 2.5,
            phi_12 = 1.1,
        )
        fp = 0.0:1.0:1024.0
        for G in (IMRPhenomXP, IMRPhenomXPHM)
            @testset "$G" begin
                g = G()
                @test validate_parameters(fp, binary, g) === nothing
                @test spin_support(g) === :precessing
                @test is_differentiable(g)
                @test hphc(fp, CBCParameters(binary), g) ≈
                    hphc(fp, binary, g) rtol = 1.0e-10
                bad(; kwargs...) = merge(binary, NamedTuple(kwargs))
                @test_throws ArgumentError validate_parameters(fp, bad(lambda_1 = 1.0), g)
                @test_throws ArgumentError validate_parameters(
                    fp,
                    bad(eccentricity = 0.1),
                    g,
                )
                @test_throws ArgumentError validate_parameters(fp, bad(unknown = 1.0), g)
                @test_throws ArgumentError validate_parameters(
                    fp,
                    Base.structdiff(binary, NamedTuple{(:theta_jn,)}(binary)),
                    g,
                )
                @test_throws ArgumentError validate_parameters(fp, bad(a_1 = 1.2), g)
                @test_throws ArgumentError validate_parameters(fp, bad(mass_1 = 20.0), g)
                @test_throws ArgumentError validate_parameters(fp, bad(mass_2 = 0.0), g)
                @test_throws ArgumentError validate_parameters(
                    fp,
                    bad(mass_1 = 2.5e4, mass_2 = 24.0),
                    g,
                )
                @test_throws ArgumentError validate_parameters(
                    fp,
                    bad(luminosity_distance = 0.0),
                    g,
                )
                @test_throws ArgumentError validate_parameters(
                    fp,
                    bad(luminosity_distance = -1.0),
                    g,
                )
                for key in (:mass_1, :a_1, :tilt_1, :theta_jn, :phi_jl)
                    @test_throws ArgumentError validate_parameters(
                        fp,
                        bad(; NamedTuple{(key,)}((NaN,))...),
                        g,
                    )
                end
                @test_throws ArgumentError validate_parameters(fp, bad(mass_1 = Inf), g)
                @test_throws ArgumentError validate_parameters(0.0:1.0:0.0, binary, g)
                @test_throws ArgumentError validate_parameters(0.0:-1.0:-5.0, binary, g)
                @test_throws ArgumentError validate_parameters(-1.0:1.0:10.0, binary, g)
                @test_throws ArgumentError validate_parameters(0.0:1.0:10.0, binary, g)
                @test_throws ArgumentError validate_parameters(
                    fp,
                    CBCParameters(CBCParameters(binary); tides = Tides(1.0, 1.0)),
                    g,
                )
                # Degenerate configurations remain finite.
                for p in (
                        merge(binary, (; a_1 = 0.0, a_2 = 0.0)),
                        merge(binary, (; mass_2 = 36.0)),
                        merge(binary, (; theta_jn = 0.0)),
                    )
                    @test validate_parameters(fp, p, g) === nothing
                    @test all(isfinite, hphc(fp, p, g))
                end
            end
        end
    end

    @testset "cutoff edges" begin
        # IMRPhenomXAS keeps the final frequency at 0.3 / M_sec.
        p = (
            mass_1 = 180.0,
            mass_2 = 120.0,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 0.2,
        )
        cutoff = 0.3 / ((p.mass_1 + p.mass_2) * FrequencyDomainWaveforms.MTSUN_SI)
        fc = range(0; step = cutoff / 64, length = 130)
        h = hphc(fc, p, IMRPhenomXAS())
        @test !iszero(h[65, 1])
        @test all(iszero, h[66:end, 1])

        # IMRPhenomD excludes its rounded-down cutoff, including in `amplitude_phase`.
        pd = merge(p, (; mass_1 = 130.0, mass_2 = 100.0, phase = 1.1, a_1 = 0.3, a_2 = 0.2))
        fd = range(0, 256; step = 0.25)
        df = 0.25
        fcut = FrequencyDomainWaveforms.F_CUT /
            ((pd.mass_1 + pd.mass_2) * FrequencyDomainWaveforms.MTSUN_SI)
        gd = IMRPhenomD(; minimum_frequency = 25.0, maximum_frequency = fcut)
        f_min, f_max = FrequencyDomainWaveforms.frequency_bounds(gd, fd)
        upper = floor(min(fcut, f_max) / df) * df
        ap = amplitude_phase(fd, pd, gd)
        for (i, fi) in pairs(fd)
            if f_min <= fi < upper
                @test ap.amplitude[i] > 0
            else
                @test iszero(ap.amplitude[i]) && iszero(ap.phase[i])
            end
        end
    end

    @testset "grid" begin
        s = IMRPhenomD()
        @test validate_parameters(range(1, 512; step = 0.25), base, s) === nothing
        @test_throws ArgumentError validate_parameters(range(0, 512; step = -0.25), base, s)
        @test_throws ArgumentError validate_parameters(range(0, 0; length = 1), base, s)
    end

    @testset "masking and f_max" begin
        for G in (IMRPhenomD, TaylorF2, IMRPhenomXAS)
            h = hphc(f, base, G(; minimum_frequency = 30, maximum_frequency = 200))
            below = f .< 30
            above = f .> 200
            inside = .!(below .| above)
            @test all(iszero, h[:, 1][below]) && all(iszero, h[:, 2][below])
            @test all(iszero, h[:, 1][above]) && all(iszero, h[:, 2][above])
            @test all(!iszero, h[:, 1][inside][1:(end - 1)])
            # `maximum_frequency = nothing` means the last frequency of the grid.
            h_default = hphc(f, base, G(; minimum_frequency = 30))
            h_explicit = hphc(
                f,
                base,
                G(; minimum_frequency = 30, maximum_frequency = last(f)),
            )
            @test h_default[:, 1] == h_explicit[:, 1]
            @test h_default[:, 2] == h_explicit[:, 2]
        end
    end

    @testset "orientation" begin
        # Face-on: hc = -i hp; edge-on: no cross polarisation, hp halved.
        for G in (IMRPhenomD, TaylorF2, IMRPhenomXAS)
            s = G()
            face = hphc(f, merge(base, (; theta_jn = 0.0)), s)
            @test face[:, 2] ≈ -im .* face[:, 1]
            edge = hphc(f, merge(base, (; theta_jn = π / 2)), s)
            @test maximum(abs, edge[:, 2]) < 1.0e-12 * maximum(abs, edge[:, 1])
            @test edge[:, 1] ≈ face[:, 1] ./ 2
        end
    end

    @testset "element type" begin
        s = TaylorF2()
        @test eltype(hphc(f, base, s)[:, 1]) === ComplexF64
        @test eltype(hphc(f, merge(base, (; mass_1 = 36)), s)[:, 1]) === ComplexF64
    end
end
