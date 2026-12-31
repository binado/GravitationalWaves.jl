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
        @test fmin(g) == 20.0
        @test fref(g) == 50.0
        @test fmax(g) === nothing
        @test approximant(g) == "IMRPhenomD"
        @test approximant(TaylorF2()) == "TaylorF2"
        @test spin_support(g) === :aligned
        @test isdifferentiable(g)
        @test TaylorF2(; fref = 20).fref === 20.0
        @test TaylorF2().cutoff === :isco
        @test TaylorF2(; cutoff = nothing).cutoff === nothing
        @test_throws ArgumentError TaylorF2(; cutoff = :other)
        @test_throws ArgumentError TaylorF2(; pn_amplitude_order = 1)
        @test_throws ArgumentError TaylorF2(; pn_phase_order = 10)
        @test_throws ArgumentError TaylorF2(; pn_spin_order = -2)
        @test_throws ArgumentError IMRPhenomD(; pn_amplitude_order = 1)
        # Options a model does not use are not fields of its generator.
        @test_throws MethodError IMRPhenomD(; mode_array = [(2, 2)])
        @test_throws MethodError IMRPhenomD(; pn_phase_order = 3)
        @test_throws MethodError TaylorF2(; pn_tidal_order = 3)
        @test sprint(show, TaylorF2(; fmax = 300)) ==
            "TaylorF2(\"TaylorF2\"; fref=50.0, fmin=20.0, fmax=300.0)"
        @test_throws ArgumentError IMRPhenomXAS(; pn_amplitude_order = 1)
        @test_throws MethodError IMRPhenomXAS(; mode_array = [(2, 2)])
        for G in (IMRPhenomXP, IMRPhenomXPHM)
            @test_throws ArgumentError G(; fmin = 0.0)
            @test_throws ArgumentError G(; fmin = NaN)
            @test_throws ArgumentError G(; fref = -1.0)
            @test_throws ArgumentError G(; fmax = 10.0)
            @test_throws ArgumentError G(; fmax = Inf)
        end
    end

    @testset "parameters" begin
        s = IMRPhenomD()
        # Keys that do not describe the source are ignored.
        @test hphc(f, merge(base, (; foo = 1.0)), s) == hphc(f, base, s)
        @test_throws ArgumentError hphc(
            f,
            merge(base, (; lambda_1 = 400.0, lambda_2 = 400.0)),
            s,
        )
        tidal = IMRPhenomXAS_NRTidalv3()
        @test approximant(tidal) == "IMRPhenomXAS_NRTidalv3"
        @test_throws ArgumentError hphc(f, merge(base, (; lambda_1 = -1.0)), tidal)
        @test_throws ArgumentError hphc(f, Base.structdiff(base, (; phase = 0.0)), s)
        # Precessing spins and eccentricity are outside both models.
        @test_throws ArgumentError hphc(f, merge(base, (; a_1 = 0.5, tilt_1 = 0.7)), s)
        @test_throws ArgumentError hphc(f, merge(base, (; eccentricity = 0.1)), s)
        @test hphc(f, merge(base, (; a_1 = 0.5, tilt_1 = Float64(π))), s) ==
            hphc(f, merge(base, (; chi_1 = -0.5)), s)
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
            chi_1 = 0.05,
            chi_2 = 0.02,
            lambda_1 = 500.0,
            lambda_2 = 400.0,
        )
        ft = range(0, 1024; step = 1.0)
        tidal_generator = IMRPhenomXAS_NRTidalv3(; fref = 50.0, fmin = 20.0)
        @test isdifferentiable(tidal_generator)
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
        @test_throws ArgumentError hphc(ft, bns, IMRPhenomXAS())
    end

    @testset "parameter values" begin
        for G in (IMRPhenomD, TaylorF2, IMRPhenomXAS)
            g = G(; fmin = 30.0, fmax = 400.0)
            for bad in (
                    (; mass_2 = -1.0),
                    (; luminosity_distance = 0.0),
                    (; a_1 = 1.5),
                    (; mass_1 = 29.0, mass_2 = 36.0),
                )
                @test_throws ArgumentError hphc(f, merge(base, bad), g)
            end
            for invalid in (
                    G(; fmin = 0.0),
                    G(; fmin = 450.0, fmax = 400.0),
                    G(; fref = -1.0),
                    # The default cutoff depends on the masses, which the static path does not support.
                    G(; fmax = 0),
                )
                @test_throws ArgumentError hphc(f, base, invalid)
            end
        end
        for G in (IMRPhenomXAS, IMRPhenomXAS_NRTidalv3)
            @test_throws ArgumentError hphc(
                f,
                merge(base, (; mass_1 = 1001.0, mass_2 = 1.0)),
                G(),
            )
        end
    end

    @testset "cutoff edges" begin
        # TaylorF2 keeps the final frequency at its Schwarzschild ISCO by default.
        f_isco_bbh = PhenomWaveforms.taylorf2_isco(
            Float64(π) * (base.mass_1 + base.mass_2) * PhenomWaveforms.MTSUN_SI,
        )
        f_exact = range(0.0; step = f_isco_bbh / 64, length = 130)
        ht = hphc(f_exact, base, TaylorF2())
        @test !iszero(ht[65, 1])
        @test all(iszero, ht[66:end, :])
        apt = amplitude_phase(f_exact, base, TaylorF2())
        @test apt.amplitude[65] > 0
        @test all(iszero, apt.amplitude[66:end]) && all(iszero, apt.phase[66:end])

        # For 1.4 + 1.4 M☉, ISCO is ~1570.42 Hz.
        bns14 = merge(base, (; mass_1 = 1.4, mass_2 = 1.4))
        fbns = 0.0:1.0:2048.0
        hbns = hphc(fbns, bns14, TaylorF2())
        @test !iszero(hbns[1571, 1])
        @test all(iszero, hbns[1572:end, :])

        # Explicit fmax composes with cutoff = :isco and runs past ISCO without a cutoff.
        @test hphc(f, base, TaylorF2(; fmax = 400.0)) == hphc(f, base, TaylorF2())
        h_below = hphc(f, base, TaylorF2(; fmax = 50.0))
        @test !iszero(h_below[searchsortedfirst(f, 50.0), 1])
        @test all(iszero, h_below[f .> 50.0, :])
        h_past = hphc(f, base, TaylorF2(; fmax = 400.0, cutoff = nothing))
        @test !iszero(h_past[searchsortedfirst(f, 400.0), 1])
        @test all(iszero, h_past[f .> 400.0, :])

        # IMRPhenomXAS keeps the final frequency at 0.3 / M_sec.
        p = (
            mass_1 = 180.0,
            mass_2 = 120.0,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 0.2,
        )
        cutoff = 0.3 / ((p.mass_1 + p.mass_2) * PhenomWaveforms.MTSUN_SI)
        fc = range(0; step = cutoff / 64, length = 130)
        h = hphc(fc, p, IMRPhenomXAS())
        @test !iszero(h[65, 1])
        @test all(iszero, h[66:end, 1])

        # IMRPhenomD excludes its rounded-down cutoff, including in `amplitude_phase`.
        pd = merge(p, (; mass_1 = 130.0, mass_2 = 100.0, phase = 1.1, a_1 = 0.3, a_2 = 0.2))
        fd = range(0, 256; step = 0.25)
        df = 0.25
        fcut = PhenomWaveforms.F_CUT / ((pd.mass_1 + pd.mass_2) * PhenomWaveforms.MTSUN_SI)
        gd = IMRPhenomD(; fmin = 25.0, fmax = fcut)
        f_min, f_max = PhenomWaveforms.frequency_bounds(gd, fd)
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
        @test any(!iszero, hphc(range(1, 512; step = 0.25), base, s))
        @test_throws ArgumentError hphc(range(0, 512; step = -0.25), base, s)
        @test_throws ArgumentError hphc(range(0, 0; length = 1), base, s)
    end

    @testset "masking and f_max" begin
        for g_bounded in (
                IMRPhenomD(; fmin = 30, fmax = 200),
                TaylorF2(; fmin = 30, fmax = 200, cutoff = nothing),
                IMRPhenomXAS(; fmin = 30, fmax = 200),
            )
            h = hphc(f, base, g_bounded)
            below = f .< 30
            above = f .> 200
            inside = .!(below .| above)
            @test all(iszero, h[:, 1][below]) && all(iszero, h[:, 2][below])
            @test all(iszero, h[:, 1][above]) && all(iszero, h[:, 2][above])
            @test all(!iszero, h[:, 1][inside][1:(end - 1)])
        end
        for (g_default, g_explicit) in (
                (IMRPhenomD(; fmin = 30), IMRPhenomD(; fmin = 30, fmax = last(f))),
                (TaylorF2(; fmin = 30), TaylorF2(; fmin = 30, fmax = last(f))),
                (
                    TaylorF2(; fmin = 30, cutoff = nothing),
                    TaylorF2(; fmin = 30, fmax = last(f), cutoff = nothing),
                ),
                (IMRPhenomXAS(; fmin = 30), IMRPhenomXAS(; fmin = 30, fmax = last(f))),
            )
            # `fmax = nothing` means the last frequency of the grid.
            h_default = hphc(f, base, g_default)
            h_explicit = hphc(f, base, g_explicit)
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

@testitem "precessing input validation" setup = [Common, Setup_generators] begin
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
            @test spin_support(g) === :precessing
            @test isdifferentiable(g)
            h = @inferred hphc(fp, binary, g)
            @test any(!iszero, h)
            @test hphc(fp, CBCParameters(binary), g) == h
            bad(; kwargs...) = merge(binary, NamedTuple(kwargs))
            # Keys that do not describe the source are ignored, and zero tides and eccentricity drop.
            harmless = bad(unknown = 1.0, lambda_1 = 0.0, eccentricity = 0.0)
            @test hphc(fp, harmless, g) == h

            # An invalid source is rejected.
            for p in (
                    bad(lambda_1 = 1.0),
                    bad(eccentricity = 0.1),
                    Base.structdiff(binary, NamedTuple{(:theta_jn,)}(binary)),
                    bad(a_1 = 1.2),
                    bad(a_1 = -0.1),
                    bad(mass_1 = 20.0),
                    bad(mass_2 = 0.0),
                    bad(mass_1 = 2.5e4, mass_2 = 24.0),
                    bad(luminosity_distance = 0.0),
                    bad(luminosity_distance = -1.0),
                    bad(mass_1 = Inf),
                )
                @test_throws ArgumentError hphc(fp, p, g)
            end
            for key in (:mass_1, :a_1, :tilt_1, :theta_jn, :phi_jl)
                p = bad(; NamedTuple{(key,)}((NaN,))...)
                @test_throws ArgumentError hphc(fp, p, g)
            end
            source = CBCParameters(binary)
            for p in (
                    CBCParameters(source; tides = Tides(1.0, 1.0)),
                    CBCParameters(source; orbit = Eccentric(0.1)),
                )
                @test_throws ArgumentError hphc(fp, p, g)
            end
            @test any(!iszero, hphc(fp, bad(mass_1 = 1000.0, mass_2 = 1.0), g))

            # Every form rejects a bad grid.
            for p in (binary, source), f in (0.0:1.0:0.0, 0.0:-1.0:-5.0, -1.0:1.0:10.0)
                @test_throws ArgumentError hphc(f, p, g)
            end

            # Aligned spins agree in both conventions.
            aligned = Base.structdiff(
                binary,
                NamedTuple{(:a_1, :a_2, :tilt_1, :tilt_2, :phi_12, :phi_jl)}(binary),
            )
            signed = merge(aligned, (; chi_1 = 0.5, chi_2 = -0.3))
            tilted = merge(
                aligned,
                (; a_1 = 0.5, a_2 = 0.3, tilt_1 = 0.0, tilt_2 = Float64(π)),
            )
            @test hphc(fp, signed, g) == hphc(fp, tilted, g)

            # A zero reference frequency selects the minimum frequency.
            fallback = G(; fref = 0.0, fmin = 25.0)
            explicit = G(; fref = 25.0, fmin = 25.0)
            @test hphc(fp, binary, fallback) == hphc(fp, binary, explicit)
            @test hphc(fp, binary, fallback) !=
                hphc(fp, binary, G(; fref = 50.0, fmin = 25.0))

            # Degenerate configurations remain finite.
            for p in (
                    merge(binary, (; a_1 = 0.0, a_2 = 0.0)),
                    merge(binary, (; mass_2 = 36.0)),
                    merge(binary, (; mass_2 = 36.0 * (1 + 4 * eps()))),
                    merge(binary, (; theta_jn = 0.0)),
                )
                @test all(isfinite, hphc(fp, p, g))
            end
        end
    end
end

@testitem "precessing cutoff and band" setup = [Common] begin
    binary = (
        mass_1 = 180.0,
        mass_2 = 120.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        a_1 = 0.6,
        a_2 = 0.4,
        tilt_1 = 0.7,
        tilt_2 = 1.9,
        phi_12 = 1.1,
        phi_jl = 2.5,
    )
    # The cutoff of a binary this heavy lies below the 20 Hz starting frequency.
    heavy = merge(binary, (; mass_1 = 5000.0, mass_2 = 5000.0))
    f = 0.0:1.0:512.0
    for g in (IMRPhenomXP(), IMRPhenomXPHM())
        for p in (heavy, CBCParameters(heavy))
            @test_throws ArgumentError hphc(f, p, g)
            h = fill(complex(NaN, NaN), length(f), 2)
            @test_throws ArgumentError hphc!(h, f, p, g)
            @test all(isnan, h)
        end
        # A grid that ends at or below the starting frequency throws.
        for grid in (0.0:1.0:10.0, 0.0:1.0:20.0), p in (binary, CBCParameters(binary))
            @test_throws ArgumentError hphc(grid, p, g)
            h = fill(complex(NaN, NaN), length(grid), 2)
            @test_throws ArgumentError hphc!(h, grid, p, g)
            @test all(isnan, h)
        end
        # A grid above the cutoff or the configured maximum gives zeros.
        @test any(!iszero, hphc(f, binary, g))
        @test all(iszero, hphc(300.0:1.0:400.0, binary, g))
        bounded = typeof(g)(; fmax = 100.0)
        light = merge(binary, (; mass_1 = 36.0, mass_2 = 24.0))
        @test any(!iszero, hphc(150.0:1.0:200.0, light, g))
        @test all(iszero, hphc(150.0:1.0:200.0, light, bounded))
        # The positional constructor skips the check of the configured band.
        inverted = typeof(g)(50.0, 20.0, 20.0)
        @test_throws ArgumentError hphc(f, binary, inverted)
    end
end

@testitem "degenerate MSA initialization" setup = [Common] begin
    using ForwardDiff

    const FDW = PhenomWaveforms
    const MSA_FIELDS = (
        :Omegaz0_coeff,
        :Omegaz1_coeff,
        :Omegaz2_coeff,
        :Omegaz3_coeff,
        :Omegaz4_coeff,
        :Omegazeta0_coeff,
        :Omegazeta1_coeff,
        :Omegazeta2_coeff,
        :Omegazeta3_coeff,
        :Omegazeta4_coeff,
        :phiz_0,
        :zeta_0,
    )
    degenerate_cases = (
        ("aligned", 36.0, 29.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.3, 50.0),
        ("antialigned", 36.0, 29.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.3, 50.0),
        ("high_ratio", 60.0, 7.0, 0.0, 0.0, 0.4, 0.0, 0.0, 0.0, 50.0),
        ("single_spin_precessing", 40.0, 20.0, 0.3, 0.1, 0.2, 0.0, 0.0, 0.0, 50.0),
    )
    generic_case = (40.0, 20.0, 0.2, -0.1, 0.3, -0.1, 0.2, -0.2, 50.0)

    function roots_flag(m1, m2, c1x, c1y, c1z, c2x, c2y, c2z, fref)
        m1_SI, m2_SI, eta, x1, x2, Mtot_SI_wf, _ = FDW.lal_mass_conventions(m1, m2)
        q = x2 / x1
        delta_qq = (1.0 - q) / (1.0 + q)
        Lhat = (0.0, 0.0, 1.0)
        S1v = (c1x * eta / q, c1y * eta / q, c1z * eta / q)
        S2v = (c2x * eta * q, c2y * eta * q, c2z * eta * q)
        S1_0_norm = FDW.xp_vector_l2_norm(S1v)
        S2_0_norm = FDW.xp_vector_l2_norm(S2v)
        piGM = (
            ((Float64(π) * (m1_SI + m2_SI)) * (6.6743e-11 / 299792458.0)) /
                (299792458.0 * 299792458.0)
        )
        v_0 = cbrt(piGM * fref)
        L_0 = FDW.xp_vector_scalar(Lhat, eta / v_0)
        dotS1L = FDW.xp_vector_dot_product(S1v, Lhat)
        dotS2L = FDW.xp_vector_dot_product(S2v, Lhat)
        dotS1Ln = FDW.xp_iszero(S1_0_norm) ? zero(dotS1L) : dotS1L / S1_0_norm
        dotS2Ln = FDW.xp_iszero(S2_0_norm) ? zero(dotS2L) : dotS2L / S2_0_norm
        Seff = (1.0 + q) * dotS1L + (1.0 + 1.0 / q) * dotS2L
        S0 = FDW.xp_vector_sum(S1v, S2v)
        J_0 = FDW.xp_vector_sum(L_0, S0)
        S_0_norm = FDW.xp_vector_l2_norm(S0)
        L_0_norm = FDW.xp_vector_l2_norm(L_0)
        J_0_norm = FDW.xp_vector_l2_norm(J_0)
        S1_norm_2, S2_norm_2 = FDW.compute_spin_norm_squared(
            c1x,
            c1y,
            c1z,
            c2x,
            c2y,
            c2z,
            m1_SI / Mtot_SI_wf,
            m2_SI / Mtot_SI_wf,
        )
        _, Smi2, Spl2, is_deg = FDW.xp_roots_msa(
            L_0_norm,
            J_0_norm,
            S1_norm_2,
            S2_norm_2,
            q,
            eta,
            delta_qq,
            Seff,
            dotS1Ln,
            dotS2Ln,
            S_0_norm,
        )
        return (;
            is_deg,
            eta,
            x1,
            x2,
            q,
            Seff,
            dotS1L,
            dotS2L,
            S0,
            S1v,
            S2v,
            L_0_norm,
            J_0_norm,
            S1_norm_2,
            S2_norm_2,
            Smi2,
            Spl2,
        )
    end

    @testset "roots degeneracy flag and accuracy" begin
        setprecision(BigFloat, 256) do
            for (name, m1, m2, c1x, c1y, c1z, c2x, c2y, c2z, fref) in degenerate_cases
                @testset "$name" begin
                    d64 = roots_flag(m1, m2, c1x, c1y, c1z, c2x, c2y, c2z, fref)
                    @test d64.is_deg === true
                    msa64 = FDW.xp_initialize_msa_system(
                        m1,
                        m2,
                        c1x,
                        c1y,
                        c1z,
                        c2x,
                        c2y,
                        c2z,
                        fref,
                    )
                    msa_bf = FDW.xp_initialize_msa_system(
                        BigFloat(m1),
                        BigFloat(m2),
                        BigFloat(c1x),
                        BigFloat(c1y),
                        BigFloat(c1z),
                        BigFloat(c2x),
                        BigFloat(c2y),
                        BigFloat(c2z),
                        BigFloat(fref),
                    )
                    for field in MSA_FIELDS
                        # Anti-aligned spins have small SAv, so xp_phiz_msa's invSAv^5
                        # terms lose ~3-4 digits in Float64 (~3.7e-12 rel), unrelated
                        # to the factored cp/cm/aw expressions.
                        tol = field === :phiz_0 ? 1.0e-11 : 1.0e-12
                        @test getfield(msa64, field) ≈
                            Float64(getfield(msa_bf, field)) rtol = tol
                    end

                    # Factored Float64 cp/cm/aw match the unfactored LAL expressions in 256-bit BigFloat.
                    dbf = roots_flag(
                        BigFloat(m1),
                        BigFloat(m2),
                        BigFloat(c1x),
                        BigFloat(c1y),
                        BigFloat(c1z),
                        BigFloat(c2x),
                        BigFloat(c2y),
                        BigFloat(c2z),
                        BigFloat(fref),
                    )
                    eta2_bf = dbf.eta^2
                    SAv2_bf = (dbf.Spl2 + dbf.Smi2) / 2
                    c1_bf = (
                        (dbf.J_0_norm^2 - dbf.L_0_norm^2 - SAv2_bf) / (2 * dbf.L_0_norm)
                    ) *
                        dbf.eta
                    cp_bf = dbf.Spl2 * eta2_bf - c1_bf^2
                    cm_bf = dbf.Smi2 * eta2_bf - c1_bf^2
                    S0m_bf = dbf.S1_norm_2 - dbf.S2_norm_2
                    aw_bf = (
                        (-3 * (1 + dbf.q) / dbf.q) *
                            (
                                2 * (1 + dbf.q) * eta2_bf * dbf.Seff * c1_bf -
                                    (1 + dbf.q) * c1_bf^2 +
                                    (1 - dbf.q) * eta2_bf * S0m_bf
                            )
                    )

                    eta2 = d64.eta^2
                    du = (-2.5e-10) / d64.L_0_norm
                    w = (
                        (d64.S0[1]^2 + d64.S0[2]^2) -
                            2 * du * (d64.dotS1L + d64.dotS2L) -
                            du^2
                    )
                    cm = eta2 * w
                    cp = eta2 * (1.0e-9 + w)
                    aw = (
                        ((-3.0 * (1.0 + d64.q)) / d64.q) *
                            eta2 *
                            (
                                (
                                    (1.0 - d64.q) *
                                        (
                                            (d64.S1v[1]^2 + d64.S1v[2]^2) -
                                                (d64.S2v[1]^2 + d64.S2v[2]^2)
                                        )
                                ) +
                                    (
                                        (1.0 + d64.q) *
                                            (
                                                (-2 * du) *
                                                    (
                                                        d64.x1 * d64.dotS1L +
                                                            d64.x2 * d64.dotS2L
                                                    ) -
                                                    du^2
                                            )
                                    )
                            )
                    )
                    @test cp ≈ Float64(cp_bf) rtol = 1.0e-12
                    @test cm ≈ Float64(cm_bf) rtol = 1.0e-12
                    @test aw ≈ Float64(aw_bf) rtol = 1.0e-12
                end
            end
        end
        @test roots_flag(generic_case...).is_deg === false
    end

    @testset "ForwardDiff type stability" begin
        tag = ForwardDiff.Tag(FDW.xp_initialize_msa_system, Float64)
        dual(x, p) = ForwardDiff.Dual{typeof(tag)}(x, p)
        high_ratio = degenerate_cases[3]
        @test (
            @inferred FDW.xp_initialize_msa_system(
                dual(high_ratio[2], 1.0),
                dual(high_ratio[3], 0.0),
                dual(high_ratio[4], 0.0),
                dual(high_ratio[5], 0.0),
                dual(high_ratio[6], 0.0),
                dual(high_ratio[7], 0.0),
                dual(high_ratio[8], 0.0),
                dual(high_ratio[9], 0.0),
                high_ratio[10],
            )
        ) isa
            NamedTuple
        @test (
            @inferred FDW.xp_initialize_msa_system(
                dual(generic_case[1], 1.0),
                dual(generic_case[2], 0.0),
                dual(generic_case[3], 0.0),
                dual(generic_case[4], 0.0),
                dual(generic_case[5], 0.0),
                dual(generic_case[6], 0.0),
                dual(generic_case[7], 0.0),
                dual(generic_case[8], 0.0),
                generic_case[9],
            )
        ) isa
            NamedTuple
    end
end
