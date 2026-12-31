using TestItems

@testitem "Components against pySEOBNR" setup = [Common] begin
    using StaticArrays: SVector
    using TOML: TOML

    const E = EOBWaveforms
    reference = TOML.parsefile(joinpath((@__DIR__), "components.toml"))
    r, phi, pr, L = 12.0, 0.3, -0.005, 4.0
    for c in reference["cases"]
        @testset "q = $(c["q"]), χ = ($(c["chi1"]), $(c["chi2"]))" begin
            binary = E.AlignedBinary(c["q"], 1.0, c["chi1"], c["chi2"])
            H = E.AlignedHamiltonian(binary)
            modes = E.multipoles(binary)
            @test H.a6 ≈ c["a6"] rtol = 1.0e-9
            @test H.dSO ≈ c["dSO"] rtol = 1.0e-9
            @test E.attachment_delay(binary) ≈ c["attachment_delay"] rtol = 1.0e-9
            @test H(r, pr, L) ≈ c["energy"] rtol = 1.0e-9
            @test E.metric(H, r).xi ≈ c["xi"] rtol = 1.0e-9
            @test E.hamiltonian_gradient(H, SVector(r, pr, L)) ≈ c["gradient"] rtol = 1.0e-9
            circular = E.circular_frequency(H, r, L)
            @test circular ≈ c["circular_frequency"] rtol = 1.0e-9

            omega, energy = E.orbital_frequency(H, r, pr, L), H.nu * H(r, pr, L)
            @test E.radiation_flux(modes, H.nu, L, omega, circular, energy) ≈
                c["flux"] rtol = 1.0e-9
            prefactor, residual = E.mode_factors(
                modes[1, 2],
                H.nu,
                L,
                omega,
                circular,
                energy,
            )
            @test exp(prefactor) * residual * cis(-2 * phi) ≈
                complex(c["mode"]...) rtol = 1.0e-9

            state = E.initial_state(H, modes, c["initial_frequency"])
            @test state[SVector(1, 4, 3)] ≈ c["initial_conditions"] rtol = 1.0e-9
            @test E.final_mass(binary) ≈ c["final_mass"] rtol = 1.0e-9
            @test E.final_spin(binary) ≈ c["final_spin"] rtol = 1.0e-9
            for (l, m) in E.AVAILABLE_MODES
                input = E.input_values(binary, Val((l, m)))
                # Upstream's frequency fits are negative, but it uses their magnitudes.
                expected = [
                    c["iv_habs_$l$m"],
                    get(c, "iv_hdot_$l$m", 0.0),
                    c["iv_hdotdot_$l$m"],
                    abs(c["iv_omega_$l$m"]),
                    abs(c["iv_omegadot_$l$m"]),
                ]
                @test collect(input) ≈ expected rtol = 1.0e-9
                @test collect(E.ringdown_coefficients(binary, Val((l, m)))) ≈
                    [
                        c["mr_$(name)_$l$m"]
                        for name in ("c1f", "c2f", "d1f", "d2f")
                    ] rtol = 1.0e-9
            end
            for (l, m) in ((2, 1), (4, 3), (5, 5))
                @test E.signed_amplitude(binary, Val((l, m))) ≈
                    c["iv_hsign_$l$m"] rtol = 1.0e-9
            end
        end
    end
end

@testitem "Generated derivatives of the Hamiltonian" setup = [Common] begin
    using ForwardDiff: ForwardDiff
    using StaticArrays: SVector

    const E = EOBWaveforms
    for (q, chi_1, chi_2) in (
            (1.0, 0.0, 0.0),
            (1.0, 0.5, -0.3),
            (8.0, -0.99, 0.6),
            (100.0, 0.99, 0.99),
        ), u in (
            SVector(20.0, -1.0e-4, 4.9),
            SVector(5.0, -0.05, 3.4),
            SVector(2.5, 0.0, 3.0),
        )
        H = E.AlignedHamiltonian(E.AlignedBinary(q, 1.0, chi_1, chi_2))
        reference = ForwardDiff.gradient(Base.splat(H), u)
        @test E.hamiltonian_gradient(H, u) ≈ reference rtol = 1.0e-11
        du = SVector(-0.3, 0.02, -0.1)
        hessian = ForwardDiff.hessian(Base.splat(H), u)
        @test E.gradient_rate(H, u, du) ≈ hessian * du rtol = 1.0e-11
    end
end

@testitem "Modes with a vanishing amplitude" setup = [Common] begin
    const E = EOBWaveforms
    # The odd-m modes of equal binaries vanish at all times, and have a phase nonetheless.
    e = E.evolve(30.0, 30.0, 0.3, 0.3, GENERATOR)
    for (l, m) in ((2, 1), (3, 3), (4, 3), (5, 5))
        value, rate, acceleration = E.matching_jets(e, e.t_attach, e.modes[l - 1, m])
        @test all(iszero, value[1:4]) && all(iszero, rate[1:4])
        @test all(isfinite, value) && all(isfinite, rate) && all(isfinite, acceleration)
    end
    # The amplitude of (4,3) changes sign before the attachment, and its phase does not jump.
    e = E.evolve(30.0, 30.0, 0.5, -0.3, GENERATOR)
    times = range(e.t_attach - 80, e.t_attach; length = 2001)
    y = [E.matching_functions(e, e.solution(t), e.modes[3, 3]) for t in times]
    amplitude, phase = getindex.(y, 1), getindex.(y, 5)
    @test first(amplitude) < 0 < last(amplitude)
    @test maximum(abs, diff(phase)) < 0.1
    unity = (; a = zeros(3), b = zeros(2))
    for (t, y) in zip(times[1:200:end], y[1:200:end])
        u = e.solution(t)
        h = E.mode_envelope(e, unity, u, e.modes[3, 3]) * cis(-3 * (u[2] - e.phi_ref))
        @test h ≈ y[1] * cis(y[5]) rtol = 1.0e-10
    end
end

@testitem "Calibrated amplitudes" setup = [Common] begin
    const E = EOBWaveforms
    amplitude(e, c, t) = first(E.matching_functions(e, e.solution(t), c)) / e.binary.nu
    # Generic binaries where the calibrated amplitudes are positive, negative, and too small to be used.
    for (m1, m2, chi_1, chi_2) in (
            (40.0, 25.0, 0.3, -0.15),
            (30.0, 30.0, 0.5, -0.3),
            (30.5, 29.5, 0.0, 0.0),
        )
        e = E.evolve(m1, m2, chi_1, chi_2, GENERATOR)
        dominant = E.input_values(e.binary, Val((2, 2))).amplitude
        (; nu) = e.binary
        for (mode, smallest) in (
                ((2, 1), dominant / 300),
                ((4, 3), dominant / (200 * nu * (1 - 0.4 * (chi_1 - chi_2)))),
                ((5, 5), dominant / 2000),
            )
            t = e.t_attach - E.attachment_lead(mode)
            c = E.calibrated_multipole(e, mode, t)
            target = E.signed_amplitude(e.binary, Val(mode))
            @test abs(amplitude(e, c, t)) ≈ max(abs(target), smallest) rtol = 1.0e-8
            abs(target) > smallest && @test sign(amplitude(e, c, t)) == sign(target)
        end
        # The other modes, and the multipoles behind the flux, stay as they are.
        @test E.calibrated_multipole(e, (3, 3), e.t_attach) === e.modes[2, 3]
        @test iszero(e.modes[1, 1].f[8]) && iszero(e.modes[4, 5].f[6])
    end
end

@testitem "Time derivatives" setup = [Common] begin
    using ForwardDiff: ForwardDiff
    using SpecialFunctions: digamma, loggamma, polygamma

    const E = EOBWaveforms
    first_two(f, t) = (
        ForwardDiff.derivative(f, t),
        ForwardDiff.derivative(s -> ForwardDiff.derivative(f, s), t),
    )
    functions = (
        t -> 2 / t - t^3 + t^-2,
        t -> exp(-t) * log(t),
        t -> sqrt(t) / cbrt(1 + t),
        t -> t^1.5 - (1 + t)^(1 // 3),
        t -> abs2(log(complex(t, 1 - t^2))),
    )
    for f in functions, t in (0.4, 1.7)
        y = f(E.Jet(t, 1.0, 0.0))
        @test y.value ≈ f(t)
        @test all(isapprox.((y.rate, y.acceleration), first_two(f, t); rtol = 1.0e-12))
    end
    # Circular orbits have zero radial momentum.
    zero_momentum = E.Jet(0.0, 1.0, 0.0)
    @test [getfield(zero_momentum^n, :acceleration) for n in 0:4] == [0, 0, 2, 0, 0]
    # On the line z = 3 - 2i t.
    y = E.gamma_derivative(-1, complex(E.Jet(3.0, 0.0, 0.0), E.Jet(-0.2, -2.0, 0.0)))
    z = 3.0 - 0.2im
    @test E.value(y) ≈ loggamma(z)
    @test complex(real(y).rate, imag(y).rate) ≈ -2im * digamma(z)
    @test complex(real(y).acceleration, imag(y).acceleration) ≈ -4 * polygamma(1, z)
end

@testitem "Postadiabatic inspiral" tags = [:ad] setup = [Common] begin
    using StaticArrays: SVector

    const E = EOBWaveforms
    settings = (; fmin = 10.0, fref = 14.0, reltol = 1.0e-12, abstol = 1.0e-13)
    precise = SEOBNRv5HM(; settings...)
    integrated = SEOBNRv5HM(; settings..., postadiabatic = false)
    # Comparable masses, high spins, and an unequal binary whose integration starts outside r = 10.
    for x in ((40.0, 25.0, 0.3, -0.15), (40.0, 25.0, 0.9, 0.9), (50.0, 5.0, -0.6, 0.3))
        e, reference = E.evolve(x..., precise), E.evolve(x..., integrated)
        # Time and phase between two radii. The integrated orbit starts with a small eccentricity.
        p = (; e.H, e.modes)
        function at_radius(r)
            solution = reference.solution
            t = E.crossing_time(E.radius_excess, solution, extrema(solution.t), (; p..., r))
            return t, solution(t)[2]
        end
        first_state, last_state = e.inspiral.((-0.2, -1.0))
        dt = e.inspiral.times[end] -
            E.interpolate(-0.2, e.inspiral.points, e.inspiral.times)
        expected = at_radius(last_state[1]) .- at_radius(first_state[1])
        @test last_state[2] - first_state[2] ≈ expected[2] atol = 5.0e-3
        @test dt ≈ expected[1] atol = 0.5
        # The numerical integration takes over where the inspiral ends.
        @test e.solution(e.solution.t[1]) ≈ last_state
        # The reference frequency is reached during the inspiral.
        u = e.inspiral(0.0)
        omega_ref = E.orbital_frequency(e.H, u[1], u[3], u[4])
        @test E.crossing_phase(e.inspiral, (; p..., omega = omega_ref)) ≈ u[2]

        # Derivatives of the time and phase that the inspiral adds.
        h = 1.0e-4
        summary(y) = (d = E.evolve(y..., precise); SVector(d.t_attach, d.phi_ref))
        dual = summary(E.seed(SVector(x)))
        for j in 1:4
            step(s) = summary(ntuple(i -> x[i] + s * h * (i == j), 4))
            difference = (8 * (step(1) - step(-1)) - (step(2) - step(-2))) / (12 * h)
            @test E.partial.(dual, j) ≈ difference rtol = 1.0e-6
        end
    end
    # Binaries that start close to the switch are integrated from the start. The waveform hardly jumps
    # there, while starting from a circular orbit would change it by 0.06.
    x = (PARAMS.mass_1, PARAMS.mass_2, PARAMS.chi_1, PARAMS.chi_2)
    (; H) = E.evolve(x..., precise)
    L = E.circular_momentum(H, 11.5)
    limit = E.orbital_frequency(H, 11.5, 0.0, L) / (π * (x[1] + x[2]) * E.MTSUN_SI)
    below, above = (
        SEOBNRv5HM(; fmin = limit * factor, fref = 30.0, reltol = 1.0e-12, abstol = 1.0e-13)
        for factor in (1 - 1.0e-9, 1 + 1.0e-9)
    )
    @test !isnothing(E.evolve(x..., below).inspiral)
    @test isnothing(E.evolve(x..., above).inspiral)
    @test hphc(GRID, PARAMS, below) ≈ hphc(GRID, PARAMS, above) rtol = 5.0e-3
    # Heavy binaries start near the last stable orbit when the spins are opposite to the orbit. An
    # inspiral from a lower frequency settles before it reaches the same radius, which gives the true
    # time left there. The start has to come closer to it than a circular orbit does; the eighth
    # order does not.
    for q in (1.0, 8.0, 50.0), chi in (-0.99, 0.9)
        heavy = (200.0 * q / (1 + q), 200.0 / (1 + q), chi, chi)
        time_left(e) = e.t_attach - e.solution.t[1]
        start = E.evolve(heavy..., SEOBNRv5HM(fmin = 20.0))
        circular = E.evolve(heavy..., SEOBNRv5HM(fmin = 20.0, postadiabatic = false))
        settled = E.evolve(
            heavy...,
            SEOBNRv5HM(; fmin = 4.0, fref = 4.0, postadiabatic = false),
        )
        p = (; settled.H, settled.modes, r = first(circular.solution.u[1]))
        span = (settled.solution.t[1], settled.t_attach)
        expected = settled.t_attach -
            E.crossing_time(E.radius_excess, settled.solution, span, p)
        @test abs(time_left(start) - expected) < abs(time_left(circular) - expected) / 2
    end
    @test hphc(GRID, PARAMS, SEOBNRv5HM(fmin = 10.0)) ≈
        hphc(GRID, PARAMS, SEOBNRv5HM(fmin = 10.0, postadiabatic = false)) rtol = 0.03
end

@testitem "Mode mixing" setup = [Common] begin
    using TOML: TOML

    const E = EOBWaveforms
    reference = TOML.parsefile(joinpath((@__DIR__), "components.toml"))
    for c in reference["overlaps"]
        mu(key) = complex(c[key]...)
        @test all(
            isapprox.(
                E.mixing_factors(Val((3, 2)), c["spin"]),
                conj.((mu("mu_32_2") / mu("mu_22_2"), mu("mu_32_3")));
                rtol = 1.0e-12,
            ),
        )
        @test all(
            isapprox.(
                E.mixing_factors(Val((4, 3)), c["spin"]),
                conj.((mu("mu_43_3") / mu("mu_33_3"), mu("mu_43_4")));
                rtol = 1.0e-12,
            ),
        )
    end

    # The terms add up to the mode at its attachment, and the second one is a multiple of the dominant mode.
    e = E.evolve(40.0, 25.0, 0.3, -0.15, GENERATOR)
    M, j = E.final_mass(e.binary), E.final_spin(e.binary)
    t = e.t_attach
    start(mode) = E.nonquasicircular_corrections(
        e,
        E.calibrated_multipole(e, mode, t),
        t,
    ).start
    for (mode, dominant) in ((3, 2) => (2, 2), (4, 3) => (3, 3))
        own, mixed = E.ringdown_terms(e, mode, start(mode), M, j)
        @test own(0.0) + mixed(0.0) ≈ first(E.complex_start(start(mode))) rtol = 1.0e-10
        ratio = first(E.mixing_factors(Val(mode), j))
        unmixed = first(E.ringdown_terms(e, dominant, start(dominant), M, j))
        @test all(mixed(s) ≈ ratio * unmixed(s) for s in (0.0, 5.0, 40.0))
    end
end

@testitem "Quasinormal modes" setup = [Common] begin
    using TOML: TOML

    const E = EOBWaveforms
    include(joinpath((@__DIR__), "..", "scripts", "kerr_qnm.jl"))
    reference = TOML.parsefile(joinpath((@__DIR__), "components.toml"))
    for ((l, m), guess) in STATIC_FREQUENCIES
        mode = Val((l, m))
        # Spins between the Chebyshev points of the table.
        for a in (-0.985, -0.6, -0.1, 0.0, 0.3, 0.686, 0.9, 0.97, 0.995, 0.9998)
            @test E.qnm_frequency(a, mode) ≈ kerr_qnm(a; l, m, guess) rtol = 1.0e-9
        end
        # The cubic spline of qnm is off by up to 4e-7 at the highest spins.
        for c in reference["qnm"]
            @test E.qnm_frequency(c["spin"], mode) ≈
                complex(c["frequency_$l$m"]...) rtol = 5.0e-7
        end
    end
    @test_throws ArgumentError E.qnm_frequency(1.1, Val((2, 2)))
    @test_throws ArgumentError E.qnm_frequency(NaN, Val((2, 2)))
end
