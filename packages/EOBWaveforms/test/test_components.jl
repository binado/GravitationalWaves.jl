using TestItems

@testitem "Components against pySEOBNR" setup = [Common] begin
    using StaticArrays: SVector
    using TOML: TOML

    const E = EOBWaveforms
    reference = TOML.parsefile(joinpath((@__DIR__), "components.toml"))
    fits = (
        :iv_habs,
        :iv_hdotdot,
        :iv_omega,
        :iv_omegadot,
        :mr_c1f,
        :mr_c2f,
        :mr_d1f,
        :mr_d2f,
    )
    r, phi, pr, L = 12.0, 0.3, -0.005, 4.0
    for c in reference["cases"]
        @testset "q = $(c["q"]), χ = ($(c["chi1"]), $(c["chi2"]))" begin
            H = E.AlignedHamiltonian(c["q"], 1.0, c["chi1"], c["chi2"])
            modes = E.multipoles(H)
            @test H.a6 ≈ c["a6"] rtol = 1.0e-9
            @test H.dSO ≈ c["dSO"] rtol = 1.0e-9
            @test E.attachment_delay(H) ≈ c["attachment_delay"] rtol = 1.0e-9
            @test H(r, pr, L) ≈ c["energy"] rtol = 1.0e-9
            @test E.metric(H, r).xi ≈ c["xi"] rtol = 1.0e-9
            @test E.hamiltonian_gradient(H, SVector(r, pr, L)) ≈ c["gradient"] rtol = 1.0e-9
            circular = E.circular_frequency(H, r, L)
            @test circular ≈ c["circular_frequency"] rtol = 1.0e-9

            omega, energy = E.orbital_frequency(H, r, pr, L), H.nu * H(r, pr, L)
            @test E.radiation_flux(modes, H.nu, L, omega, circular, energy) ≈
                c["flux"] rtol = 1.0e-9
            mode = E.log_factorized_mode(modes[1, 2], H.nu, phi, L, omega, circular, energy)
            @test exp(mode) ≈ complex(c["mode"]...) rtol = 1.0e-9

            state = E.initial_state(H, c["initial_frequency"])
            @test state[SVector(1, 4, 3)] ≈ c["initial_conditions"] rtol = 1.0e-9
            @test E.final_mass(H) ≈ c["final_mass"] rtol = 1.0e-9
            @test E.final_spin(H) ≈ c["final_spin"] rtol = 1.0e-9
            for name in fits
                @test getfield(E, name)(H) ≈ c[String(name)] rtol = 1.0e-9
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
        H = E.AlignedHamiltonian(q, 1.0, chi_1, chi_2)
        reference = ForwardDiff.gradient(Base.splat(H), u)
        @test E.hamiltonian_gradient(H, u) ≈ reference rtol = 1.0e-11
        du = SVector(-0.3, 0.02, -0.1)
        hessian = ForwardDiff.hessian(Base.splat(H), u)
        @test E.gradient_rate(H, u, du) ≈ hessian * du rtol = 1.0e-11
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

@testitem "Quasinormal modes" setup = [Common] begin
    using TOML: TOML

    const E = EOBWaveforms
    include(joinpath((@__DIR__), "..", "scripts", "kerr_qnm.jl"))
    # Spins between the Chebyshev points of the table.
    for a in (-0.985, -0.6, -0.1, 0.0, 0.3, 0.686, 0.9, 0.97, 0.995, 0.9998)
        @test E.qnm_220(a) ≈ kerr_qnm(a) rtol = 1.0e-9
    end
    # The cubic spline of qnm is off by 1e-7 at the highest spins.
    reference = TOML.parsefile(joinpath((@__DIR__), "components.toml"))
    for c in reference["qnm"]
        @test E.qnm_220(c["spin"]) ≈ complex(c["frequency"]...) rtol = 2.0e-7
    end
    @test_throws ArgumentError E.qnm_220(1.1)
    @test_throws ArgumentError E.qnm_220(NaN)
end
