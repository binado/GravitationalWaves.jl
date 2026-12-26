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
            @test E.gradient(E.GRADIENT, H, SVector(r, pr, L)) ≈ c["gradient"] rtol = 1.0e-9
            circular = E.circular_frequency(H, r, L)
            @test circular ≈ c["circular_frequency"] rtol = 1.0e-9

            omega, energy = E.orbital_frequency(H, r, pr, L), H.nu * H(r, pr, L)
            @test E.radiation_flux(modes, H.nu, L, omega, circular, energy) ≈
                c["flux"] rtol = 1.0e-9
            mode = E.factorized_mode(modes[1, 2], H.nu, phi, L, omega, circular, energy)
            @test mode ≈ complex(c["mode"]...) rtol = 1.0e-9

            state = E.initial_state(H.X_1, H.X_2, H.chi_1, H.chi_2, c["initial_frequency"])
            @test state[SVector(1, 4, 3)] ≈ c["initial_conditions"] rtol = 1.0e-9
            @test E.final_mass(H) ≈ c["final_mass"] rtol = 1.0e-9
            @test E.final_spin(H) ≈ c["final_spin"] rtol = 1.0e-9
            for name in fits
                @test getfield(E, name)(H) ≈ c[String(name)] rtol = 1.0e-9
            end
        end
    end
    for c in reference["qnm"]
        @test E.qnm_220(c["spin"]) ≈ complex(c["frequency"]...) rtol = 1.0e-10
    end
    @test_throws ArgumentError E.qnm_220(1.1)
end
