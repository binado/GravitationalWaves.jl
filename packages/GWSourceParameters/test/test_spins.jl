using TestItems

@testsnippet Setup_spins begin
    using ForwardDiff
end

@testitem "spins" setup = [Common, Setup_spins] begin
    @testset "effective spins" begin
        @test effective_spin(0.5, 0.5, 0.7) ≈ 0.5
        @test effective_spin(0.4, -0.4, 1.0) == 0.0
        @test effective_spin(0.3, 0.2, 0.5) ≈ (0.3 + 0.2 * 0.5) / 1.5
        # Spin 1 dominates when q = 1 and the spins are equal.
        @test effective_precessing_spin(0.3, 0.4, 0.0, 0.0, 0.8) ≈ 0.5
        @test effective_precessing_spin(0.0, 0.0, 0.6, 0.8, 1.0) ≈ 1.0
        @test effective_precessing_spin(0.0, 0.0, 0.0, 0.0, 0.5) == 0.0
    end

    @testset "alignment test uses the rounded double" begin
        @test is_aligned(0.0, 1.0)
        @test is_aligned(0.5, 0.0)
        @test is_aligned(0.5, Float64(π))
        @test !is_aligned(0.5, 1.0)
        @test !is_aligned(0.5, π - 1.0e-12)
    end
end

@testitem "frames" setup = [Common, Setup_spins] begin
    base = (mass_1 = 36.0, mass_2 = 29.0, theta_jn = 0.4, phase = 1.3)
    precessing = merge(
        base,
        (a_1 = 0.6, a_2 = 0.4, tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1, phi_jl = 2.5),
    )

    @testset "aligned branch is exact" begin
        s = spins_to_lal_frame(
            merge(base, (a_1 = 0.3, a_2 = 0.2, tilt_2 = Float64(π))),
            50.0,
        )
        @test s.iota == 0.4
        @test (s.s1x, s.s1y, s.s2x, s.s2y) == (0.0, 0.0, 0.0, 0.0)
        @test s.s1z == 0.3
        @test s.s2z == 0.2 * cos(Float64(π)) == -0.2
    end

    @testset "zero spin magnitude counts as aligned" begin
        s = spins_to_lal_frame(merge(base, (a_1 = 0.0, a_2 = 0.5, tilt_1 = 1.0)), 50.0)
        @test s.s1z == 0.0
        @test s.iota == 0.4
    end

    @testset "precessing invariants" begin
        s = spins_to_lal_frame(precessing, 50.0)
        p = precessing
        @test hypot(s.s1x, s.s1y, s.s1z) ≈ p.a_1
        @test hypot(s.s2x, s.s2y, s.s2z) ≈ p.a_2
        # The tilts are angles to L̂, which is the z axis of the LAL frame.
        @test s.s1z ≈ p.a_1 * cos(p.tilt_1)
        @test s.s2z ≈ p.a_2 * cos(p.tilt_2)
        # The relative azimuth of the spins is phi_12.
        s1s2 = s.s1x * s.s2x + s.s1y * s.s2y + s.s1z * s.s2z
        @test s1s2 ≈
            p.a_1 *
                p.a_2 *
                (
                    sin(p.tilt_1) * sin(p.tilt_2) * cos(p.phi_12) +
                        cos(p.tilt_1) * cos(p.tilt_2)
                )
        @test 0 <= s.iota <= π
    end

    @testset "zero spins give iota = theta_jn" begin
        # Nearly aligned spins: J ≈ L so the inclination is theta_jn.
        s = transform_precessing_initial_conditions(
            0.4,
            1.0,
            1.0e-9,
            1.0e-9,
            0.5,
            0.5,
            0.5,
            36.0,
            29.0,
            50.0,
            1.3,
        )
        @test s.iota ≈ 0.4 atol = 1.0e-6
    end

    @testset "phase rotates the spins about L" begin
        a = spins_to_lal_frame(precessing, 50.0)
        b = spins_to_lal_frame(merge(precessing, (phase = precessing.phase + 0.5,)), 50.0)
        @test a.iota ≈ b.iota
        @test a.s1z ≈ b.s1z
        @test hypot(a.s1x, a.s1y) ≈ hypot(b.s1x, b.s1y)
        # N̂ sits at azimuth π/2 - phase, so a phase shift of δ rotates the in-plane spins by -δ about z.
        @test mod2pi(atan(b.s1y, b.s1x) - atan(a.s1y, a.s1x) + π) - π ≈ -0.5
    end

    @testset "N parallel to L falls back to a fixed azimuth reference" begin
        s = transform_precessing_initial_conditions(
            0.0,
            1.0,
            0.7,
            1.9,
            1.1,
            0.6,
            0.4,
            36.0,
            29.0,
            50.0,
            1.3,
        )
        @test all(isfinite, values(s))
        @test hypot(s.s1x, s.s1y, s.s1z) ≈ 0.6
    end

    @testset "automatic differentiation" begin
        fd(f, x; h = 1.0e-6) = (f(x + h) - f(x - h)) / 2h
        for key in (:iota, :s1x, :s1y, :s1z, :s2x, :s2y, :s2z)
            f(tilt) = getproperty(
                spins_to_lal_frame(merge(precessing, (tilt_1 = tilt,)), 50.0),
                key,
            )
            @test ForwardDiff.derivative(f, 0.7) ≈ fd(f, 0.7) rtol = 1.0e-6 atol = 1.0e-8
            g(phi) = getproperty(
                spins_to_lal_frame(merge(precessing, (phi_jl = phi,)), 50.0),
                key,
            )
            @test ForwardDiff.derivative(g, 2.5) ≈ fd(g, 2.5) rtol = 1.0e-6 atol = 1.0e-8
        end
        @test @inferred(spins_to_lal_frame(precessing, 50.0)) isa NamedTuple
    end
end

@testitem "precessing frame geometry" setup = [Common, Setup_spins] begin
    using LinearAlgebra: cross, dot, normalize

    angles = (theta_jn = 0.9, phi_jl = 2.5, tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1)
    rest = (a_1 = 0.6, a_2 = 0.4, mass_1 = 40.0, mass_2 = 25.0, f_ref = 30.0, phase = 2.1)
    frame(p) = transform_precessing_initial_conditions(values(p)...)
    with(; changes...) = merge(angles, rest, values(changes))

    @testset "input angles are recovered from the output vectors" begin
        for T in (Float64, BigFloat), phi_jl in (0.3, 2.5, 4.0, 6.0), theta_jn in (
                0.05,
                0.9,
                2.6,
            )
            p = map(T, with(; phi_jl, theta_jn))
            s = frame(p)
            mass = p.mass_1 + p.mass_2
            eta = p.mass_1 * p.mass_2 / mass^2
            v0 = cbrt(π * mass * GWSourceParameters.MTSUN_SI * p.f_ref)
            l_hat = [0.0, 0.0, 1.0]
            azimuth_n = T(π) / 2 - p.phase
            n_hat = [
                sin(s.iota) * cos(azimuth_n),
                sin(s.iota) * sin(azimuth_n),
                cos(s.iota),
            ]
            j_hat = normalize(
                eta / v0 * (1 + (3 / 2 + eta / 6) * v0^2) * l_hat +
                    (p.mass_1 / mass)^2 * [s.s1x, s.s1y, s.s1z] +
                    (p.mass_2 / mass)^2 * [s.s2x, s.s2y, s.s2z],
            )
            @test acos(dot(j_hat, n_hat)) ≈ theta_jn
            # Azimuth of L̂ about Ĵ, with N̂ at π/2.
            y = normalize(n_hat - dot(n_hat, j_hat) * j_hat)
            x = cross(y, j_hat)
            @test mod2pi(atan(dot(l_hat, y), dot(l_hat, x))) ≈ phi_jl
        end
    end

    @testset "derivatives are finite where an azimuth is undefined" begin
        cases = (
            with(; tilt_1 = 0.0, tilt_2 = 0.0),
            with(; tilt_1 = Float64(π), tilt_2 = 0.0),
            with(; a_1 = 0.0, a_2 = 0.0),
            with(; theta_jn = 0.0, tilt_1 = 0.0, tilt_2 = 0.0),
        )
        for p in cases
            jac = ForwardDiff.jacobian(collect(values(p))) do x
                collect(values(transform_precessing_initial_conditions(x...)))
            end
            @test all(isfinite, jac)
        end
    end

    @testset "number types" begin
        s = frame(with())
        s_big = frame(map(big, with()))
        @test s_big isa NamedTuple{keys(s), NTuple{7, BigFloat}}
        @test collect(values(s_big)) ≈ collect(values(s)) rtol = 1.0e-14
        @test allequal(map(typeof, values(frame(map(Float32, with())))))
    end
end

@testitem "alignment under dual numbers" setup = [Common, Setup_spins] begin
    using ForwardDiff: Dual, jacobian
    @testset "tests look at values, not partials" begin
        @test is_aligned(0.5, Dual(0.0, 1.0))
        @test is_aligned(Dual(0.0, 1.0), 1.0)
        @test is_aligned(0.5, Dual(Float64(π), 1.0))
        @test !is_aligned(0.5, Dual(1.0, 1.0))
        @test !is_aligned(Dual(0.5, 1.0), Dual(Float64(π) - 1.0e-12, 1.0))
    end

    base = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        theta_jn = 0.4,
        phase = 1.3,
        a_2 = 0.2,
        tilt_2 = 0.0,
    )
    keys_ = (:mass_1, :theta_jn, :a_1, :tilt_1)
    function frame(x, tilt_1)
        p = merge(base, NamedTuple{keys_}((x[1], x[2], x[3], tilt_1)))
        return collect(values(spins_to_lal_frame(p, 50.0)))
    end

    @testset "aligned spins have finite derivatives" begin
        for tilt_1 in (0.0, Float64(π))
            jac = jacobian(x -> frame(x, tilt_1), [36.0, 0.4, 0.3])
            @test all(isfinite, jac)
            @test jac[4, 3] ≈ cos(tilt_1) # ∂ s1z / ∂ a_1
            @test jac[1, 2] == 1.0        # ∂ iota / ∂ theta_jn
        end
    end

    @testset "branch selection is type stable" begin
        p = merge(base, (; mass_1 = Dual(36.0, 1.0), a_1 = 0.3, tilt_1 = 0.0))
        @test @inferred(spins_to_lal_frame(p, 50.0)) isa
            NamedTuple{(:iota, :s1x, :s1y, :s1z, :s2x, :s2y, :s2z), <:NTuple{7, Dual}}
    end
end
