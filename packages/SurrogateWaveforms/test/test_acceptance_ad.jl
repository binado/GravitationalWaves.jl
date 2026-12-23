# fatou-ignore-file unused-import: imports serve @testitem scopes via the Setup snippet
using TestItems

@testsnippet Setup_acceptance_ad begin
    using GWSeries
    using Test
    using DifferentiationInterface
    using FiniteDifferences: central_fdm, grad
    using ForwardDiff: ForwardDiff
    using SurrogateWaveforms
    using Mooncake: Mooncake

    const G = SurrogateWaveforms

    const BACKENDS = Pair{
        String,
        Any,
    }["ForwardDiff" => AutoForwardDiff(), "Mooncake" => AutoMooncake(; config = nothing)]

    # Compare the gradient of `f` at `x` from every backend with 5th-order finite differences.
    function check_gradients(f, x; backends = BACKENDS, rtol = 1.0e-6, atol = 1.0e-8)
        reference = grad(central_fdm(5, 1), f, x)[1]
        for (name, backend) in backends
            @testset "$name" begin
                g = DifferentiationInterface.gradient(f, backend, x)
                @test all(isfinite, g)
                @test isapprox(g, reference; rtol, atol)
            end
        end
        return nothing
    end
end

@testitem "Surrogate kernels AD" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    t = [0.0, 0.3, 0.9, 1.4, 2.2, 3.0, 3.1, 4.5]
    u0 = @. sin(2t) + 0.1t^2
    @testset "spline, data" begin
        check_gradients(u -> G.spline_eval(G.NaturalCubicSpline(t, u), 1.234), u0)
    end
    @testset "spline, evaluation point" begin
        spline = G.NaturalCubicSpline(t, u0)
        check_gradients(x -> G.spline_eval(spline, x[1]), [1.234])
    end
    @testset "spline, knots" begin
        check_gradients(tt -> G.spline_eval(G.NaturalCubicSpline(tt, u0), 1.234), t)
    end
    @testset "Wigner-D" begin
        check_gradients(
            q -> begin
                n = sqrt(sum(abs2, q))
                D = G.wigner_D(3, q[1] / n, q[2] / n, q[3] / n, q[4] / n)
                sum(real, D) + sum(imag, D .* (1:7))
            end,
            [0.3, -0.2, 0.7, 0.4],
        )
    end
    @testset "guarded norms" begin
        check_gradients(
            c -> sum(abs2, G.rescale_to_norm((c[1], c[2], c[3]), 0.7) .* (1.0, 2.0, 3.0)),
            [0.3, -0.4, 0.2],
        )
        # At zero spin the norm has a finite (zero) gradient on every backend.
        for (name, backend) in BACKENDS
            @testset "$name zero spin" begin
                g = DifferentiationInterface.gradient(
                    c -> G.guarded_sqrt(sum(abs2, c)),
                    backend,
                    zeros(3),
                )
                @test g == zeros(3)
            end
        end
    end
end

@testitem "Surrogate dynamics and waveform AD" tags = [:integration, :ad, :slow] setup = [
    Setup_acceptance_ad,
] begin
    for model in (:NRSur7dq4, :NRSur7dq4v2)
        @testset "$model" begin
            sur = G.load_surrogate(model)
            a2 = (0.3, 0.2, 0.4)
            b2 = (-0.1, 0.5, -0.3)

            @testset "coorbital modes" begin
                nt = length(sur.coorbital.t)
                s = range(0, 1; length = nt)
                base = [0.3 .* cos.(3 .* s) 0.2 .* sin.(2 .* s) 0.4 .* ones(nt)]
                check_gradients(
                    p -> begin
                        h = G.coorbital_modes(
                            sur.coorbital,
                            p[1],
                            p[2] .* base,
                            p[3] .* base;
                            ell_max = 3,
                        )
                        sum(abs2, h) + sum(real, h[:, 5])
                    end,
                    [2.2, 1.0, 0.7],
                )
            end

            @testset "dynamics, t_ref = $t_ref" for t_ref in (nothing, -100.0)
                check_gradients(
                    p -> begin
                        out = G.dynamics(
                            sur.dynamics,
                            p[1],
                            (p[2], p[3], p[4]),
                            (p[5], 0.5, -0.3);
                            t_ref,
                        )
                        sum(out.quat[end, :] .* (1, 2, 3, 4)) +
                            out.orbphase[end] +
                            sum(out.chiA[end, :] .* (1, -1, 2)) +
                            sum(out.chiB[end, :])
                    end,
                    [2.0, 0.3, 0.2, 0.4, -0.1],
                )
            end

            @testset "inertial modes and strain, fixed t_ref" begin
                objective(p) = begin
                    out = G.inertial_modes(
                        sur,
                        p[1],
                        (p[2], p[3], p[4]),
                        (p[5], p[6], p[7]);
                        ell_max = 3,
                        t_ref = -100.0,
                        times = range(-1000.0, 90.0; length = 40),
                    )
                    h = G.mode_sum(out.modes, 3, p[8], p[9])
                    sum(real, h) + 2 * sum(imag, h)
                end
                x = [2.2, a2..., b2..., 0.7, 0.3]
                check_gradients(objective, x)

                # The spin norm has a kink at zero, so check finiteness without finite differences.
                z = (0.0, 0.0, 0.0)
                @testset "$name zero spin ($a, $b)" for (name, backend) in BACKENDS, (
                        a,
                        b,
                    ) in ((z, z), (z, b2), (a2, z))
                    g = DifferentiationInterface.gradient(
                        objective,
                        backend,
                        [2.2, a..., b..., 0.7, 0.3],
                    )
                    @test all(isfinite, g)
                end
            end

            @testset "SI strain with reference_frequency and dt" begin
                gen = G.PrecessingGenerator(sur; ell_max = 3, reference_frequency = 25.0)
                check_gradients(
                    p -> begin
                        params = (
                            total_mass = p[1],
                            luminosity_distance = 400.0,
                            mass_ratio = p[2],
                            a_1 = p[3],
                            tilt_1 = p[4],
                            phi_12 = p[5],
                            a_2 = p[6],
                            tilt_2 = 2.0,
                            phi_jl = 1.1,
                            theta_jn = p[7],
                            phase = p[8],
                        )
                        out = G.AbstractWaveforms.hphc(params, gen; dt = 1 / 1024)
                        n = length(out[Var = At(:plus)])
                        acc = zero(eltype(out[Var = At(:plus)]))
                        for k in 1:n
                            acc += out[Var = At(:plus)][k] * (1 + (k - 1) / (n - 1)) +
                                2 * out[Var = At(:cross)][k]
                        end
                        1.0e21 * acc
                    end,
                    [60.0, 0.45, 0.5, 0.9, 0.7, 0.6, 0.7, 0.3];
                    rtol = 1.0e-5,
                    atol = 1.0e-5,
                )
            end
        end
    end
end
