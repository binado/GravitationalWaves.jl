# fatou-ignore-file unused-import: imports serve @testitem scopes via the Setup snippet
using TestItems

@testsnippet Setup_acceptance_ad begin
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
    weights = [1.0, -2.0, 0.5]
    points = [-0.1, 0.31, 4.6]
    @testset "spline, real data" begin
        check_gradients(u -> sum(weights .* G.spline_columns(points, t, [u 2u])), u0)
    end
    @testset "spline, complex data" begin
        check_gradients(
            u -> sum(
                abs2,
                weights .* G.spline_columns(points, t, complex.([u 2u], [2u u])),
            ),
            u0,
        )
    end
    @testset "spline, evaluation points" begin
        data = complex.([u0 2u0], [2u0 u0])
        check_gradients(x -> sum(abs2, weights .* G.spline_columns(x, t, data)), points)
    end
    @testset "spline root" begin
        increasing = @. t + 0.1t^2
        check_gradients(x -> G.spline_root(t, x[1:8], x[9])^2, [increasing; 2.7])
    end
    @testset "mode rotation" begin
        # Modes up to ell = 3, at the unit rotor of four numbers.
        h = [complex(sin(k), cos(2k)) for _ in 1:1, k in 1:12]
        check_gradients(
            q -> begin
                D = G.rotate_modes(h, reshape(q ./ sqrt(sum(abs2, q)), 1, 4), 3)
                sum(real, D) + sum(imag, D .* (1:12)')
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
            sur = G.PrecessingSurrogate(model)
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
                            ℓmax = 3,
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
                        ℓmax = 3,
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

            @testset "SI strain with fref and dt" begin
                gen = G.PrecessingGenerator(sur; ℓmax = 3, fref = 25.0)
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
                        out = G.AbstractWaveforms.hphc(params, gen; dt = 1 / 1024).h
                        n = size(out, 1)
                        acc = zero(eltype(out))
                        for k in 1:n
                            acc += out[k, 1] * (1 + (k - 1) / (n - 1)) + 2 * out[k, 2]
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
