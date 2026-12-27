using TestItems

@testsnippet Setup_waveforms begin
    using FiniteDifferences
    using ForwardDiff
    using JET
    using LinearAlgebra
    using NPZ
    using AbstractWaveforms
    using AbstractWaveformsTests
end

@testitem "data_path" setup = [Common] begin
    @test_throws ArgumentError SurrogateWaveforms.data_path(:NotAModel)
    mktempdir() do dir
        withenv("GWSURROGATES_DATA_DIR" => dir) do
            @test_throws ErrorException SurrogateWaveforms.data_path(:NRSur7dq4)
            touch(joinpath(dir, "NRSur7dq4.h5"))
            @test SurrogateWaveforms.data_path(:NRSur7dq4) == joinpath(dir, "NRSur7dq4.h5")
        end
    end
end

@testitem "precessing waveform" tags = [:reference] setup = [
    Common,
    CartesianReference,
    DetectorMismatch,
    Setup_waveforms,
] begin
    ci = get(ENV, "CI", "false") == "true"
    for (model, params) in pairs(MODEL_PARAMS)
        fixture = joinpath(FIXTURE_DIR, "$(model)_waveforms.npz")
        if !isfile(fixture)
            msg = "waveform reference fixture $fixture not found; generate it with python/generate_surrogates.py"
            ci ? error(msg) : @warn msg
            continue
        end
        @testset "$model" begin
            ref = npzread(fixture)
            sur = SurrogateWaveforms.PrecessingSurrogate(model)
            @test SurrogateWaveforms.ℓmax(sur) == (model === :NRSur7dq4 ? 4 : 5)

            @testset "spin-weighted harmonics" begin
                for (i, (th, ph)) in enumerate(zip(ref["sylm_thetas"], ref["sylm_phis"]))
                    j = 0
                    for l in 2:5, m in (-l):l
                        j += 1
                        @test SurrogateWaveforms.sylm_m2(l, m, th, ph) ≈
                            ref["sylm"][i, j] atol = 1.0e-14
                    end
                end
            end

            @testset "modes, case $i" for i in 0:(ref["n_cases"] - 1)
                dt = ref["case$(i)_dt"]
                times = get(ref, "case$(i)_times", nothing)
                out = SurrogateWaveforms.inertial_modes(
                    sur,
                    ref["case$(i)_q"],
                    ref["case$(i)_chiA0"],
                    ref["case$(i)_chiB0"];
                    ℓmax = ref["case$(i)_ell_max"],
                    f_ref = ref["case$(i)_f_ref"],
                    f_low = ref["case$(i)_f_low"],
                    dt = isnan(dt) ? nothing : dt,
                    times = times,
                    init_orbphase = ref["case$(i)_orbphase0"],
                    init_quat = ref["case$(i)_quat0"],
                )
                expected = permutedims(ref["case$(i)_modes"])
                @test size(out.modes) == size(expected)
                # Grids that start at `f_low` follow the reference time, which differs slightly from
                # upstream's linear interpolation.
                low = !iszero(ref["case$(i)_f_low"])
                @test maximum(abs, out.t - ref["case$(i)_t"]) < (low ? 0.1 : 1.0e-9)
                # gwsurrogate's C++ spline mis-evaluates isolated points in the last interval of
                # the model grid; this package evaluates them correctly, so compare elsewhere.
                keep = out.t .<= sur.coorbital.t[end - 1]
                @test count(keep) >= length(keep) - 2
                test_mode_mismatch(
                    (out.t[keep], out.modes[keep, :]),
                    (ref["case$(i)_t"][keep], expected[keep, :]),
                    ref["case$(i)_ell_max"],
                )
            end

            @testset "reference time" begin
                dyn = sur.dynamics
                a, b = (0.3, 0.2, 0.4), (-0.1, 0.5, -0.3)
                t_ref(omega) = SurrogateWaveforms.t_ref_from_omega(dyn, omega, 2.0, a, b)
                y = SurrogateWaveforms.initial_state(2.0, a, b, 0.0, (1.0, 0.0, 0.0, 0.0))
                powers = zeros(SurrogateWaveforms.n_fit_powers(dyn.settings))
                node = 120
                omega = SurrogateWaveforms.node_omega(dyn, node - 1, 2.0, y, powers)
                @test t_ref(omega) ≈ dyn.t[node]
                # The derivative is continuous where the time crosses a node.
                left, right = ForwardDiff.derivative.(
                    t_ref,
                    omega .* (1 - 1.0e-7, 1 + 1.0e-7),
                )
                @test left ≈ right rtol = 1.0e-5
                @test_throws ArgumentError t_ref(0.21)
                @test_throws ArgumentError t_ref(1.0e-3)
            end

            @testset "dynamics from t_ref = $t_ref" for t_ref in (
                    sur.dynamics.t[1],
                    sur.dynamics.t[2],
                    -100.0,
                    sur.dynamics.t[end - 1],
                    sur.dynamics.t[end],
                )
                a, b = (0.3, 0.2, 0.4), (-0.1, 0.5, -0.3)
                out = SurrogateWaveforms.dynamics(sur.dynamics, 2.0, a, b; t_ref)
                @test all(isfinite, out.orbphase)
                @test sum(abs2, out.chiA; dims = 2) ≈ fill(sum(abs2, a), length(out.t))
                @test sum(abs2, out.chiB; dims = 2) ≈ fill(sum(abs2, b), length(out.t))
                # The evolution does not depend on where it starts: restart near the merger. The
                # nodes are too coarse to integrate from the ringdown back through the merger.
                t_ref > 0 && continue
                k = searchsortedfirst(out.t, -50.0)
                again = SurrogateWaveforms.dynamics(
                    sur.dynamics,
                    2.0,
                    SurrogateWaveforms.rotate_spin(out.chiA[k, :], out.orbphase[k]),
                    SurrogateWaveforms.rotate_spin(out.chiB[k, :], out.orbphase[k]);
                    init_quat = out.quat[k, :],
                    init_orbphase = out.orbphase[k],
                    t_ref = out.t[k],
                )
                inspiral = out.t .< 0
                @test again.orbphase[inspiral] ≈
                    out.orbphase[inspiral] rtol = 0 atol = 5.0e-2
                @test again.chiA[inspiral, :] ≈ out.chiA[inspiral, :] rtol = 1.0e-2
            end

            @testset "zero spins stay zero" begin
                z = (0.0, 0.0, 0.0)
                out = SurrogateWaveforms.dynamics(sur.dynamics, 2.0, z, z; t_ref = -100.0)
                @test iszero(out.chiA) && iszero(out.chiB)
            end

            @testset "SI strain end to end" begin
                cartesian = (
                    total_mass = ref["mks_M"],
                    luminosity_distance = ref["mks_dist_mpc"],
                    mass_ratio = ref["mks_q"],
                    spin_1 = ref["mks_chiA"],
                    spin_2 = ref["mks_chiB"],
                    inclination = ref["mks_inclination"],
                    phi_ref = ref["mks_phi_ref"],
                )
                params = bilby_parameters(cartesian, ref["mks_f_ref"])
                gen = SurrogateWaveforms.PrecessingGenerator(sur; fref = ref["mks_f_ref"])
                out = AbstractWaveforms.hphc(params, gen; dt = ref["mks_dt"])
                grid = out.t[2:(end - 1)]
                explicit = AbstractWaveforms.hphc(grid, params, gen)
                sampled = AbstractWaveforms.hphc(collect(grid), params, gen)
                @test explicit isa Matrix{Float64}
                @test explicit ≈ out.h[2:(end - 1), :]
                @test sampled ≈ explicit
                irregular = collect(grid)[[1, 3, 8, 9]]
                @test AbstractWaveforms.polarizations(irregular, params, gen) ≈
                    explicit[[1, 3, 8, 9], :]
                @testset "mutating fallback" begin
                    # Higher-mode generators have no native in-place kernel.
                    fallback = which(
                        AbstractWaveforms.polarizations!,
                        Tuple{
                            AbstractMatrix,
                            AbstractVector{<:Real},
                            Any,
                            AbstractWaveforms.AbstractWaveformGenerator,
                        },
                    )
                    @test which(
                        AbstractWaveforms.polarizations!,
                        Tuple{Matrix{Float64}, typeof(grid), typeof(params), typeof(gen)},
                    ) ===
                        fallback
                    dest = fill(NaN, length(grid), 2)
                    @test AbstractWaveforms.hphc!(dest, grid, params, gen) === dest
                    @test dest == explicit
                    sparse = fill(NaN, length(irregular), 2)
                    @test AbstractWaveforms.polarizations!(
                        sparse,
                        irregular,
                        params,
                        gen,
                    ) ===
                        sparse
                    @test sparse == AbstractWaveforms.polarizations(irregular, params, gen)
                    fill!(dest, NaN)
                    @test AbstractWaveforms.hphc!(dest, collect(grid), params, gen) === dest
                    @test dest == sampled
                    @test_throws DimensionMismatch AbstractWaveforms.hphc!(
                        zeros(length(grid), 1),
                        grid,
                        params,
                        gen,
                    )
                    @test_throws DimensionMismatch AbstractWaveforms.hphc!(
                        zeros(length(grid) - 1, 2),
                        grid,
                        params,
                        gen,
                    )
                end
                modes_si = SurrogateWaveforms.spherical_modes(
                    params,
                    gen;
                    dt = ref["mks_dt"],
                )
                @test all(
                    isapprox.(
                        modes_si.t,
                        out.t;
                        rtol = 0,
                        atol = 8eps(maximum(abs, modes_si.t)),
                    ),
                )
                @test modes_si.mode_indices ==
                    Tuple((l, m) for l in 2:gen.ℓmax for m in (-l):l)
                test_modes_td_contract(
                    gen;
                    params,
                    source = CBCParameters(params),
                    other = SurrogateWaveforms.PrecessingGenerator(sur; fref = 30.0),
                    dt = ref["mks_dt"],
                )
                @test SurrogateWaveforms.AbstractWaveforms.approximant(gen) == String(model)
                @test SurrogateWaveforms.AbstractWaveforms.spin_support(gen) == :precessing
                @test SurrogateWaveforms.AbstractWaveforms.isdifferentiable(gen)
                @test domain(gen) == TimeDomain
                @test !supports_tides(gen)
                @test fref(gen) == gen.fref
                @test fmin(gen) == gen.fmin
                @test fmax(gen) === nothing

                h = out.h[:, 1] .- im .* out.h[:, 2]
                expected = ref["mks_h"]
                @test length(h) == length(expected)
                keep = collect(out.t) .<=
                    sur.coorbital.t[end - 1] *
                        SurrogateWaveforms.MSUN_IN_SECONDS *
                        ref["mks_M"]
                @test maximum(abs, collect(out.t) - ref["mks_t"]) < 1.0e-12
                polarizations = map(x -> [real.(x[keep]) -imag.(x[keep])], (h, expected))
                test_mismatch(polarizations..., ref["mks_dt"])
            end

            @testset "dt grid equals the explicit grid" begin
                a = (0.3, 0.2, 0.4)
                b = (-0.1, 0.5, -0.3)
                by_dt = SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    b;
                    ℓmax = 2,
                    t_ref = -100.0,
                    dt = 7.0,
                )
                t0 = sur.coorbital.t[1]
                @test by_dt.t[1] == t0
                @test all(diff(by_dt.t) .≈ 7.0)
                @test by_dt.t[end] < sur.coorbital.t[end]
                @test by_dt.t[end] + 7.0 >= sur.coorbital.t[end]
                by_times = SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    b;
                    ℓmax = 2,
                    t_ref = -100.0,
                    times = by_dt.t,
                )
                @test by_times.modes == by_dt.modes
            end

            @testset "argument checks" begin
                a = (0.3, 0.2, 0.4)
                @test_throws ArgumentError SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    a;
                    ℓmax = 1,
                )
                @test_throws ArgumentError SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    a;
                    dt = 1.0,
                    times = [0.0],
                )
                @test_throws ArgumentError SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    a;
                    t_ref = -100.0,
                    f_ref = 0.01,
                )
                @test_throws ArgumentError SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    a;
                    times = [-6000.0, 0.0],
                )
                @test_throws ArgumentError SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    a;
                    times = [-100.0, 200.0],
                )
                @test_throws ArgumentError SurrogateWaveforms.PrecessingGenerator(
                    sur;
                    fref = 10.0,
                    fmin = 20.0,
                )
            end

            @testset "ForwardDiff strain gradients" begin
                fdm = central_fdm(5, 1)
                gen = SurrogateWaveforms.PrecessingGenerator(sur; ℓmax = 3, fref = 25.0)
                function objective(p)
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
                    out = AbstractWaveforms.hphc(
                        range(-0.4, 0.01; length = 40),
                        params,
                        gen,
                    )
                    return 1.0e21 *
                        sum(out[:, 1] .* range(1, 2; length = 40) .+ 2 .* out[:, 2])
                end
                p0 = [60.0, 0.45, 0.5, 0.9, 0.7, 0.6, 0.7, 0.3]
                g = ForwardDiff.gradient(objective, p0)
                @test all(isfinite, g)
                @test g ≈ grad(fdm, objective, p0)[1] rtol = 1.0e-5 atol = 1.0e-5

                p0[3] = 0.0
                @test all(isfinite, ForwardDiff.gradient(objective, p0))
            end

            if JET.JET_AVAILABLE
                @testset "JET optimisation" begin
                    a = (0.3, 0.2, 0.4)
                    JET.@test_opt target_modules = (
                        SurrogateWaveforms,
                    ) SurrogateWaveforms.inertial_modes(sur, 2.0, a, a)
                    JET.@test_opt target_modules = (
                        SurrogateWaveforms,
                    ) SurrogateWaveforms.inertial_modes(
                        sur,
                        2.0,
                        a,
                        a;
                        f_ref = 0.015,
                        dt = 2.0,
                    )
                end
            end
        end
    end
end

@testitem "natural splines" begin
    using SurrogateWaveforms: spline_columns, spline_root

    t = [0.0, 0.3, 0.9, 1.4, 2.2, 3.0]
    line = @. 2t - 1
    # A line is its own natural spline, also beyond the knots.
    @test spline_columns([-0.5, 1.1, 3.4], t, [line im * line]) ≈
        [-2.0 -2.0im; 1.2 1.2im; 5.8 5.8im]
    @test spline_columns(t, t, [sin.(t) cos.(t)]) ≈ [sin.(t) cos.(t)]

    increasing = @. t + 0.1t^2
    root = spline_root(t, increasing, 1.5)
    @test only(spline_columns([root], t, reshape(increasing, :, 1))) ≈ 1.5
    @test_throws ArgumentError spline_root(t, increasing, 10.0)
    @test_throws ArgumentError spline_root(t, increasing, -1.0)
end
