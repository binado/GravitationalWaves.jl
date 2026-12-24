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
            @test SurrogateWaveforms.ell_max(sur) == (model === :NRSur7dq4 ? 4 : 5)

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
                    ell_max = ref["case$(i)_ell_max"],
                    f_ref = ref["case$(i)_f_ref"],
                    f_low = ref["case$(i)_f_low"],
                    dt = isnan(dt) ? nothing : dt,
                    times = times,
                    init_orbphase = ref["case$(i)_orbphase0"],
                    init_quat = ref["case$(i)_quat0"],
                )
                expected = permutedims(ref["case$(i)_modes"])
                @test size(out.modes) == size(expected)
                @test maximum(abs, out.t - ref["case$(i)_t"]) < 1.0e-9
                # gwsurrogate's C++ spline mis-evaluates isolated points in the last interval of
                # the model grid; this package evaluates them correctly, so compare elsewhere.
                keep = out.t .<= sur.coorbital.t[end - 1]
                @test count(keep) >= length(keep) - 2
                @test maximum(abs, out.modes[keep, :] - expected[keep, :]) <
                    1.0e-11 * maximum(abs, expected)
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
                gen = SurrogateWaveforms.PrecessingGenerator(
                    sur;
                    reference_frequency = ref["mks_f_ref"],
                )
                out = AbstractWaveforms.hphc(params, gen; dt = ref["mks_dt"])
                grid = times(out)[2:(end - 1)]
                explicit = AbstractWaveforms.hphc(grid, params, gen)
                sampled = AbstractWaveforms.hphc(collect(grid), params, gen)
                @test explicit isa TimeSeries
                @test explicit ≈ parent(out)[2:(end - 1), :]
                @test sampled ≈ explicit
                @test times(sampled) == grid
                @test channels(sampled) == (:plus, :cross)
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
                    @test dest == parent(sampled)
                    target = TimeSeries(fill(NaN, length(grid), 2), grid, (:plus, :cross))
                    @test AbstractWaveforms.hphc!(target, params, gen) === target
                    @test parent(target) == explicit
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
                        times(out);
                        rtol = 0,
                        atol = 8eps(maximum(abs, modes_si.t)),
                    ),
                )
                @test modes_si.mode_indices ==
                    Tuple((l, m) for l in 2:gen.ell_max for m in (-l):l)
                test_modes_td_contract(
                    gen;
                    params,
                    source = CBCParameters(params),
                    other = SurrogateWaveforms.PrecessingGenerator(
                        sur;
                        reference_frequency = 30.0,
                    ),
                    dt = ref["mks_dt"],
                )
                @test SurrogateWaveforms.AbstractWaveforms.approximant(gen) == String(model)
                @test SurrogateWaveforms.AbstractWaveforms.spin_support(gen) == :precessing
                @test SurrogateWaveforms.AbstractWaveforms.is_differentiable(gen)
                @test domain(gen) == TimeDomain
                @test !supports_tides(gen)
                @test reference_frequency(gen) == gen.reference_frequency
                @test minimum_frequency(gen) == gen.minimum_frequency
                @test maximum_frequency(gen) === nothing

                h = out[Var = At(:plus)] .- im .* out[Var = At(:cross)]
                expected = ref["mks_h"]
                @test length(h) == length(expected)
                keep = collect(times(out)) .<=
                    sur.coorbital.t[end - 1] *
                        SurrogateWaveforms.MSUN_IN_SECONDS *
                        ref["mks_M"]
                @test maximum(abs, collect(times(out)) - ref["mks_t"]) < 1.0e-12
                @test maximum(abs, h[keep] - expected[keep]) <
                    1.0e-11 * maximum(abs, expected)
            end

            @testset "dt grid equals the explicit grid" begin
                a = (0.3, 0.2, 0.4)
                b = (-0.1, 0.5, -0.3)
                by_dt = SurrogateWaveforms.inertial_modes(
                    sur,
                    2.0,
                    a,
                    b;
                    ell_max = 2,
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
                    ell_max = 2,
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
                    ell_max = 1,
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
                    reference_frequency = 10.0,
                    minimum_frequency = 20.0,
                )
            end

            @testset "ForwardDiff strain gradients" begin
                fdm = central_fdm(5, 1)
                gen = SurrogateWaveforms.PrecessingGenerator(
                    sur;
                    ell_max = 3,
                    reference_frequency = 25.0,
                )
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
                        sum(
                            out[Var = At(:plus)] .* range(1, 2; length = 40) .+
                                2 .* out[Var = At(:cross)],
                        )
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
