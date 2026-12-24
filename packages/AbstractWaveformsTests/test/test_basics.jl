using TestItems

@testitem "Aqua" setup = [Common] begin
    Aqua.test_all(AbstractWaveformsTests)
end

@testitem "contract on dummy generators" setup = [Common] begin
    p = (; theta_jn = 0.4)
    test_generator_contract(
        DummyQuadrupole();
        params = p,
        source = Source(p),
        other = DummyQuadrupole(40.0),
        f = 0:0.5:100,
    )
    p32 = (; theta_jn = 0.4f0)
    test_generator_contract(
        DummyQuadrupole();
        params = p32,
        source = Source(p32),
        other = DummyQuadrupole(40.0),
        f = 0.0f0:0.5f0:100.0f0,
    )
    masses = (mass_1 = 30.0, mass_2 = 30.0)
    for (g, other) in ((Dummy(nothing), Dummy(60.0)), (Dummy(60.0), Dummy(nothing)))
        test_generator_contract(
            g;
            params = masses,
            source = Source(masses),
            other,
            f = 0:0.5:100,
        )
    end
end

@testitem "Fourier-transformed contract" setup = [Common] begin
    test_fourier_transformed_contract(
        FourierTransformed(Shifted(0.0, 0.0));
        params = (;),
        source = Source((;)),
        other = FourierTransformed(Shifted(0.1, 0.0)),
        grid = -1.0:0.001:1.0,
    )
end

@testitem "cases" setup = [Common] begin
    cases = default_cases()
    @test haskey(cases, "bbh_precessing")
    @test_throws ArgumentError fd_parameters(cases["bbh_precessing"])
    ids(g) = first.(applicable_cases(g))
    @test !("bbh_precessing" in ids(Shifted(0.0, 0.0)))
    @test "bbh_aligned" in ids(Shifted(0.0, 0.0))
    @test first.(applicable_cases(
        Shifted(0.0, 0.0);
        ids = ("bbh_unequal", "bbh_precessing", "bbh_aligned"),
    )) ==
        ["bbh_aligned", "bbh_unequal"]
    @test_throws ArgumentError applicable_cases(Shifted(0.0, 0.0); ids = ("nonexistent",))
    p = cases["bbh_unequal"]
    x, scales = scaled_coordinates(p)
    @test fd_adapter(p, scales)(x).mass_1 ≈ p.mass_1_msun
    @test fd_adapter(p, scales)(x).luminosity_distance ≈ p.distance_mpc
    antialigned = cases["bbh_antialigned"]
    y, antialigned_scales = scaled_coordinates(antialigned)
    signed = fd_adapter(antialigned, antialigned_scales)(y)
    @test signed.chi_1 == fd_parameters(antialigned).chi_1 == -0.5
    @test signed.chi_2 == fd_parameters(antialigned).chi_2 == 0.3
    @test isempty(intersect(keys(signed), (:a_1, :a_2, :tilt_1, :tilt_2)))
    @test isempty(intersect(
        keys(fd_parameters(antialigned)),
        (:a_1, :a_2, :tilt_1, :tilt_2),
    ))
    @test_throws ErrorException load_cases(joinpath((@__DIR__), "runtests.jl"))
end

@testitem "mismatch" setup = [Common] begin
    W = flat_whitening(F; fmin = 20.0)
    h(τ, ϕ) = hcat([shifted(f, τ, ϕ) for f in F], [0.5 * shifted(f, τ, ϕ) for f in F])
    a = h(0.0, 0.0)
    @test mismatch(a, a, W, F; maximize = :none) < 1.0e-12
    @test mismatch(a, 3 .* a, W, F; maximize = :none) < 1.0e-12
    @test mismatch(a, h(0.0, 0.7), W, F; maximize = :none) > 0.1
    @test mismatch(a, h(0.0, 0.7), W, F; maximize = :phase) < 1.0e-12
    @test mismatch(a, h(0.003, 0.0), W, F; maximize = :phase) > 1.0e-2
    @test mismatch(a, h(0.003, 0.7), W, F; maximize = :time_phase) < 1.0e-9
    @test mismatch(a, h(-0.0123, -2.0), W, F; maximize = :time_phase) < 1.0e-9
    # A different shape is not absorbed by any shift.
    other = hcat(
        [exp(-((f - 150.0) / 30.0)^2 / 2) + 0im for f in F],
        zeros(ComplexF64, length(F)),
    )
    @test mismatch(a, other, W, F) > 1.0e-2
    @test_throws DimensionMismatch mismatch(a, a[1:(end - 1), :], W, F)
    @test_throws ArgumentError mismatch(a, a, W, F; maximize = :nonsense)
    @test_throws DomainError mismatch(a, zero(a), W, F)
    series = FrequencySeries(
        a;
        start_time = 0.0,
        frequencies = F,
        channels = (:plus, :cross),
    )
    @test mismatch(series, series, W) < 1.0e-12
    @test_throws ArgumentError mismatch(
        series[2:end, :],
        series[1:(end - 1), :],
        W[2:end, :],
    )
    @test all(isone, flat_whitening(1.0:3.0; nsamples = 8))
end

@testitem "detector whitening" setup = [Common] begin
    using GWNoise

    h(τ, ϕ) = hcat([shifted(f, τ, ϕ) for f in F], [0.5 * shifted(f, τ, ϕ) for f in F])
    a = h(0.0, 0.0)
    Wflat = flat_whitening(F; fmin = 20.0)
    for (detector, curve_name) in ((:L1, :AplusDesign), (:S1, :ET_COBA_15km))
        W = detector_whitening(F, detector)
        curve = InterpolatedPSD(curve_name; interpolation = :loglog)
        @test size(W) == (length(F), 2)
        @test all(iszero, W[firstindex(W, 1), :]) && all(iszero, W[lastindex(W, 1), :])
        for f in (20.0, 100.0, 300.0)
            i = argmin(abs.(collect(F) .- f))
            @test W[i, 1] ≈ inv(sqrt(curve(F[i])))
            @test W[i, 1] == W[i, 2]
        end
        @test detector_whitening(F, curve) == W
        @test size(detector_whitening(F, detector; nchannels = 1)) == (length(F), 1)
        Wband = detector_whitening(F, detector; fmin = 50.0, fmax = 200.0)
        i20 = argmin(abs.(collect(F) .- 20.0))
        i100 = argmin(abs.(collect(F) .- 100.0))
        @test all(iszero, Wband[i20, :]) && all(!iszero, Wband[i100, :])
        @test mismatch(a, a, W, F; maximize = :none) < 1.0e-12
        @test mismatch(a, h(0.003, 0.7), W, F; maximize = :time_phase) < 1.0e-9
        # An error where the PSD is large is down-weighted relative to flat whitening.
        b = copy(a)
        b[F .< 30.0, :] .*= 1.5
        @test mismatch(a, b, W, F; maximize = :none) <
            mismatch(a, b, Wflat, F; maximize = :none) / 2
    end
    # A flat curve covering DC isolates the band mask and the zeroed end bins.
    flat = InterpolatedPSD([0, 64], [4, 4])
    grid = 0.0:1.0:64.0
    @test detector_whitening(grid, flat; nchannels = 1) ==
        reshape([0 < x < 64 ? 0.5 : 0.0 for x in grid], :, 1)
    @test detector_whitening(grid, flat; nchannels = 1, fmin = 10.0, fmax = 30.0) ==
        reshape([10 <= x <= 30 ? 0.5 : 0.0 for x in grid], :, 1)
    # Bins past the table are inactive rather than an error.
    @test detector_whitening(0.0:1.0:80.0, flat; nchannels = 1) ==
        reshape([0 < x <= 64 ? 0.5 : 0.0 for x in 0.0:1.0:80.0], :, 1)
    @test_throws ArgumentError detector_whitening(1.0:1.0:1.0, flat)
    @test_throws ArgumentError detector_whitening(-1.0:1.0:64.0, flat)
    @test_throws ArgumentError detector_whitening(F, :H1)
    @test_throws ArgumentError detector_whitening(F, :L1; fmin = 200.0, fmax = 100.0)
    @test_throws ArgumentError detector_whitening(F, :L1; fmin = 1.0e5, fmax = 2.0e5)
    test_reference(
        Shifted(0.001, 0.0),
        Shifted(0.0, 0.0),
        [("shift", (;))];
        grid = F,
        parameters = identity,
        whitening = f -> detector_whitening(f, :S1),
        max_mismatch = 1.0e-9,
    )
end

@testitem "test_reference" setup = [Common] begin
    case = [("shift", (;))]
    test_reference(
        Shifted(0.002, 0.3),
        Shifted(0.0, 0.0),
        case;
        grid = F,
        parameters = identity,
        max_mismatch = 1.0e-9,
    )
    test_reference(
        Shifted(0.0, 0.0),
        Shifted(0.0, 0.0),
        case;
        grid = F,
        parameters = identity,
        max_mismatch = 1.0e-12,
        rtol = 1.0e-12,
        exact_support = true,
    )
    @test_throws ArgumentError test_reference(
        Shifted(0.0, 0.0),
        Shifted(0.0, 0.0),
        [];
        grid = F,
        max_mismatch = 1.0,
    )
    # Extension point: a user-supplied whitening function receives the frequency grid.
    test_reference(
        Shifted(0.001, 0.0),
        Shifted(0.0, 0.0),
        case;
        grid = F,
        parameters = identity,
        whitening = f -> flat_whitening(f; fmin = 50.0, fmax = 200.0),
        max_mismatch = 1.0e-9,
    )
    # Time domain: the same pulse shifted by whole samples agrees after the physical rfft.
    t = range(-0.5, 0.5; step = 1 / 2048)
    test_reference(
        Pulse(10 / 2048, 0.02),
        Pulse(0.0, 0.02),
        case;
        grid = t,
        parameters = identity,
        max_mismatch = 1.0e-8,
    )
    @testset "different pulses are told apart" begin
        evaluate = AbstractWaveformsTests.evaluate_polarizations
        wide, f = evaluate(Pulse(0.0, 0.03), (;), t, identity)
        narrow, _ = evaluate(Pulse(0.0, 0.02), (;), t, identity)
        @test mismatch(wide, narrow, flat_whitening(f), f) > 1.0e-3
    end
end

@testitem "gradients" setup = [Common] begin
    backends = (AutoForwardDiff(),)
    x = [1.3, 0.4, 1.0, 0.2, 0.5]
    objective(z) = z[1]^2 * sin(z[2]) / z[3] + z[4] * z[5]^2
    test_gradients(objective, x; backends, rtol = 1.0e-8)
    test_gradients(objective, x; backends, rtol = 1.0e-8, reuse_index = 3)

    # The last three coordinates are distance (scaled to one), inclination and phase.
    fgrid = 0.0:1.0:200.0
    strain(z) = reshape(
        [
            (z[1] / z[3]) *
                (1 + 0.3 * z[4]) *
                exp(-((f - 100) / 30)^2 / 2) *
                cis(z[2] * f / 100 + z[5])
            for f in fgrid
        ],
        :,
        1,
    )
    W = flat_whitening(fgrid; nchannels = 1, fmin = 20.0)
    y = [2.0, 0.1, 1.0, 0.4, 0.3]
    test_snr_gradients(strain, W, step(fgrid), y; backends, rtol = 1.0e-8)
    test_phase_gradients(strain, y; backends, rtol = 1.0e-8)
end

@testitem "waveform Jacobian" setup = [Common] begin
    struct Parametrized <: AbstractWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.approximant(::Parametrized) = "Parametrized"
    AbstractWaveforms.fref(::Parametrized) = 50.0
    AbstractWaveforms.fmin(::Parametrized) = 20.0
    AbstractWaveforms.fmax(::Parametrized) = nothing
    function AbstractWaveforms.polarizations(
        f::AbstractRange{<:Real},
        p::NamedTuple,
        g::Parametrized,
    )
        v = p.amplitude .* cis.(p.slope .* f)
        h = ifelse.(f .>= fmin(g), v, zero(eltype(v)))
        return hcat(h, 0.5 .* h)
    end
    AbstractWaveforms.waveform_parameters(::Parametrized, p::NamedTuple) = p
    grid = 0.0:2.0:200.0
    test_waveform_jacobian(
        Parametrized(),
        [1.5, 0.02],
        z -> (; amplitude = z[1], slope = z[2]);
        grid,
        backends = (AutoForwardDiff(),),
        rtol = 1.0e-8,
    )
end

@testitem "capability fixtures and waveform AD" setup = [Common] begin
    using ADTypes: AbstractADType
    using DifferentiationInterface

    struct MockWaveform{D} <: AbstractWaveformGenerator{D}
        support::Symbol
        tides::Bool
    end
    AbstractWaveforms.spin_support(g::MockWaveform) = g.support
    AbstractWaveforms.supports_tides(g::MockWaveform) = g.tides
    function AbstractWaveforms.polarizations(
        grid::AbstractVector{<:Real},
        p::NamedTuple,
        g::MockWaveform,
    )
        amp = (p.mass_1 + 0.3p.mass_2) / p.luminosity_distance
        amp *= 1 + 0.1get(p, :a_1, 0) + 0.2get(p, :a_2, 0)
        amp *= 1 + 0.1get(p, :chi_1, 0) + 0.2get(p, :chi_2, 0)
        amp *= 1 + 0.0001get(p, :lambda_1, 0) + 0.0002get(p, :lambda_2, 0)
        phase = p.phase +
            0.1p.theta_jn +
            0.1get(p, :tilt_1, 0) +
            0.2get(p, :tilt_2, 0) +
            0.1get(p, :phi_12, 0) +
            0.1get(p, :phi_jl, 0)
        h = [amp * (1 + 0.001t) * cis(phase + 0.01t) for t in grid]
        return hcat(h, 0.5 .* h)
    end

    AbstractWaveforms.waveform_parameters(::MockWaveform, p::NamedTuple) = p

    # Divergent finite gradients expose accidental pairwise comparisons. The captured
    # inputs also prove overrides are applied before coordinates are built.
    struct ProbeBackend <: AbstractADType
        offset::Float64
        seen::Vector{Any}
    end
    DifferentiationInterface.prepare_gradient(f, b::ProbeBackend, x) = nothing
    function DifferentiationInterface.value_and_gradient(f, ::Nothing, b::ProbeBackend, x)
        grad = ForwardDiff.gradient(f, x)
        push!(b.seen, (f.f.adapter, copy(x), copy(grad)))
        return f(x), grad .+ b.offset
    end

    # Central finite differences perturb the equal masses, unlike the AD evaluations.
    struct EqualMassOnly <: AbstractWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.spin_support(::EqualMassOnly) = :aligned
    function AbstractWaveforms.polarizations(
        grid::AbstractVector{<:Real},
        p::NamedTuple,
        ::EqualMassOnly,
    )
        if !(p.mass_1 isa ForwardDiff.Dual) && p.mass_1 != p.mass_2
            error("finite differences must not run on this boundary")
        end
        return AbstractWaveforms.polarizations(
            grid,
            p,
            MockWaveform{FrequencyDomain}(:aligned, false),
        )
    end
    AbstractWaveforms.waveform_parameters(::EqualMassOnly, p::NamedTuple) = p
    cases = default_cases()
    @test cases["bns"].lambda_1 == 400 && cases["bns"].lambda_2 == 300
    @test cases["bns_aligned"].lambda_1 == 500 && cases["bns_aligned"].lambda_2 == 400
    @test length(propertynames(cases["bns"])) == 13
    header = readlines(joinpath(
        pkgdir(AbstractWaveformsTests),
        "data",
        "parameters.csv",
    ))[1]
    @test split(header, ',') ==
        [
            "id",
            "mass_1_msun",
            "mass_2_msun",
            "spin_1x",
            "spin_1y",
            "spin_1z",
            "spin_2x",
            "spin_2y",
            "spin_2z",
            "distance_mpc",
            "inclination_rad",
            "phase_rad",
            "lambda_1",
            "lambda_2",
        ]
    mktemp() do path, io
        println(io, header)
        println(io, "bad,1.4,1.35,0,0,0,0,0,0,100,0.9,0.2,-1,0")
        flush(io)
        @test_throws ErrorException load_cases(path)
    end
    aligned = MockWaveform{FrequencyDomain}(:aligned, true)
    precessing = MockWaveform{FrequencyDomain}(:precessing, false)
    spinless = MockWaveform{FrequencyDomain}(:none, false)
    @test_throws ArgumentError fixture_parameters(aligned, cases["bbh_precessing"])
    @test_throws ArgumentError fixture_parameters(spinless, cases["bbh_aligned"])
    @test isempty(intersect(
        keys(fixture_parameters(spinless, cases["bbh_equal"])),
        (:a_1, :chi_1),
    ))
    p = fixture_parameters(precessing, cases["bbh_precessing"])
    @test p.a_1 ≈ sqrt(0.14)
    @test p.phi_12 ≈ mod(atan(0.2, -0.1) - atan(-0.1, 0.2), 2π)
    @test p.phi_jl == 0
    zero = fixture_parameters(precessing, cases["bbh_equal"])
    @test zero.tilt_1 == zero.tilt_2 == zero.phi_12 == 0
    for (g, case) in (
            (aligned, cases["bns_aligned"]),
            (precessing, cases["bbh_precessing"]),
            (spinless, cases["bbh_equal"]),
        )
        x, scales = scaled_coordinates(g, case)
        @test all(!iszero, scales)
        @test waveform_adapter(g, case, scales)(x) == fixture_parameters(g, case)
    end
    cartesian = AbstractWaveformsTests.surrogate_parameters(cases["bbh_unequal"])
    @test cartesian.mass_ratio > 1
    @test cartesian.total_mass / (1 + cartesian.mass_ratio) ≈
        cases["bbh_unequal"].mass_2_msun
    smooth = AbstractWaveformsTests.smooth_waveform_case
    @test !smooth(aligned, fixture_parameters(aligned, cases["bbh_equal"]))
    @test !smooth(aligned, fixture_parameters(aligned, cases["bbh_unequal"]))
    @test smooth(aligned, fixture_parameters(aligned, cases["bns"]))
    @test !smooth(precessing, zero)
    @test smooth(precessing, p)
    selected = [("bbh_unequal", cases["bbh_unequal"]), ("bbh_equal", cases["bbh_equal"])]
    fd_mock = MockWaveform{FrequencyDomain}(:aligned, false)
    @test_throws ArgumentError test_waveform_ad(
        fd_mock,
        [];
        grids = (0.0:1.0:3.0,),
        backends = (AutoForwardDiff(),),
    )
    @test_throws ArgumentError test_waveform_ad(
        fd_mock,
        selected;
        grids = (),
        backends = (AutoForwardDiff(),),
    )
    @test_throws ArgumentError test_waveform_ad(
        fd_mock,
        [selected[2]];
        grids = (0.0:1.0:3.0,),
        backends = (),
    )

    seen = Any[]
    test_waveform_ad(
        fd_mock,
        [selected[1]];
        grids = (0.0:1.0:3.0,),
        backends = (ProbeBackend(0.0, seen),),
        parameters = c -> (; mass_1 = 38.0, phase = 0.4),
    )
    adapter, coordinates, grad = only(seen)
    @test adapter(coordinates).mass_1 == 38.0
    @test adapter(coordinates).phase == 0.4
    @test !iszero(grad[1])
    @test abs(grad[end]) > 1.0e-6 # Fixed shifted template makes phase observable.

    seen = Any[]
    test_waveform_ad(
        EqualMassOnly(),
        [selected[2]];
        grids = (0.0:1.0:3.0,),
        backends = (ProbeBackend(0.0, seen), ProbeBackend(1.0, seen)),
    )
    @test length(seen) == 2
    for domain in (FrequencyDomain, TimeDomain)
        g = MockWaveform{domain}(:aligned, false)
        test_waveform_ad(
            g,
            selected;
            grids = (0.0:1.0:3.0, 1.0:1.0:4.0),
            backends = (AutoForwardDiff(), AutoForwardDiff()),
            parameters = c -> (; phase = 0.4),
        )
        test_waveform_ad(
            g,
            selected;
            grids = (0.0:1.0:3.0,),
            backends = (AutoForwardDiff(),),
            smooth_ids = ("bbh_unequal",),
            parameters = c -> (; mass_1 = 38.0),
        )
    end
end
