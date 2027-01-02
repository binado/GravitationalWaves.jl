using TestItems

@testsnippet Setup_taylort3 begin
    using AbstractWaveforms
    using AbstractWaveformsTests
    using GWSourceParameters

    const PARAMS = (
        mass_1 = 5.0,
        mass_2 = 3.0,
        theta_jn = 0.7,
        phase = 0.4,
        luminosity_distance = 100.0,
    )
    const SOURCE = CBCParameters(PARAMS)
    const GRID = -0.6:(1 / 2048):-0.1

    # Frequency in Hz of the (2,2) mode at `t` seconds.
    function frequency(t, p)
        θ = PhenomWaveforms.taylort3_theta(t / p.seconds, p.series.ν)
        return PhenomWaveforms.taylort3_frequency(θ, p.series) / (π * p.seconds)
    end
end

@testitem "TaylorT3: 4.5PN flux balance" setup = [
    Common,
    Setup_pn_variables,
    Setup_flux_balance,
] begin
    # dx/dt dE/dx + F relative to F, with M = 1.
    function residual(θ, s)
        ω = PhenomWaveforms.taylort3_frequency(θ, s)
        x = cbrt(ω)^2
        θ_rate = s.ν * θ^9 / 40
        x_rate = 2 / 3 * x / ω * PhenomWaveforms.taylort3_slope(θ, s) * θ_rate
        return 1 - 5 * x_rate * energy_slope(x, s.ν) / (64 * s.ν * x^5 * flux(x, s.ν))
    end

    for ν in (0.05, 0.16, 0.25)
        s = PhenomWaveforms.taylort3_series(pn_source(ν), 9, 8)
        # Omitted terms are O(θ¹⁰ log²θ). An error δ of the coefficient at order k leaves about δ θᵏ,
        # which this bound amplifies by 20^(9 - k).
        @test abs(residual(0.05, s)) < 0.5 * 0.05^9
        # It also detects the absence of the last term.
        lower = PhenomWaveforms.taylort3_series(pn_source(ν), 8, 8)
        @test abs(residual(0.05, lower)) > 0.05^9
    end
end

# The balance does not fix the time origin, and bounds the last coefficient only loosely. These values
# come from expanding Eq. (6) of arXiv:2304.11185 in exact arithmetic with Symbolics.jl.
@testitem "TaylorT3: 4.5PN coefficients" setup = [Common, Setup_pn_variables] begin
    expected = (
        (
            0.16,
            (
                1.0,
                0.0,
                0.33141369047619046,
                -0.9424777960769379,
                0.16833870232337728,
                -1.103630512981785,
                1.2267464823945855,
                -1.5477240090929398,
                0.41795298784762647,
                -4.323920485062182,
            ),
            (
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.3821428571428571,
                0.0,
                0.9803585129340904,
                0.7203223155730883,
            ),
            -0.4646823448129252,
        ),
        (
            0.25,
            (
                1.0,
                0.0,
                0.36235119047619047,
                -0.9424777960769379,
                0.19489452682114514,
                -1.0892724528071753,
                1.5792159389936848,
                -1.6421075920197852,
                0.4628124006951746,
                -3.648185281041333,
            ),
            (
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.3821428571428571,
                0.0,
                -0.1693872673478243,
                0.7203223155730883,
            ),
            -0.5816273384353742,
        ),
    )
    for (ν, a, b, c) in expected
        s = PhenomWaveforms.taylort3_frequency_coefficients(pn_source(ν), 9, 8)
        @test all(isapprox.(s.a, a; rtol = 1.0e-12))
        @test all(isapprox.(s.b, b; rtol = 1.0e-12))
        @test s.c ≈ c rtol = 1.0e-12
    end
end

# Values of Eq. (11) of arXiv:2304.11185 and of the ancillary file of arXiv:2209.00374, parsed from the
# sources of both papers.
@testitem "TaylorT3: amplitude series" setup = [Common] begin
    amplitude(
        v,
        ν,
        S,
        Σ,
        order = 8,
        spin_order = 8,
    ) = PhenomWaveforms.taylort3_relative_amplitude(
        v,
        PhenomWaveforms.taylort3_amplitude_series(
            (; ν, δ = sqrt(1 - 4ν), S, Σ),
            order,
            spin_order,
        ),
    )
    cases = (
        (
            0.2,
            0.25,
            0.1,
            -0.3,
            0.9549992604247917 - 0.0011042526381567336im,
            -0.0016795150699434602 - 8.533333333333339e-6im,
        ),
        (
            0.35,
            0.16,
            0.37,
            -0.21,
            0.9198587775486127 - 0.0061958560735335295im,
            -0.03065679059530646 - 0.0009068777083333329im,
        ),
        (
            0.3,
            0.05,
            -0.5,
            0.4,
            0.9181239671935523 + 0.004218977406418417im,
            0.029755847598897045 + 0.00048599999999999994im,
        ),
    )
    for (v, ν, S, Σ, nonspinning, spins) in cases
        @test amplitude(v, ν, 0.0, 0.0) ≈ nonspinning rtol = 1.0e-14
        @test amplitude(v, ν, S, Σ) - amplitude(v, ν, 0.0, 0.0) ≈ spins rtol = 1.0e-12
        @test amplitude(v, ν, S, Σ, 8, 0) == amplitude(v, ν, 0.0, 0.0)
        @test amplitude(v, ν, S, Σ, 0) == 1
    end
end

# Black-hole perturbation theory: |H₂₂| = E |T₂₂| ρ² for a test body, with the energy E of a circular orbit
# around a Schwarzschild black hole, the tail factor T₂₂ and ρ₂₂ of Damour, Iyer & Nagar,
# arXiv:0811.2069.
@testitem "TaylorT3: amplitude of a test body" setup = [Common] begin
    using Base.MathConstants: eulergamma

    function perturbation_theory(v)
        k = 4 * v^3
        tail = sqrt(2π * k / (1 - exp(-2π * k)) * (1 + k^2) * (4 + k^2)) / 2
        energy = (1 - 2 * v^2) / sqrt(1 - 3 * v^2)
        l = eulergamma + log(4 * v)
        ρ = 1 -
            43 / 42 * v^2 -
            20555 / 10584 * v^4 +
            (1556919113 / 122245200 - 428 / 105 * l) * v^6 +
            (-387216563023 / 160190110080 + 9202 / 2205 * l) * v^8
        return energy * tail * ρ^2
    end
    source = (; ν = 0.0, δ = 1.0, S = 0.0, Σ = 0.0)
    function residual(v, order)
        s = PhenomWaveforms.taylort3_amplitude_series(source, order, 8)
        return abs(PhenomWaveforms.taylort3_relative_amplitude(v, s)) -
            perturbation_theory(v)
    end
    for v in (0.02, 0.05)
        # The omitted terms are O(v⁹ log v).
        @test abs(residual(v, 8)) < 400 * v^9
        @test abs(residual(v, 7)) > 1000 * v^9
    end
end

@testitem "TaylorT3: amplitude of the modes" setup = [Common, Setup_taylort3] begin
    params = merge(PARAMS, (chi_1 = 0.6, chi_2 = -0.3))
    modes(; kwargs...) = first(eachcol(
        spherical_modes(
            GRID,
            params,
            TaylorT3(; fmin = 40.0, fref = 50.0, kwargs...),
        ).modes,
    ))
    leading = modes(; pn_amplitude_order = 0)
    p = PhenomWaveforms.waveform_parameters(TaylorT3(; fmin = 40.0), params)
    v = [cbrt(π * p.seconds * frequency(t, p)) for t in GRID]
    for order in 2:8
        series = PhenomWaveforms.taylort3_amplitude_series(
            PhenomWaveforms.pn_variables(5.0, 3.0, 0.6, -0.3),
            order,
            8,
        )
        ratio = PhenomWaveforms.taylort3_relative_amplitude.(v, Ref(series))
        inside = .!iszero.(leading)
        @test any(inside)
        @test modes(; pn_amplitude_order = order)[inside] ≈
            (leading .* ratio)[inside] rtol = 1.0e-12
    end
    @test modes() == modes(; pn_amplitude_order = 8)
end

@testitem "TaylorT3: phase and frequency" setup = [
    Common,
    Setup_pn_variables,
    Setup_taylort3,
] begin
    using ForwardDiff: derivative

    for order in (0, 2:9...), ν in (0.05, 0.25), χ in (0.0, 0.8), θ in (0.1, 0.5)
        s = PhenomWaveforms.taylort3_series(pn_source(ν, χ, -χ / 2), order, 8)
        phase(θ) = PhenomWaveforms.taylort3_phase(θ, s)
        frequency(θ) = PhenomWaveforms.taylort3_frequency(θ, s)
        # dψ/dt, with dt/dθ = 40 / (ν θ⁹).
        @test derivative(phase, θ) * ν * θ^9 / 40 ≈ frequency(θ) rtol = 1.0e-11
        @test derivative(frequency, θ) ≈ PhenomWaveforms.taylort3_slope(θ, s) rtol = 1.0e-11
    end
end

# Samples of `XLALSimInspiralChooseTDWaveform` from lalsuite 7.26 with `fref = fmin` and a
# leading-order amplitude, as (index, plus, cross). LALWaveforms cannot evaluate TaylorT3 (#322).
@testitem "TaylorT3: LALSimulation samples" setup = [Common, Setup_taylort3] begin
    function lal_case(mass_1, mass_2, theta_jn, phase, luminosity_distance)
        return (; mass_1, mass_2, theta_jn, phase, luminosity_distance)
    end
    cases = (
        (
            params = lal_case(2.8, 2.8, 0.7, 1.1, 2200.0),
            fmin = 20.0,
            pn_phase_order = 7,
            rate = 2048,
            nsamples = 103945,
            samples = (
                (2, 8.871811899182458e-25, -1.0362404314836524e-24),
                (51973, 1.0692787610369591e-24, -1.2207217285574696e-24),
                (98748, 1.5334183484555785e-24, 2.413952308838178e-24),
                (103944, -7.250887786468271e-24, -6.9315939254741e-24),
            ),
        ),
        (
            params = lal_case(2.0, 1.2, 0.4, 0.3, 100.0),
            fmin = 30.0,
            pn_phase_order = 4,
            rate = 2048,
            nsamples = 95615,
            samples = (
                (2, -1.3299583696641083e-23, -1.0985134597365062e-23),
                (47808, -1.4154960142116967e-23, -1.4843407814684884e-23),
                (90835, -3.2643268520973927e-23, -1.629886051018497e-23),
                (95614, 1.9532669709091952e-22, -5.035830731111664e-23),
            ),
        ),
        (
            params = lal_case(2.0, 1.2, 0.4, 0.3, 100.0),
            fmin = 30.0,
            pn_phase_order = 7,
            rate = 2048,
            nsamples = 95462,
            samples = (
                (2, -1.3299583716688166e-23, -1.0985134616201021e-23),
                (47732, -2.3667085977270613e-24, 2.0337116807666668e-23),
                (90689, 2.595032427831778e-23, 2.547819809789255e-23),
                (95461, 1.1994619653133365e-22, 6.777527521507947e-23),
            ),
        ),
        (
            params = lal_case(10.0, 4.0, 1.2, 2.0, 500.0),
            fmin = 20.0,
            pn_phase_order = 7,
            rate = 2048,
            nsamples = 27254,
            samples = (
                (2, 9.964972184314238e-24, 8.379279146511733e-24),
                (13628, -1.640838554104508e-23, -6.749967836445855e-24),
                (25892, 3.2389250787922813e-23, -5.946388385574517e-24),
                (27253, -2.0831766367260368e-23, -3.785266574884005e-23),
            ),
        ),
        (
            params = lal_case(30.0, 10.0, 1.2, 2.0, 500.0),
            fmin = 10.0,
            pn_phase_order = 7,
            rate = 2048,
            nsamples = 32079,
            samples = (
                (2, 3.450008719282394e-23, 2.7234814235716476e-23),
                (16040, 5.687433799387366e-23, -1.98043825123972e-23),
                (30476, 1.0669056648244878e-22, 1.325696885018434e-23),
                (32078, 1.6153200639589293e-22, 8.284629300429417e-24),
            ),
        ),
    )
    for case in cases
        g = TaylorT3(; case.fmin, case.pn_phase_order, pn_amplitude_order = 0)
        (; h) = polarizations(case.params, g; dt = 1 / case.rate)
        # LAL stops at the first sample whose frequency does not exceed the previous one, which can
        # be one sample after the maximum.
        @test 0 <= case.nsamples - size(h, 1) <= 1
        for (i, plus, cross) in case.samples
            # LAL finds its coalescence time to 1e-6 in τ.
            @test h[i, :] ≈ [plus, cross] rtol = 2.0e-6
        end
    end
end

@testitem "TaylorT3: interface" setup = [Common, Setup_taylort3] begin
    for g in (
            TaylorT3(; fmin = 40.0),
            TaylorT3(; fmin = 40.0, fref = 50.0, fmax = 100.0),
            TaylorT3(; fmin = 40.0, pn_phase_order = 7),
        )
        settings = (; params = PARAMS, source = SOURCE)
        test_modes_td_contract(g; settings..., times = GRID)
        test_modes_td_contract(g; settings..., dt = 1 / 2048)
    end
    g = TaylorT3(; fmin = 40.0, fref = 50.0, fmax = 100.0)
    @test (fmin(g), fref(g), fmax(g)) == (40.0, 50.0, 100.0)
    @test approximant(g) == "TaylorT3"
    @test spin_support(g) == :aligned
    @test domain(g) == TimeDomain
    @test fref(TaylorT3(; fmin = 30)) === 30.0
    @test isnothing(fmax(TaylorT3()))
    @test (@inferred polarizations(GRID, PARAMS, g)) isa Matrix{Float64}
    @test TaylorT3(; fmin = 40.0, pn_phase_order = 9) !== TaylorT3(; fmin = 40.0)
    @test polarizations(GRID, PARAMS, TaylorT3(; fmin = 40.0, pn_phase_order = 9)) ==
        polarizations(GRID, PARAMS, TaylorT3(; fmin = 40.0))

    for kwargs in (
            (; fmin = 0.0),
            (; fmin = Inf),
            (; fref = 0.0),
            (; fref = NaN),
            (; fmin = 20.0, fmax = 20.0),
            (; fmax = NaN),
            (; pn_phase_order = 1),
            (; pn_phase_order = 10),
            (; pn_phase_order = -2),
            (; pn_spin_order = 9),
            (; pn_spin_order = -2),
            (; pn_amplitude_order = 1),
            (; pn_amplitude_order = 9),
            (; pn_amplitude_order = -2),
        )
        @test_throws ArgumentError TaylorT3(; kwargs...)
    end
end

@testitem "TaylorT3: aligned spins" setup = [Common, Setup_taylort3] begin
    spinning = merge(PARAMS, (chi_1 = 0.6, chi_2 = -0.3))
    g = TaylorT3(; fmin = 40.0, fref = 50.0)
    settings = (; params = spinning, source = CBCParameters(spinning))
    test_modes_td_contract(g; settings..., times = GRID)
    test_modes_td_contract(g; settings..., dt = 1 / 2048)
    h = polarizations(GRID, spinning, g)
    @test h != polarizations(GRID, PARAMS, g)
    @test h ==
        polarizations(
            GRID,
            spinning,
            TaylorT3(; fmin = 40.0, fref = 50.0, pn_spin_order = 8),
        )
    @test polarizations(
        GRID,
        spinning,
        TaylorT3(; fmin = 40.0, fref = 50.0, pn_spin_order = 0),
    ) ==
        polarizations(GRID, PARAMS, g)
    # Aligned spins lengthen the inspiral and raise the validity limit.
    spans = map((-0.5, 0.0, 0.5)) do χ
        p = PhenomWaveforms.waveform_parameters(g, merge(PARAMS, (chi_1 = χ, chi_2 = χ)))
        (p.start, frequency(p.stop, p))
    end
    @test issorted(first.(spans); rev = true)
    @test issorted(last.(spans))
end

@testitem "TaylorT3: source checks" setup = [Common, Setup_taylort3] begin
    g = TaylorT3(; fmin = 40.0)
    h = polarizations(GRID, PARAMS, g)
    zeros_allowed = (
        chi_1 = 0.0,
        chi_2 = 0.0,
        lambda_1 = 0.0,
        lambda_2 = 0.0,
        eccentricity = 0.0,
    )
    @test polarizations(GRID, merge(PARAMS, zeros_allowed), g) == h
    heavy = merge(PARAMS, (mass_1 = 50.0, mass_2 = 30.0))
    for params in (
            merge(PARAMS, (a_1 = 0.5, tilt_1 = 0.4)),
            merge(PARAMS, (lambda_1 = 1.0,)),
            merge(PARAMS, (eccentricity = 0.1,)),
            heavy,
        )
        @test_throws ArgumentError polarizations(GRID, params, g)
        @test_throws ArgumentError polarizations(CBCParameters(params), g; dt = 1 / 2048)
    end
    @test_throws ArgumentError polarizations(
        GRID,
        PARAMS,
        TaylorT3(; fmin = 40.0, fref = 1000.0),
    )
    for dt in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError polarizations(PARAMS, g; dt)
    end
end

@testitem "TaylorT3: truncation keeps time and phase" setup = [Common, Setup_taylort3] begin
    dt = 1 / 2048
    long = polarizations(PARAMS, TaylorT3(; fmin = 30.0, fref = 50.0); dt)
    low = polarizations(PARAMS, TaylorT3(; fmin = 30.0, fref = 50.0, fmax = 80.0); dt)
    n = length(low.t)
    @test n < length(long.t)
    @test low.t == long.t[1:n]
    @test low.h == long.h[1:n, :]

    # A higher band has another start, and a reference frequency outside it.
    g = TaylorT3(; fmin = 80.0, fref = 50.0)
    start = PhenomWaveforms.waveform_parameters(g, PARAMS).start
    high = polarizations(long.t, PARAMS, g)
    later = long.t .>= start
    @test high[later, :] == long.h[later, :]
    @test iszero(high[.!later, :])
    # The bands share no sample and miss none.
    @test count(later) + n == length(long.t)
end

@testitem "TaylorT3: span ends" setup = [Common, Setup_pn_variables, Setup_taylort3] begin
    isco = PhenomWaveforms.ISCO_ORBITAL_FREQUENCY
    for order in (0, 2:9...), ν in (1.0e-3, 0.01, 0.05, 0.1, 0.16, 0.2, 0.25), χ in (
            -0.99,
            -0.5,
            0.0,
            0.5,
            0.99,
        )
        s = PhenomWaveforms.taylort3_series(pn_source(ν, χ, χ), order, 8)
        limit = PhenomWaveforms.taylort3_limit(s)
        # The frequency rises up to the limit, where it reaches the ISCO or its maximum.
        frequencies = PhenomWaveforms.taylort3_frequency.(
            range(0.01, limit; length = 2000),
            Ref(s),
        )
        @test issorted(frequencies)
        @test last(frequencies) <= isco
        @test isapprox(last(frequencies), isco; rtol = 1.0e-10) ||
            abs(PhenomWaveforms.taylort3_slope(limit, s)) < 1.0e-10
    end
    p = PhenomWaveforms.waveform_parameters(
        TaylorT3(; fmin = 40.0, fref = 50.0, fmax = 100.0),
        PARAMS,
    )
    @test frequency(p.start, p) ≈ 40.0
    @test frequency(p.stop, p) ≈ 100.0
    # A cutoff above the validity limit has no effect.
    limited = PhenomWaveforms.waveform_parameters(TaylorT3(; fmin = 40.0), PARAMS)
    above = PhenomWaveforms.waveform_parameters(
        TaylorT3(; fmin = 40.0, fmax = 5000.0),
        PARAMS,
    )
    @test above.stop == limited.stop
end

@testitem "TaylorT3: FourierTransformed" setup = [Common, Setup_taylort3] begin
    # fatou-ignore unused-import: registers the FFT backend used below
    using FFTW: FFTW

    g = TaylorT3(; fmin = 40.0, fref = 50.0, fmax = 150.0)
    w = FourierTransformed(g; ntimes = 16384, taper = (0.2, 0.05))
    test_fourier_transformed_contract(
        w;
        params = PARAMS,
        source = SOURCE,
        grid = 16.0:0.125:1024.0,
    )
end

@testitem "TaylorT3: JET" setup = [Common, Setup_quality, Setup_taylort3] begin
    if JET.JET_AVAILABLE
        g = TaylorT3(; fmin = 40.0, fmax = 100.0)
        JET.@test_opt target_modules = (PhenomWaveforms, AbstractWaveforms) polarizations(
            GRID,
            PARAMS,
            g,
        )
    end
end

@testsnippet Setup_taylort3_ad begin
    using ADTypes: AutoForwardDiff, AutoMooncake
    # fatou-ignore unused-import: registers the ForwardDiff backend used below
    using ForwardDiff: ForwardDiff

    # Within the span of every case, away from its ends.
    const AD_GRID = -0.3:(1 / 2048):-0.1
    const AD_GENERATOR = TaylorT3(; fmin = 40.0, fref = 50.0)
    function ad_objective(x)
        params = (;
            mass_1 = x[1],
            mass_2 = x[2],
            theta_jn = x[3],
            phase = x[4],
            luminosity_distance = x[5],
            chi_1 = x[6],
            chi_2 = x[7],
        )
        h = AbstractWaveforms.raw_polarizations([-0.3, -0.21, -0.12], params, AD_GENERATOR)
        return 1.0e21 * sum(h)
    end
    const AD_POINTS = (
        [5.0, 3.0, 0.7, 0.4, 100.0, 0.0, 0.0],
        [6.0, 2.0, 0.7, 0.4, 100.0, 0.5, -0.3],
    )
end

@testitem "TaylorT3: ForwardDiff" tags = [:ad] setup = [
    Common,
    Setup_taylort3,
    Setup_taylort3_ad,
] begin
    for x in AD_POINTS
        test_gradients(
            ad_objective,
            x;
            backends = (AutoForwardDiff(),),
            rtol = 1.0e-6,
            fd_rtol = 3.0e-5,
        )
    end
    # Finite differences cannot cross equal masses, where the larger mass must stay the first.
    @test all(
        isfinite,
        ForwardDiff.gradient(ad_objective, [4.0, 4.0, 0.7, 0.4, 100.0, 0.1, 0.2]),
    )
    test_waveform_ad(
        AD_GENERATOR,
        applicable_cases(AD_GENERATOR; ids = ("bbh_light",));
        grids = (AD_GRID,),
        backends = (AutoForwardDiff(),),
    )
end

@testitem "TaylorT3: Mooncake" tags = [:integration, :ad] setup = [
    Common,
    Setup_taylort3,
    Setup_taylort3_ad,
] begin
    # fatou-ignore unused-import: registers the Mooncake backend used below
    using Mooncake: Mooncake

    for x in AD_POINTS
        test_gradients(
            ad_objective,
            x;
            backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
            rtol = 1.0e-6,
            fd_rtol = 3.0e-5,
        )
    end
end
