using TestItems

@testsnippet Setup_redshift_quantities begin
    import Hubble
    using Distributions
    using DynamicQuantities:
        @u_str,
        @us_str,
        DimensionError,
        Quantity,
        RealQuantity,
        dimension,
        uconvert,
        uexpand,
        ustrip
    using ForwardDiff
    using Random

    const _RQ_FLAT = (
        H₀ = 67.66,
        Ωₘ = 0.30966,
        γ = 2.7,
        κ = 3.0,
        z_peak = 2.0,
        local_merger_rate = 17.0,
    )
    const _RQ_MODELS = (
        _RQ_FLAT,
        merge(_RQ_FLAT, (; Ωₖ = 0.05)),
        merge(_RQ_FLAT, (; w0 = -0.9, wa = 0.2)),
    )
    const _RQ_DELAY = PowerLawDelay(-1.0, 0.02, 13.0)
    const _RQ_KM_S_MPC = us"km/s/Constants.Mpc"

    _rq_with(params, H₀) = merge(params, (; H₀))
    _rq_symbolic(params) = _rq_with(params, params.H₀ * _RQ_KM_S_MPC)
    _rq_expanded(params) = _rq_with(params, uexpand(params.H₀ * _RQ_KM_S_MPC))

    _rq_direct(params; kwargs...) = madau_dickinson_redshift_distribution(;
        params,
        maximum_redshift = 3.0,
        n_grid = 31,
        kwargs...,
    )
    _rq_delayed(params; kwargs...) = madau_dickinson_time_delayed_redshift_distribution(;
        params,
        time_delay_distribution = _RQ_DELAY,
        maximum_redshift = 3.0,
        n_grid = 31,
        kwargs...,
    )
    _rq_rate(z, params; kwargs...) = time_delayed_merger_rate(
        z,
        params;
        formation_rate = GWDistributions._madau_dickinson_source_frame,
        delay = _RQ_DELAY,
        kwargs...,
    )

    const _RQ_RATE_UNIT = us"Constants.Gpc^-3 * yr^-1"
    _rq_amplitude(params, local_merger_rate) = merge(params, (; local_merger_rate))

    # The same rate in Gpc⁻³ yr⁻¹ as quantities of every kind.
    function _rq_rate_variants(rate)
        symbolic = rate * _RQ_RATE_UNIT
        quantities = (
            symbolic,
            uexpand(symbolic),
            1.0e-9 * rate * us"Constants.Mpc^-3 * yr^-1",
            uconvert(us"Constants.Mpc^-3 * s^-1", symbolic),
        )
        return (quantities..., map(RealQuantity, quantities)...)
    end

    _rq_wrong_rates(rate) = (
        rate * us"Constants.Gpc^-3",
        rate * u"yr^-1",
        rate * u"m/m",
        RealQuantity(rate * us"Constants.Mpc^-3"),
        RealQuantity(rate * u"m/m"),
    )

    # Source frame that returns its rate times `unit`.
    struct UnitSourceFrame{U} <: AbstractSourceFrame
        unit::U
    end
    GWDistributions.source_frame_distribution(sf::UnitSourceFrame, z::Real) = (1 + z) *
        sf.unit
end

@testitem "quantity H₀ gives the GW distance through Hubble" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    modified = (; xi_0 = 0.8, xi_n = 1.5)
    d = _rq_direct(merge(_rq_symbolic(_RQ_FLAT), modified))
    ratio = @inferred distance_ratio(d, 1.0)
    @test ratio isa Float64
    @test ratio ≈ 0.8 + (1 - 0.8) * (1 + 1.0)^(-1.5)
    gw = Hubble.luminosity_distance(Hubble.cosmology(d.params), 1.0) * ratio
    @test dimension(gw) == dimension(us"Constants.Mpc")
    @test ustrip(gw) ≈ Hubble.luminosity_distance(Hubble.cosmology(_RQ_FLAT), 1.0) * ratio
end

@testitem "callbacks receive the original quantity params" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    seen = NamedTuple[]
    function recorded_rate(z, params)
        push!(seen, params)
        return GWDistributions._madau_dickinson_source_frame(z, params)
    end
    # Runs `f` and checks that every callback call it makes gets `params`.
    function check_forwarding(expected, f, args...; kwargs...)
        empty!(seen)
        result = f(args...; kwargs...)
        @test !isempty(seen)
        @test all(p === expected for p in seen)
        return result
    end

    params, other = _rq_symbolic(_RQ_FLAT), _rq_expanded(_RQ_FLAT)
    options = (;
        params,
        source_frame_distribution = recorded_rate,
        maximum_redshift = 3.0,
        n_grid = 5,
    )
    direct = check_forwarding(params, RedshiftDistribution; options...)
    delayed = check_forwarding(
        params,
        TimeDelayedRedshiftDistribution;
        options...,
        time_delay_distribution = _RQ_DELAY,
    )
    for d in (direct, delayed)
        @test d.params === params
        check_forwarding(params, merger_rate, d, 1.0)
        # An explicit tuple replaces the stored one.
        check_forwarding(other, source_frame_distribution, d, 1.0, other)
    end
    check_forwarding(
        params,
        time_delayed_merger_rate,
        1.0,
        params;
        formation_rate = recorded_rate,
        delay = _RQ_DELAY,
    )
end

@testitem "quantity H₀ keeps probabilities and rates numeric" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    numeric_results = (
        d -> logpdf(d, 0.5),
        d -> pdf(d, 0.5),
        d -> cdf(d, 0.5),
        d -> quantile(d, 0.4),
        d -> merger_rate(d, 0.5),
        d -> source_frame_distribution(d, 0.5, d.params),
        normalizer,
        total_merger_rate,
    )
    for plain_params in _RQ_MODELS, build in (_rq_direct, _rq_delayed)
        d, plain = build(_rq_symbolic(plain_params)), build(plain_params)
        for f in numeric_results
            value = @inferred f(d)
            @test value isa Float64
            @test value ≈ f(plain)
        end
        @test redshift_grid(d) == redshift_grid(plain)
        samples = rand(MersenneTwister(1234), d, 20)
        @test samples isa Vector{Float64}
        @test samples ≈ rand(MersenneTwister(1234), plain, 20)
    end

    # Quadrature on a cosmology, with no distribution.
    z, weights, rates = [0.2, 0.5, 1.0], [0.1, 0.4, 0.3], [18.0, 25.0, 40.0]
    for plain_params in _RQ_MODELS
        plain = total_merger_rate(z, weights, rates, Hubble.cosmology(plain_params))
        for params in (_rq_symbolic(plain_params), _rq_expanded(plain_params))
            c = Hubble.cosmology(params)
            value = @inferred total_merger_rate(z, weights, rates, c)
            @test value isa Float64
            @test value ≈ plain
        end
    end
end

@testitem "standalone delayed rate with quantity H₀" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    for plain_params in _RQ_MODELS
        for params in (_rq_symbolic(plain_params), _rq_expanded(plain_params))
            @test _rq_rate(0.0, params) ≈ params.local_merger_rate
            for z in (0.3, 1.0, 3.0)
                value = @inferred _rq_rate(z, params)
                @test value isa Float64
                @test value ≈ _rq_rate(z, plain_params)
            end
        end

        # Nothing forms above the cutoff, so nothing merges there either.
        params = _rq_symbolic(plain_params)
        cutoff = (; maximum_formation_redshift = 2.0)
        @test _rq_rate(1.0, params; cutoff...) ≈ _rq_rate(1.0, plain_params; cutoff...)
        @test !isapprox(_rq_rate(1.0, params; cutoff...), _rq_rate(1.0, params))
        @test iszero(_rq_rate(2.0, params; cutoff...))
        @test iszero(_rq_rate(2.5, params; cutoff...))
    end
end

@testitem "H₀ with the wrong dimensions" setup = [Common, Setup_redshift_quantities] begin
    uncalled_rate(z, params) = error("the rate function was called")
    wrong = (1.0us"km", 1.0u"km/s", 1.0u"m/m", RealQuantity(1.0u"m"))
    for H₀ in wrong
        params = _rq_with(_RQ_FLAT, H₀)
        @test_throws DimensionError RedshiftDistribution(;
            params,
            source_frame_distribution = uncalled_rate,
        )
        @test_throws DimensionError TimeDelayedRedshiftDistribution(;
            params,
            source_frame_distribution = uncalled_rate,
            time_delay_distribution = _RQ_DELAY,
        )
        @test_throws DimensionError time_delayed_merger_rate(
            0.5,
            params;
            formation_rate = uncalled_rate,
            delay = _RQ_DELAY,
        )
    end
end

@testitem "ForwardDiff through quantity H₀" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    h = _RQ_FLAT.H₀
    # The dual goes inside a `Quantity`: dual times `RealQuantity` is ambiguous.
    in_H₀(f, params) = ForwardDiff.derivative(x -> f(_rq_with(params, x * _RQ_KM_S_MPC)), h)
    in_plain_H₀(f, params) = ForwardDiff.derivative(x -> f(_rq_with(params, x)), h)

    for plain_params in _RQ_MODELS
        # The all-sky volume, and so the total rate, scales as H₀⁻³.
        total(params) = total_merger_rate(_rq_direct(params))
        slope = in_H₀(total, plain_params)
        @test slope ≈ in_plain_H₀(total, plain_params)
        @test slope ≈ -3 * total(plain_params) / h

        rate(params) = _rq_rate(1.0, params)
        slope = in_H₀(rate, plain_params)
        @test slope ≈ in_plain_H₀(rate, plain_params)
        @test !iszero(slope)
    end
end

@testitem "quantity merger rates match plain numbers" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    for plain_params in (_RQ_FLAT, _rq_symbolic(_RQ_FLAT)), build in (
            _rq_direct,
            _rq_delayed,
        )
        plain = build(plain_params)
        for amplitude in _rq_rate_variants(17.0)
            params = _rq_amplitude(plain_params, amplitude)
            d = @inferred build(params)
            @test d.params === params
            @test eltype(d.dist.y) === Float64
            for f in (
                    d -> logpdf(d, 0.5),
                    d -> merger_rate(d, 0.5),
                    d -> source_frame_distribution(d, 0.5, d.params),
                    total_merger_rate,
                )
                value = @inferred f(d)
                @test value isa Float64
                @test value ≈ f(plain) rtol = 1.0e-12
            end
        end
        # A quantity already in Gpc⁻³ yr⁻¹ is exact.
        exact = build(_rq_amplitude(plain_params, 17.0 * _RQ_RATE_UNIT))
        @test exact.dist.y == plain.dist.y
    end
    for amplitude in _rq_rate_variants(17.0), z in (0.0, 1.0)
        value = @inferred _rq_rate(z, _rq_amplitude(_RQ_FLAT, amplitude))
        @test value isa Float64
        @test value ≈ _rq_rate(z, _RQ_FLAT) rtol = 1.0e-12
    end
end

@testitem "expanded RealQuantity rate is converted" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    # Used as a plain number, the SI magnitude gives a total rate of order 1e-87.
    amplitude = RealQuantity(uexpand(17.0 * _RQ_RATE_UNIT))
    @test ustrip(amplitude) < 1.0e-80
    for build in (_rq_direct, _rq_delayed)
        total = total_merger_rate(build(_rq_amplitude(_RQ_FLAT, amplitude)))
        @test total isa Float64
        @test total ≈ total_merger_rate(build(_RQ_FLAT)) rtol = 1.0e-12
    end
end

@testitem "the amplitude is converted once per tuple" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    rate = GWDistributions._madau_dickinson_source_frame
    delayed = TimeDelayedMergerRate(rate, _RQ_DELAY, GWDistributions.gausslegendre(8), 20.0)
    params = _rq_amplitude(_RQ_FLAT, 17.0 * _RQ_RATE_UNIT)
    prepared = GWDistributions._prepare_rate(rate, params)
    @test prepared.local_merger_rate === 17.0
    # The nodes of a delayed rate all use the prepared formation rate.
    @test GWDistributions._prepare_rate(delayed, params).rate.formation_rate === prepared

    # Another tuple brings its own amplitude. Without one the amplitude is 1.
    other = _rq_amplitude(_RQ_FLAT, 34.0e-9us"Constants.Mpc^-3 * yr^-1")
    unit_params = Base.structdiff(_RQ_FLAT, (; local_merger_rate = nothing))
    for build in (_rq_direct, _rq_delayed)
        d = build(params)
        value = source_frame_distribution(d, 1.0, params)
        @test source_frame_distribution(d, 1.0, other) ≈ 2 * value
        @test source_frame_distribution(d, 1.0, unit_params) ≈ value / 17
        @test source_frame_distribution(d, 1.0, params) === value
        @test merger_rate(build(unit_params), 0.0) ≈ 1

        doubled = build(other)
        @test total_merger_rate(doubled) ≈ 2 * total_merger_rate(d)
        for z in (0.1, 0.5, 2.0)
            @test logpdf(doubled, z) ≈ logpdf(d, z)
        end
    end
end

@testitem "MadauDickinsonSourceFrame with quantity R₀" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    keyword(R₀) = MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, zpeak = 2.0, R₀)
    positional(R₀) = MadauDickinsonSourceFrame(2.7, 3.0, 2.0, R₀)
    for build in (keyword, positional)
        plain = build(17.0)
        for R₀ in _rq_rate_variants(17.0)
            sf = @inferred build(R₀)
            @test typeof(sf) === typeof(plain)
            @test sf.R₀ ≈ 17.0 rtol = 1.0e-12
            @test source_frame_distribution(sf, 1.2) ≈ source_frame_distribution(plain, 1.2)
        end
        @test build(17.0 * _RQ_RATE_UNIT) === plain
        for R₀ in _rq_wrong_rates(17.0)
            @test_throws DimensionError build(R₀)
        end
    end

    for value in (1 // 10, 2^53 + 1, 17.0f0)
        rate = Quantity(value, dimension(_RQ_RATE_UNIT))
        for R₀ in (rate, RealQuantity(rate))
            @test positional(R₀).R₀ === value
            @test keyword(R₀) === keyword(value)
        end
    end

    # Plain keywords are promoted together; plain positional arguments keep their types.
    promoted = MadauDickinsonSourceFrame(; γ = 3, κ = 3.0f0, zpeak = 2, R₀ = 17.0)
    @test promoted isa MadauDickinsonSourceFrame{Float64, Float64, Float64, Float64}
    kept = MadauDickinsonSourceFrame(3, 3.0f0, 2.0, 17)
    @test kept isa MadauDickinsonSourceFrame{Int, Float32, Float64, Int}
end

@testitem "local_merger_rate with the wrong dimensions" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    for amplitude in _rq_wrong_rates(17.0)
        params = _rq_amplitude(_RQ_FLAT, amplitude)
        @test_throws DimensionError _rq_direct(params)
        @test_throws DimensionError _rq_delayed(params)
        @test_throws DimensionError _rq_rate(1.0, params)
        @test_throws DimensionError source_frame_distribution(
            _rq_direct(_RQ_FLAT),
            1.0,
            params,
        )
    end
end

@testitem "quantity rates keep both rate conventions" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    R₀ = 17.0 * _RQ_RATE_UNIT
    d = _rq_direct(_rq_amplitude(_RQ_FLAT, R₀))
    sf = MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, zpeak = 2.0, R₀)

    # Gpc⁻³ yr⁻¹ for the `NamedTuple` rate, events s⁻¹ Mpc⁻³ for the source frame.
    @test source_frame_distribution(d, 0.0, d.params) ≈ 17.0
    @test source_frame_distribution(sf, 0.0) ≈
        ustrip(uconvert(us"Constants.Mpc^-3 * s^-1", R₀))

    # One factor 1e-9 for Mpc³ to Gpc³ and one Julian year.
    z = redshift_grid(d)
    c = Hubble.cosmology(_RQ_FLAT)
    volume = 4π .* Hubble.comoving_volume_element.(c, z)
    shape = madau_dickinson_rate.(z, 2.7, 3.0, 2.0)
    total = 1.0e-9 *
        17.0 /
        JULIAN_YEAR_SEC *
        GWDistributions._trapz(shape ./ (1 .+ z) .* volume, z)
    @test total_merger_rate(d) ≈ total rtol = 1.0e-9
    @test normalizer(RedshiftInterpolatedDistribution(sf, volume, z)) ≈ total rtol = 1.0e-9
end

@testitem "rate functions that return quantities are rejected" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    units = (
        _RQ_RATE_UNIT,
        uexpand(_RQ_RATE_UNIT),
        RealQuantity(_RQ_RATE_UNIT),
        RealQuantity(uexpand(_RQ_RATE_UNIT)),
        us"km/km",
        u"m/m",
        RealQuantity(u"m/m"),
    )
    z = [0.0, 0.5, 1.0]
    volume = [0.0, 1.0, 2.0]
    for unit in units
        options = (;
            params = _RQ_FLAT,
            source_frame_distribution = (z, params) -> (1 + z) * unit,
            maximum_redshift = 3.0,
            n_grid = 5,
        )
        direct() = RedshiftDistribution(; options...)
        delayed() = TimeDelayedRedshiftDistribution(;
            options...,
            time_delay_distribution = _RQ_DELAY,
        )
        tabulated() = RedshiftInterpolatedDistribution(UnitSourceFrame(unit), volume, z)
        for (build, message) in (
                (direct, "plain number in Gpc⁻³ yr⁻¹"),
                (delayed, "plain number in Gpc⁻³ yr⁻¹"),
                (tabulated, "plain number in events s⁻¹ Mpc⁻³"),
            )
            @test_throws ArgumentError build()
            @test_throws message build()
        end
    end
    plain = RedshiftInterpolatedDistribution(UnitSourceFrame(1.0), volume, z)
    @test plain.dist.y == volume
end

@testitem "ForwardDiff through a quantity merger rate" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    # The dual goes inside a `Quantity`: dual times `RealQuantity` is ambiguous.
    frame_rate(R₀) = source_frame_distribution(
        MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, zpeak = 2.0, R₀),
        1.0,
    )
    total(build) = x -> total_merger_rate(build(_rq_amplitude(_RQ_FLAT, x)))
    for f in (total(_rq_direct), total(_rq_delayed), frame_rate)
        slope = ForwardDiff.derivative(f, 17.0)
        @test slope ≈ f(17.0) / 17.0
        @test ForwardDiff.derivative(x -> f(x * _RQ_RATE_UNIT), 17.0) ≈ slope
        @test ForwardDiff.derivative(x -> f(uexpand(x * _RQ_RATE_UNIT)), 17.0) ≈ slope
    end
end

@testitem "Float32 and Int merger rates in other units" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    # In SI these rates are below the `Float32` range and are not integers.
    per_Mpc³ = dimension(us"Constants.Mpc^-3 * yr^-1")
    per_Myr = dimension(us"Constants.Gpc^-3 * Myr^-1")
    frame(R₀) = MadauDickinsonSourceFrame(; γ = 2.7, κ = 3.0, zpeak = 2.0, R₀)
    for (x, plain) in (
            (Quantity(17.0f-9, per_Mpc³), 1.0e9 * 17.0f-9),
            (Quantity(17.0f6, per_Myr), 17.0),
            (Quantity(17, per_Mpc³), 17.0e9),
            (Quantity(17_000_000, per_Myr), 17.0),
        )
        for R₀ in (x, RealQuantity(x))
            sf = @inferred frame(R₀)
            @test sf.R₀ isa Float64
            @test sf.R₀ ≈ plain rtol = 1.0e-12
            for build in (_rq_direct, _rq_delayed)
                d = build(_rq_amplitude(_RQ_FLAT, R₀))
                expected = build(_rq_amplitude(_RQ_FLAT, plain))
                @test total_merger_rate(d) ≈ total_merger_rate(expected)
            end
        end
    end
    @test frame(Quantity(17.0f-9, per_Mpc³)).R₀ ≈ 17 rtol = 1.0e-6

    # Duals keep the conversion factor.
    @test ForwardDiff.derivative(x -> frame(Quantity(x, per_Mpc³)).R₀, 17.0e-9) ≈ 1.0e9
end

@testitem "quantities in every field match the plain model" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    delayed(params, low, high) = madau_dickinson_time_delayed_redshift_distribution(;
        params,
        time_delay_distribution = PowerLawDelay(-1.0, low, high),
        maximum_redshift = 3.0,
        n_grid = 31,
    )
    primary = (α1 = 1.5, α2 = 4.0, λ0 = 0.55, λ1 = 0.25, βq = 1.2)
    masses = (
        m_break = 35.0,
        μ1 = 10.0,
        σ1 = 2.0,
        μ2 = 35.0,
        σ2 = 6.0,
        m1_low = 5.0,
        δm1 = 4.0,
        m_high = 120.0,
        m2_low = 4.0,
        δm2 = 3.0,
    )
    plain_masses = DefaultBBHMassPair(; primary..., masses...)
    Msun = us"Constants.M_sun"

    for plain_params in _RQ_MODELS
        plain = delayed(plain_params, 0.02, 13.0)
        symbolic = _rq_amplitude(
            _rq_symbolic(plain_params),
            17.0e-9us"Constants.Mpc^-3 * yr^-1",
        )
        expanded = _rq_amplitude(
            _rq_expanded(plain_params),
            uexpand(17.0us"Constants.Gpc^-3 * yr^-1"),
        )
        for (params, low, high, mass_quantities) in (
                (symbolic, 20.0us"Myr", 13.0us"Gyr", map(m -> m * Msun, masses)),
                (
                    expanded,
                    uexpand(20.0us"Myr"),
                    RealQuantity(13.0e3us"Myr"),
                    map(m -> uconvert(us"kg", uexpand(m * Msun)), masses),
                ),
            )
            d = delayed(params, low, high)
            @test d.params === params
            @test total_merger_rate(d) isa Float64
            @test total_merger_rate(d) ≈ total_merger_rate(plain)
            for z in (0.1, 0.5, 1.0, 2.5)
                @test logpdf(d, z) isa Float64
                @test logpdf(d, z) ≈ logpdf(plain, z)
            end
            @test cdf(d, 1.0) ≈ cdf(plain, 1.0)
            @test quantile(d, 0.4) ≈ quantile(plain, 0.4)
            samples = rand(MersenneTwister(1234), d, 20)
            @test samples isa Vector{Float64}
            @test samples ≈ rand(MersenneTwister(1234), plain, 20)

            pair = DefaultBBHMassPair(; primary..., mass_quantities...)
            for m in ((6.0, 5.0), (30.0, 20.0))
                @test logpdf(pair, m) isa Float64
                @test logpdf(pair, m) ≈ logpdf(plain_masses, m)
            end
            draws = map(rng -> rand(rng, pair), map(MersenneTwister, 1:10))
            @test draws ≈ map(rng -> rand(rng, plain_masses), map(MersenneTwister, 1:10))
        end
    end
end
