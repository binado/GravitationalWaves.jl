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

    const _RQ_OBSERVABLES = (
        (luminosity_distance, us"Constants.Mpc"),
        (gw_luminosity_distance, us"Constants.Mpc"),
        (differential_comoving_volume, us"Constants.Mpc^3"),
    )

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
end

@testitem "quantity H₀ gives observables symbolic units" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    function check_observables(params, plain_params)
        for build in (_rq_direct, _rq_delayed)
            d, plain = build(params), build(plain_params)
            @test d.luminosity_distance_grid isa Vector{Float64}
            @test d.differential_comoving_volume_grid isa Vector{Float64}
            # The left edge, a node, off the nodes, and clamped on both sides.
            for (observable, units) in _RQ_OBSERVABLES, z in (0.0, 0.5, 1.234, -1.0, 20.0)
                value = @inferred observable(d, z)
                expected = @inferred observable(plain, z)
                @test value isa Quantity{Float64}
                @test dimension(value) == dimension(units)
                @test expected isa Float64
                @test ustrip(value) ≈ expected
            end
            @test @inferred(distance_ratio(d, 0.5)) === 1.0
        end
    end

    for plain_params in _RQ_MODELS
        check_observables(_rq_symbolic(plain_params), plain_params)
        check_observables(_rq_expanded(plain_params), plain_params)
    end
    real_H₀ = RealQuantity(uexpand(_RQ_FLAT.H₀ * _RQ_KM_S_MPC))
    check_observables(_rq_with(_RQ_FLAT, real_H₀), _RQ_FLAT)
end

@testitem "quantity H₀ observables match Hubble" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    all_sky_volume(c, z) = 4π * Hubble.comoving_volume_element(c, z)
    pairs_with_hubble = (
        (luminosity_distance, Hubble.luminosity_distance),
        (differential_comoving_volume, all_sky_volume),
    )

    for plain_params in _RQ_MODELS, minimum_redshift in (0.0, 0.5)
        params = _rq_symbolic(plain_params)
        d = _rq_direct(params; minimum_redshift)
        c = Hubble.cosmology(params)
        z = redshift_grid(d)
        for (observable, reference) in pairs_with_hubble
            nodes = [ustrip(reference(c, zi)) for zi in z]
            @test all(isapprox.(ustrip.(observable.(d, z)), nodes; rtol = 1.0e-8))
            # Between nodes the table is linear, so the reference is the mean of Hubble's
            # node values and not Hubble at the midpoint.
            midpoints = (z[1:(end - 1)] .+ z[2:end]) ./ 2
            expected = (nodes[1:(end - 1)] .+ nodes[2:end]) ./ 2
            actual = ustrip.(observable.(d, midpoints))
            @test all(isapprox.(actual, expected; rtol = 1.0e-8))
            @test observable(d, minimum_redshift - 0.1) == observable(d, first(z))
            @test observable(d, last(z) + 1) == observable(d, last(z))
        end
    end

    d = _rq_direct(_rq_symbolic(_RQ_FLAT))
    @test iszero(ustrip(luminosity_distance(d, 0.0)))
    @test iszero(ustrip(differential_comoving_volume(d, 0.0)))
end

@testitem "quantity H₀ with modified propagation" setup = [
    Common,
    Setup_redshift_quantities,
] begin
    params = merge(_rq_symbolic(_RQ_FLAT), (; xi_0 = 0.8, xi_n = 1.5))
    d = _rq_direct(params)
    c = Hubble.cosmology(params)
    ratio(z) = 0.8 + (1 - 0.8) * (1 + z)^(-1.5)
    # The distance clamps at the last node, the ratio uses the requested redshift.
    for (z, z_table) in ((1.0, 1.0), (5.0, 3.0))
        @test @inferred(distance_ratio(d, z)) isa Float64
        @test distance_ratio(d, z) ≈ ratio(z)
        gw = @inferred gw_luminosity_distance(d, z)
        @test dimension(gw) == dimension(us"Constants.Mpc")
        @test ustrip(gw) ≈
            ustrip(Hubble.luminosity_distance(c, z_table)) * ratio(z) rtol = 1.0e-8
    end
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
    # The flat model inverts lookback time in closed form, the others by Newton iteration.
    flat, others... = GWDistributions._numeric_cosmology.(_rq_symbolic.(_RQ_MODELS))
    @test flat isa Hubble.FlatLCDM
    @test all(c -> !(c isa Hubble.FlatLCDM), others)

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
    h, z = _RQ_FLAT.H₀, 1.234
    # The dual goes inside a `Quantity`: dual times `RealQuantity` is ambiguous.
    in_H₀(f, params) = ForwardDiff.derivative(x -> f(_rq_with(params, x * _RQ_KM_S_MPC)), h)
    in_plain_H₀(f, params) = ForwardDiff.derivative(x -> f(_rq_with(params, x)), h)

    for plain_params in _RQ_MODELS
        d, plain = _rq_direct(_rq_symbolic(plain_params)), _rq_direct(plain_params)
        # Distances scale as 1/H₀ and volumes as its cube.
        for ((observable, _), power) in zip(_RQ_OBSERVABLES, (1, 1, 3))
            stripped(params) = ustrip(observable(_rq_direct(params), z))
            unitless(params) = observable(_rq_direct(params), z)
            slope = in_H₀(stripped, plain_params)
            @test slope ≈ in_plain_H₀(unitless, plain_params)
            @test slope ≈ -power * observable(plain, z) / h

            slope_z = ForwardDiff.derivative(x -> ustrip(observable(d, x)), z)
            @test slope_z ≈ ForwardDiff.derivative(x -> observable(plain, x), z)
            @test slope_z > 0
        end

        rate(params) = _rq_rate(1.0, params)
        slope = in_H₀(rate, plain_params)
        @test slope ≈ in_plain_H₀(rate, plain_params)
        @test !iszero(slope)
    end
end
