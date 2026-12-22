using TestItems

@testsnippet Setup_redshift_quantities begin
    import Hubble
    using Distributions
    using DynamicQuantities:
        @u_str,
        @us_str,
        DimensionError,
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
