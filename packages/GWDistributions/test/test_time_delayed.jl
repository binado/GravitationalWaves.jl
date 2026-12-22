using TestItems

@testsnippet Setup_time_delayed begin
    using Hubble:
        comoving_volume_element,
        cosmology,
        lookback_time,
        redshift_at_lookback_time,
        solve
    using Distributions
    using DynamicQuantities: @us_str, ustrip
    using ForwardDiff
    using QuadGK
    using Random

    const _TD_PARAMS = (
        H₀ = 67.66,
        Ωₘ = 0.30966,
        γ = 2.7,
        κ = 3.0,
        z_peak = 2.0,
        local_merger_rate = 17.0,
    )
    const _TD_DELAY = PowerLawDelay(-1.0, 0.02, 13.0)
    _td_ψ(z, p) = GWDistributions._madau_dickinson_source_frame(z, p)

    const _TD_W0WA = merge(_TD_PARAMS, (w0 = -0.9, wa = 0.2))
    _td_quantity(p) = merge(p, (H₀ = p.H₀ * us"km/s/Constants.Mpc",))

    # Track zero-redshift evaluations separately from quadrature nodes.
    struct RecordingRate
        received::Vector{Any}
        redshifts::Vector{Float64}
    end
    RecordingRate() = RecordingRate([], Float64[])
    function (r::RecordingRate)(z, params)
        push!(r.received, params)
        push!(r.redshifts, z)
        return _td_ψ(z, params)
    end

    _td_table(
        params;
        formation_rate = _td_ψ,
        delay = _TD_DELAY,
        minimum_redshift = 0.0,
        n_grid = 13,
    ) = TimeDelayedRedshiftDistribution(;
        params,
        source_frame_distribution = formation_rate,
        time_delay_distribution = delay,
        minimum_redshift,
        maximum_redshift = 3.0,
        n_grid,
    )

    # The table ordinates rebuilt from the pointwise rate.
    function _td_pointwise_table(d)
        z = redshift_grid(d)
        dVc = 4π .* comoving_volume_element(solve(ustrip(cosmology(d.params)); grid = z))
        return merger_rate.(Ref(d), z) ./ (1 .+ z) .* dVc
    end
end

@testitem "time_delayed_merger_rate" setup = [Common, Setup_time_delayed] begin
    kw = (; formation_rate = _td_ψ, delay = _TD_DELAY)
    @test time_delayed_merger_rate(0.0, _TD_PARAMS; kw...) ≈ _td_ψ(0.0, _TD_PARAMS)

    # Reference: adaptive quadrature of the convolution in τ.
    c = cosmology(_TD_PARAMS)
    t_cut = lookback_time(c, 20.0)
    function convolution(z)
        t = lookback_time(c, z)
        upper = min(13.0, t_cut - t)
        val, _ = quadgk(0.02, upper; rtol = 1.0e-12) do τ
            exp(logpdf(_TD_DELAY, τ)) *
                _td_ψ(redshift_at_lookback_time(c, t + τ), _TD_PARAMS)
        end
        return val
    end
    for z in (0.3, 1.0, 3.0)
        expected = convolution(z) / convolution(0.0) * _td_ψ(0.0, _TD_PARAMS)
        @test time_delayed_merger_rate(z, _TD_PARAMS; kw...) ≈ expected rtol = 1.0e-8
    end
end

@testitem "TimeDelayedRedshiftDistribution" setup = [Common, Setup_time_delayed] begin
    d = madau_dickinson_time_delayed_redshift_distribution(;
        params = _TD_PARAMS,
        time_delay_distribution = _TD_DELAY,
        maximum_redshift = 3.0,
        n_grid = 61,
    )
    @test d isa TimeDelayedRedshiftDistribution
    @test d isa RedshiftDistribution
    @test merger_rate(d, 0.0) ≈ _TD_PARAMS.local_merger_rate
    @test merger_rate(d, 1.0) ≈
        time_delayed_merger_rate(1.0, _TD_PARAMS; formation_rate = _td_ψ, delay = _TD_DELAY)
    # The accessor returns the formation rate, not the delayed rate.
    @test source_frame_distribution(d, 1.0, _TD_PARAMS) == _td_ψ(1.0, _TD_PARAMS)
    @test total_merger_rate(d) > 0
    @test cdf(d, quantile(d, 0.6)) ≈ 0.6 atol = 1.0e-12
    @test all(s -> insupport(d, s), rand(MersenneTwister(2), d, 20))
    # A direct keyword constructor is equivalent.
    d2 = TimeDelayedRedshiftDistribution(;
        params = _TD_PARAMS,
        source_frame_distribution = _td_ψ,
        time_delay_distribution = _TD_DELAY,
        maximum_redshift = 3.0,
        n_grid = 61,
    )
    @test normalizer(d2) == normalizer(d)
end

@testitem "delayed table prepares the rate once" setup = [Common, Setup_time_delayed] begin
    for plain_params in (_TD_PARAMS, _TD_W0WA)
        params = _td_quantity(plain_params)

        # One evaluation is `ψ(0)`, the normalizing integral and the integral at `z`.
        standalone = RecordingRate()
        time_delayed_merger_rate(
            1.0,
            params;
            formation_rate = standalone,
            delay = _TD_DELAY,
        )
        @test count(iszero, standalone.redshifts) == 1
        @test length(standalone.received) == 1 + 2 * 48

        # A grid starting at zero reuses the normalizing integral at its first node.
        for n_grid in (2, 3, 13), minimum_redshift in (0.0, 0.1)
            formation_rate = RecordingRate()
            d = _td_table(params; formation_rate, minimum_redshift, n_grid)
            integrals = n_grid + !iszero(minimum_redshift)
            @test count(iszero, formation_rate.redshifts) == 1
            @test length(formation_rate.received) == 1 + integrals * 48
            # The callback gets the original tuple, with the quantity `H₀`.
            @test all(p -> p === params, formation_rate.received)
            @test d.params === params
            @test d.merger_rate_fn isa TimeDelayedMergerRate
            @test d.merger_rate_fn.formation_rate === formation_rate
        end
    end
end

@testitem "delayed table matches the pointwise rate" setup = [
    Common,
    Setup_time_delayed,
] begin
    for plain_params in (_TD_PARAMS, _TD_W0WA)
        for params in (plain_params, _td_quantity(plain_params))
            d = _td_table(params)
            @test d.dist.y ≈ _td_pointwise_table(d)
            @test merger_rate.(Ref(d), redshift_grid(d)) ==
                time_delayed_merger_rate.(
                    redshift_grid(d),
                    Ref(params);
                    formation_rate = _td_ψ,
                    delay = _TD_DELAY,
                )
        end

        with_H₀(h) = _td_table(merge(plain_params, (H₀ = h,)))
        with_quantity_H₀(h) = _td_table(_td_quantity(merge(plain_params, (H₀ = h,))))
        with_Ωₘ(Ωₘ) = _td_table(merge(plain_params, (Ωₘ = Ωₘ,)))
        with_slope(α) = _td_table(plain_params; delay = PowerLawDelay(α, 0.02, 13.0))
        for (build, x) in (
                (with_H₀, plain_params.H₀),
                (with_quantity_H₀, plain_params.H₀),
                (with_Ωₘ, plain_params.Ωₘ),
                (with_slope, -0.5),
            )
            table = ForwardDiff.derivative(v -> build(v).dist.y, x)
            @test all(isfinite, table)
            @test !iszero(table)
            @test table ≈ ForwardDiff.derivative(v -> _td_pointwise_table(build(v)), x)
        end
    end
end

@testitem "time-delayed AD" setup = [Common, Setup_time_delayed] begin
    # Derivative in the delay slope at α = -1 is finite.
    f = α -> time_delayed_merger_rate(
        1.0,
        _TD_PARAMS;
        formation_rate = _td_ψ,
        delay = PowerLawDelay(α, 0.02, 13.0),
    )
    g = ForwardDiff.derivative(f, -1.0)
    @test isfinite(g)
    @test g ≈ ForwardDiff.derivative(f, -1.0 + 1.0e-4) rtol = 1.0e-2

    h = Ωₘ -> time_delayed_merger_rate(
        1.0,
        merge(_TD_PARAMS, (Ωₘ = Ωₘ,));
        formation_rate = _td_ψ,
        delay = _TD_DELAY,
    )
    @test isfinite(ForwardDiff.derivative(h, 0.31))
end
