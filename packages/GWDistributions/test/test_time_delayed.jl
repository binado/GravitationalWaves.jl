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

    const _TD_PARAMS = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
    const _TD_DELAY = PowerLawDelay(-1.0, 0.02, 13.0)
    _td_ψ(z, p) = rate_density(MadauDickinson(), z, p)

    const _TD_W0WA = merge(_TD_PARAMS, (w0 = -0.9, wa = 0.2))
    _td_quantity(p) = merge(p, (H₀ = p.H₀ * us"km/s/Constants.Mpc",))

    # Track zero-redshift evaluations separately from quadrature nodes.
    struct RecordingRate <: AbstractRateDensity
        prepared::Vector{NamedTuple}
        received::Vector{NamedTuple}
        redshifts::Vector{Float64}
    end
    RecordingRate() = RecordingRate(NamedTuple[], NamedTuple[], Float64[])
    function GWDistributions._prepare_rate(r::RecordingRate, params)
        push!(r.prepared, params)
        return r
    end
    function GWDistributions.rate_density(r::RecordingRate, z::Real, params)
        push!(r.received, params)
        push!(r.redshifts, z)
        return _td_ψ(z, params)
    end

    _td_table(
        params;
        formation_rate = MadauDickinson(),
        delay = _TD_DELAY,
        minimum_redshift = 0.0,
        n_grid = 13,
    ) = RedshiftDistribution(
        DelayConvolvedRate(formation_rate, delay);
        params,
        minimum_redshift,
        maximum_redshift = 3.0,
        n_grid,
    )

    # The table ordinates rebuilt from the pointwise rate.
    function _td_pointwise_table(d)
        z = redshift_grid(d)
        dVc = 4π .* comoving_volume_element(solve(ustrip(cosmology(d.params)); grid = z))
        return merger_rate_density.(Ref(d), z) ./ (1 .+ z) .* dVc
    end
end

@testitem "DelayConvolvedRate density" setup = [Common, Setup_time_delayed] begin
    model = DelayConvolvedRate(MadauDickinson(), _TD_DELAY)
    @test model isa AbstractRateDensity
    @test rate_density(model, 0.0, _TD_PARAMS) ≈ _td_ψ(0.0, _TD_PARAMS)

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
        @test rate_density(model, z, _TD_PARAMS) ≈ expected rtol = 1.0e-8
    end
end

@testitem "RedshiftDistribution with DelayConvolvedRate" setup = [
    Common,
    Setup_time_delayed,
] begin
    model = DelayConvolvedRate(MadauDickinson(), _TD_DELAY)
    d = RedshiftDistribution(
        model;
        params = _TD_PARAMS,
        maximum_redshift = 3.0,
        n_grid = 61,
    )
    @test d isa RedshiftDistribution{<:DelayConvolvedRate}
    @test merger_rate_density(d, 0.0) ≈ _TD_PARAMS.R₀
    @test merger_rate_density(d, 1.0) ≈ rate_density(model, 1.0, _TD_PARAMS)
    @test rate_density(d, 1.0, _TD_PARAMS) == merger_rate_density(d, 1.0)
    # The distribution accessor returns the formation rate.
    @test formation_rate_density(d, 1.0, _TD_PARAMS) == _td_ψ(1.0, _TD_PARAMS)
    @test formation_rate_density(d, 1.0, _TD_PARAMS) != merger_rate_density(d, 1.0)
    @test observer_merger_rate(d) > 0
    @test cdf(d, quantile(d, 0.6)) ≈ 0.6 atol = 1.0e-12
    @test all(s -> insupport(d, s), rand(MersenneTwister(2), d, 20))
    d2 = _td_table(_TD_PARAMS; formation_rate = RecordingRate(), n_grid = 61)
    @test normalizer(d2) == normalizer(d)
end

@testitem "delayed table prepares the rate once" setup = [Common, Setup_time_delayed] begin
    for plain_params in (_TD_PARAMS, _TD_W0WA)
        params = _td_quantity(plain_params)

        # One evaluation is `ψ(0)`, the normalizing integral and the integral at `z`.
        standalone = RecordingRate()
        rate_density(DelayConvolvedRate(standalone, _TD_DELAY), 1.0, params)
        @test only(standalone.prepared) === params
        @test count(iszero, standalone.redshifts) == 1
        @test length(standalone.received) == 1 + 2 * 48

        # A grid starting at zero reuses the normalizing integral at its first node.
        for n_grid in (2, 3, 13), minimum_redshift in (0.0, 0.1)
            formation_rate = RecordingRate()
            d = _td_table(params; formation_rate, minimum_redshift, n_grid)
            integrals = n_grid + !iszero(minimum_redshift)
            @test count(iszero, formation_rate.redshifts) == 1
            @test length(formation_rate.received) == 1 + integrals * 48
            @test only(formation_rate.prepared) === params
            @test all(p -> p === params, formation_rate.received)
            @test d.params === params
            @test d.source_frame.formation_rate === formation_rate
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
            @test merger_rate_density.(Ref(d), redshift_grid(d)) ==
                rate_density.(
                    DelayConvolvedRate(MadauDickinson(), _TD_DELAY),
                    redshift_grid(d),
                    Ref(params),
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
    f(α) = rate_density(
        DelayConvolvedRate(MadauDickinson(), PowerLawDelay(α, 0.02, 13.0)),
        1.0,
        _TD_PARAMS,
    )
    g = ForwardDiff.derivative(f, -1.0)
    @test isfinite(g)
    @test g ≈ ForwardDiff.derivative(f, -1.0 + 1.0e-4) rtol = 1.0e-2

    h(Ωₘ) = rate_density(
        DelayConvolvedRate(MadauDickinson(), _TD_DELAY),
        1.0,
        merge(_TD_PARAMS, (; Ωₘ)),
    )
    @test isfinite(ForwardDiff.derivative(h, 0.31))
end
