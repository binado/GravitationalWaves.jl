using TestItems

@testsnippet Setup_time_delayed begin
    using Hubble:
        comoving_volume_element,
        cosmology,
        FlatLCDM,
        lookback_time,
        redshift_at_lookback_time,
        solve
    using Distributions
    using DynamicQuantities: @us_str
    using ForwardDiff
    using QuadGK
    using Random

    const _TD_PARAMS = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
    const _TD_DELAY = PowerLawDelay(-1.0, 0.02, 13.0)
    _td_ψ(z, p) = rate_density(_madau(p), z)
    _td_rate(
        p;
        formation_rate = _madau(p),
        delay = _TD_DELAY,
        kwargs...,
    ) = DelayConvolvedRate(formation_rate, delay, cosmology(p); kwargs...)

    const _TD_W0WA = merge(_TD_PARAMS, (w0 = -0.9, wa = 0.2))
    _td_quantity(p) = merge(p, (H₀ = p.H₀ * us"km/s/Constants.Mpc",))

    # A custom rate that wraps another one through the public interface.
    struct DoubledRate{R <: AbstractRateDensity} <: AbstractRateDensity
        rate::R
    end
    GWDistributions.rate_density(r::DoubledRate, z::Real) = 2 * rate_density(r.rate, z)

    # Records the redshifts at which the formation rate is evaluated.
    struct RecordingRate{R <: AbstractRateDensity} <: AbstractRateDensity
        rate::R
        redshifts::Vector{Float64}
    end
    function GWDistributions.rate_density(r::RecordingRate, z::Real)
        push!(r.redshifts, z)
        return rate_density(r.rate, z)
    end

    _td_table(p; delay = _TD_DELAY, n_grid = 13) = RedshiftDistribution(
        _td_rate(p; delay),
        cosmology(p);
        maximum_redshift = 3.0,
        n_grid,
    )

    # The table ordinates rebuilt from the pointwise rate.
    function _td_pointwise_table(d)
        z = redshift_grid(d)
        dVc = 4π .* comoving_volume_element(solve(d.cosmology; grid = z))
        return rate_density.(Ref(d), z) ./ (1 .+ z) .* dVc
    end
end

@testitem "DelayConvolvedRate density" setup = [Common, Setup_time_delayed] begin
    model = _td_rate(_TD_PARAMS)
    @test model isa AbstractRateDensity
    @test rate_density(model, 0.0) ≈ _td_ψ(0.0, _TD_PARAMS)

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
        @test rate_density(model, z) ≈ expected rtol = 1.0e-8
    end
end

@testitem "RedshiftDistribution with DelayConvolvedRate" setup = [
    Common,
    Setup_time_delayed,
] begin
    model = _td_rate(_TD_PARAMS)
    d = RedshiftDistribution(
        model,
        cosmology(_TD_PARAMS);
        maximum_redshift = 3.0,
        n_grid = 61,
    )
    @test d isa RedshiftDistribution{<:DelayConvolvedRate}
    @test rate_density(d, 0.0) ≈ _TD_PARAMS.R₀
    @test rate_density(d, 1.0) == rate_density(model, 1.0)
    @test rate_density(d, 1.0) != _td_ψ(1.0, _TD_PARAMS)
    @test observer_merger_rate(d) > 0
    @test cdf(d, quantile(d, 0.6)) ≈ 0.6 atol = 1.0e-12
    @test all(s -> insupport(d, s), rand(MersenneTwister(2), d, 20))
end

@testitem "the delay normalization is computed at construction" setup = [
    Common,
    Setup_time_delayed,
] begin
    formation_rate = RecordingRate(_madau(_TD_PARAMS), Float64[])
    model = _td_rate(_TD_PARAMS; formation_rate, n_delay_nodes = 8)
    # `ψ(0)` and the integral at zero redshift.
    @test length(formation_rate.redshifts) == 1 + 8
    empty!(formation_rate.redshifts)
    rate_density.(model, [0.1, 0.5, 1.0])
    @test length(formation_rate.redshifts) == 3 * 8
end

@testitem "wrapped rates keep the cosmology of the delay" setup = [
    Common,
    Setup_time_delayed,
] begin
    # Differs from the default test cosmology by enough to change the delayed rate.
    c = FlatLCDM(90.0, 0.30966)
    delayed = DelayConvolvedRate(_madau(_TD_PARAMS), _TD_DELAY, c)
    @test !isapprox(
        rate_density(delayed, 1.0),
        rate_density(_td_rate(_TD_PARAMS), 1.0);
        rtol = 0.01,
    )
    window = (; maximum_redshift = 3.0, n_grid = 13)
    d = RedshiftDistribution(delayed, c; window...)
    doubled = RedshiftDistribution(DoubledRate(delayed), c; window...)
    z = [0.0, 0.5, 1.0]
    @test rate_density.(doubled, z) == 2 .* rate_density.(delayed, z)
    @test observer_merger_rate(doubled) ≈ 2 * observer_merger_rate(d)
    @test logpdf.(doubled, z) ≈ logpdf.(d, z)
end

@testitem "delayed table matches the pointwise rate" setup = [
    Common,
    Setup_time_delayed,
] begin
    for plain_params in (_TD_PARAMS, _TD_W0WA)
        for params in (plain_params, _td_quantity(plain_params))
            d = _td_table(params)
            @test d.dist.y ≈ _td_pointwise_table(d)
            @test rate_density.(Ref(d), redshift_grid(d)) ==
                rate_density.(_td_rate(params), redshift_grid(d))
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
    f(α) = rate_density(_td_rate(_TD_PARAMS; delay = PowerLawDelay(α, 0.02, 13.0)), 1.0)
    g = ForwardDiff.derivative(f, -1.0)
    @test isfinite(g)
    @test g ≈ ForwardDiff.derivative(f, -1.0 + 1.0e-4) rtol = 1.0e-2

    h(Ωₘ) = rate_density(_td_rate(merge(_TD_PARAMS, (; Ωₘ))), 1.0)
    @test isfinite(ForwardDiff.derivative(h, 0.31))
end
