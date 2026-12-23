using TestItems

@testsnippet Setup_rate_grid begin
    import Hubble
    using Hubble: BackgroundSolver, cosmology, solve
    using DynamicQuantities: @us_str
    using FastGaussQuadrature: gausslegendre
    using ForwardDiff
    using QuadGK: quadgk

    const _RG_PARAMS = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0, R₀ = 17.0)
    const _RG_QUANTITIES = merge(
        _RG_PARAMS,
        (H₀ = 67.66us"km/s/Constants.Mpc", R₀ = 17.0e-9us"Constants.Mpc^-3 * yr^-1"),
    )
    const _RG_DELAY = PowerLawDelay(-1.0, 0.02, 13.0)

    # Counts how often it is prepared.
    struct CountedRate <: AbstractSourceFrameDensity
        prepared::Base.RefValue{Int}
    end
    CountedRate() = CountedRate(Ref(0))
    function GWDistributions._prepare_rate(r::CountedRate, params)
        r.prepared[] += 1
        return r
    end
    GWDistributions.source_frame_density(::CountedRate, z::Real, params) = 20.0 *
        (1 + z)^params.γ

    struct QuantityRate <: AbstractSourceFrameDensity end
    GWDistributions.source_frame_density(::QuantityRate, z::Real, params) = (1 + z) *
        us"Constants.Gpc^-3 * yr^-1"

    # Gauss–Legendre nodes in the scale factor, with weights for dz.
    function _rg_nodes(lo, hi, n)
        x, w = gausslegendre(n)
        a_lo, a_hi = 1 / (1 + hi), 1 / (1 + lo)
        a = @. (a_lo + a_hi) / 2 + (a_hi - a_lo) / 2 * x
        z = @. 1 / a - 1
        weights = @. (a_hi - a_lo) / 2 * w / a^2
        return reverse(z), reverse(weights)
    end
end

@testitem "vector source_frame_density matches scalar calls" setup = [
    Common,
    Setup_rate_grid,
] begin
    z = [1.0, 0.0, 0.3, 4.0]
    for model in (
            MadauDickinson(),
            TimeDelayed(MadauDickinson(), _RG_DELAY),
            CountedRate(),
            TimeDelayed(CountedRate(), _RG_DELAY),
        ), params in (_RG_PARAMS, _RG_QUANTITIES)
        rate = @inferred source_frame_density(model, z, params)
        @test rate isa Vector{Float64}
        @test rate == [source_frame_density(model, zᵢ, params) for zᵢ in z]
    end

    for model in (MadauDickinson(), TimeDelayed(MadauDickinson(), _RG_DELAY), CountedRate())
        with_γ(γ) = merge(_RG_PARAMS, (; γ))
        vector = ForwardDiff.derivative(γ -> source_frame_density(model, z, with_γ(γ)), 2.7)
        scalar = [
            ForwardDiff.derivative(γ -> source_frame_density(model, zᵢ, with_γ(γ)), 2.7)
            for zᵢ in z
        ]
        @test vector ≈ scalar
        @test any(!iszero, vector)
    end
end

@testitem "vector source_frame_density prepares once" setup = [
    Common,
    Setup_rate_grid,
] begin
    z = [0.1, 0.5, 1.0, 2.0]
    direct, formation = CountedRate(), CountedRate()
    source_frame_density(direct, z, _RG_PARAMS)
    @test direct.prepared[] == 1
    source_frame_density(TimeDelayed(formation, _RG_DELAY), z, _RG_PARAMS)
    @test formation.prepared[] == 1

    @test_throws ArgumentError source_frame_density(QuantityRate(), z, _RG_PARAMS)
end

@testitem "total_merger_rate from a CosmologySolution" setup = [
    Common,
    Setup_rate_grid,
] begin
    lo, hi = 0.1, 2.0
    z, weights = _rg_nodes(lo, hi, 24)
    for extra in ((;), (; Ωₖ = 0.05), (; w0 = -0.9, wa = 0.2))
        params = merge(_RG_PARAMS, extra)
        c = cosmology(params)
        rate = source_frame_density(MadauDickinson(), z, params)
        total = @inferred total_merger_rate(solve(c; grid = z), weights, rate)
        @test total ≈ total_merger_rate(z, weights, rate, c) rtol = 1.0e-10

        # Independent integral of ψ/(1+z) · 4π (c/H₀) d_M²/E, with the units written out.
        reference, _ = quadgk(lo, hi; rtol = 1.0e-10) do x
            d_M = Hubble.luminosity_distance(c, x) / (1 + x)
            volume_gpc3 = 4π * (299792.458 / 67.66) * d_M^2 / Hubble.E(c, x) / 1.0e9
            return madau_dickinson_rate(x, 2.7, 3.0, 2.0, 17.0) / (1 + x) * volume_gpc3
        end
        @test total ≈ reference / (365.25 * 86400) rtol = 1.0e-8

        quantity = merge(_RG_QUANTITIES, extra)
        sol = solve(cosmology(quantity); grid = z)
        unitful = @inferred total_merger_rate(
            sol,
            weights,
            source_frame_density(MadauDickinson(), z, quantity),
        )
        @test unitful isa Float64
        @test unitful ≈ total rtol = 1.0e-12
        @test iszero(total_merger_rate(sol, weights, zero(rate)))
    end
end

@testitem "total_merger_rate from a CosmologySolution preserves AD" setup = [
    Common,
    Setup_rate_grid,
] begin
    z, weights = _rg_nodes(0.1, 2.0, 24)
    params(v) = merge(_RG_PARAMS, (H₀ = v[1], Ωₘ = v[2], γ = v[3]))
    rate(p) = source_frame_density(MadauDickinson(), z, p)
    from_solution(v) = total_merger_rate(
        solve(cosmology(params(v)); grid = z),
        weights,
        rate(params(v)),
    )
    from_cosmology(v) = total_merger_rate(z, weights, rate(params(v)), cosmology(params(v)))
    x = [67.66, 0.30966, 2.7]
    gradient = ForwardDiff.gradient(from_solution, x)
    @test all(!iszero, gradient)
    @test gradient ≈ ForwardDiff.gradient(from_cosmology, x) rtol = 1.0e-8
    # The rate scales as H₀⁻³.
    @test gradient[1] ≈ -3 * from_solution(x) / x[1] rtol = 1.0e-10
end

@testitem "total_merger_rate rejects bad inputs" setup = [Common, Setup_rate_grid] begin
    z, weights = _rg_nodes(0.1, 2.0, 4)
    c = cosmology(_RG_PARAMS)
    sol = solve(c; grid = z)
    rate = source_frame_density(MadauDickinson(), z, _RG_PARAMS)
    # Length-one vectors would otherwise broadcast.
    for n in (1, 3)
        @test_throws DimensionMismatch total_merger_rate(sol, weights[1:n], rate)
        @test_throws DimensionMismatch total_merger_rate(sol, weights, rate[1:n])
        @test_throws DimensionMismatch total_merger_rate(z, weights[1:n], rate, c)
        @test_throws DimensionMismatch total_merger_rate(z, weights, rate[1:n], c)
    end
    no_distance = solve(c, BackgroundSolver(; distance = false); grid = z)
    @test_throws ArgumentError total_merger_rate(no_distance, weights, rate)
end
