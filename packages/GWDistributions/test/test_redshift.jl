using TestItems

@testsnippet Setup_redshift begin
    using Hubble: cosmology, comoving_volume_element
    using Distributions
    using ForwardDiff
    using Random

    const _RS_PARAMS = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0, R₀ = 17.0)
end

@testitem "madau_dickinson_rate" setup = [Common, Setup_redshift] begin
    γ, κ, z_peak = 2.7, 3.0, 2.0
    @test madau_dickinson_rate(0.0, γ, κ, z_peak) ≈ 1.0
    @test madau_dickinson_rate(0.0, γ, κ, z_peak, 17.0) ≈ 17.0
    for z in (0.5, 2.0, 3.0)
        by_hand = (1 + (1 + z_peak)^(-(γ + κ))) *
            (1 + z)^γ /
            (1 + ((1 + z) / (1 + z_peak))^(γ + κ))
        @test madau_dickinson_rate(z, γ, κ, z_peak) ≈ by_hand
    end
end

@testitem "RedshiftDistribution table" setup = [Common, Setup_redshift] begin
    d = @inferred RedshiftDistribution(
        MadauDickinson();
        params = _RS_PARAMS,
        maximum_redshift = 2.0,
        n_grid = 101,
    )
    c = cosmology(_RS_PARAMS)
    z = collect(range(0.0, 2.0; length = 101))
    @test redshift_grid(d) == z
    @test length(redshift_grid(d)) == 101
    @test minimum(d) == 0.0 && maximum(d) == 2.0

    # Hand-built table: ψ(z)/(1+z) · dV_c/dz with dV_c/dz = 4π · (c/H₀) d_c² / E.
    dvc = @. 4π * comoving_volume_element(c, z)
    ψ = madau_dickinson_rate.(z, 2.7, 3.0, 2.0, 17.0)
    y = @. ψ / (1 + z) * dvc
    @test d.dist.y ≈ y rtol = 1.0e-9
    @test normalizer(d) === GWDistributions._trapz(d.dist.y, z)
    @test total_merger_rate(d) ≈
        1.0e-9 * GWDistributions._trapz(y, z) / JULIAN_YEAR_SEC rtol = 1.0e-9

    # Quadrature version over the same nodes agrees up to the trapezoid weights.
    nodes = collect(range(0.0, 2.0; length = 4001))
    weights = fill(nodes[2] - nodes[1], length(nodes))
    weights[[1, end]] ./= 2
    quad = total_merger_rate(
        nodes,
        weights,
        madau_dickinson_rate.(nodes, 2.7, 3.0, 2.0, 17.0),
        c,
    )
    @test quad ≈ total_merger_rate(d) rtol = 1.0e-4

    @test merger_rate(d, 1.3) == madau_dickinson_rate(1.3, 2.7, 3.0, 2.0, 17.0)
    @test source_frame_density(d, 1.3, _RS_PARAMS) == merger_rate(d, 1.3)
    @test d isa RedshiftDistribution{MadauDickinson}
    @test_throws "R₀" RedshiftDistribution(
        MadauDickinson();
        params = merge(_RS_PARAMS, (; local_merger_rate = 17.0)),
    )

    # Support behaviour.
    @test isfinite(logpdf(d, 0.5))
    @test logpdf(d, -0.1) == -Inf
    @test logpdf(d, 2.1) == -Inf
    @test cdf(d, quantile(d, 0.3)) ≈ 0.3 atol = 1.0e-12
    samples = rand(MersenneTwister(1234), d, 100)
    @test all(s -> insupport(d, s), samples)
end

@testitem "distance_ratio" setup = [Common, Setup_redshift] begin
    build(params) = RedshiftDistribution(
        MadauDickinson();
        params,
        maximum_redshift = 2.0,
        n_grid = 11,
    )
    # Without Ξ₀ the GW distance is the EM distance.
    @test distance_ratio(build(_RS_PARAMS), 1.0) == 1.0

    dm = build(merge(_RS_PARAMS, (Ξ₀ = 0.8, Ξₙ = 1.5)))
    @test distance_ratio(dm, 1.0) ≈ 0.8 + (1 - 0.8) * (1 + 1.0)^(-1.5)
    @test_throws "use `Ξ₀` and `Ξₙ`" build(merge(_RS_PARAMS, (xi_0 = 0.8, xi_n = 1.5)))
    # Ξ₀ = 1 is GR propagation.
    dgr = build(merge(_RS_PARAMS, (Ξ₀ = 1.0, Ξₙ = 2.0)))
    @test distance_ratio(dgr, 1.7) ≈ 1.0
end

@testitem "RedshiftDistribution with w0waCDM" setup = [Common, Setup_redshift] begin
    p = merge(_RS_PARAMS, (w0 = -0.9, wa = 0.1))
    d = RedshiftDistribution(
        MadauDickinson();
        params = p,
        maximum_redshift = 2.0,
        n_grid = 51,
    )
    @test isfinite(normalizer(d))
    @test isfinite(logpdf(d, 1.0))
end

@testitem "RedshiftDistribution preserves AD" setup = [Common, Setup_redshift] begin
    f = Ωₘ -> begin
        p = (H₀ = 67.66, Ωₘ = Ωₘ, γ = 2.7, κ = 3.0, z_peak = 2.0, R₀ = 17.0)
        d = RedshiftDistribution(
            MadauDickinson();
            params = p,
            maximum_redshift = 2.0,
            n_grid = 51,
        )
        total_merger_rate(d)
    end
    g = ForwardDiff.derivative(f, 0.31)
    @test isfinite(g) && g != 0.0

    h = γ -> begin
        p = merge(_RS_PARAMS, (γ = γ,))
        d = RedshiftDistribution(
            MadauDickinson();
            params = p,
            maximum_redshift = 2.0,
            n_grid = 51,
        )
        logpdf(d, 0.7)
    end
    @test isfinite(ForwardDiff.derivative(h, 2.7))
    grad = ForwardDiff.gradient(
        v -> begin
            p = merge(_RS_PARAMS, (Ωₘ = v[1], γ = v[2]))
            d = RedshiftDistribution(
                MadauDickinson();
                params = p,
                maximum_redshift = 2.0,
                n_grid = 51,
            )
            logpdf(d, 0.7) + quantile(d, 0.4)
        end,
        [0.31, 2.7],
    )
    @test all(isfinite, grad)
end

@testitem "MadauDickinson density" setup = [Common, Setup_redshift] begin
    model = MadauDickinson()
    @test model isa AbstractSourceFrameDensity
    @test source_frame_density(model, 0.0, _RS_PARAMS) ≈ _RS_PARAMS.R₀
    for z in (0.0, 0.4, 1.7, 3.0)
        @test source_frame_density(model, z, _RS_PARAMS) ==
            madau_dickinson_rate(
                z,
                _RS_PARAMS.γ,
                _RS_PARAMS.κ,
                _RS_PARAMS.z_peak,
                _RS_PARAMS.R₀,
            )
    end

    g = ForwardDiff.derivative(
        zp -> source_frame_density(model, 1.0, merge(_RS_PARAMS, (; z_peak = zp))),
        _RS_PARAMS.z_peak,
    )
    @test isfinite(g) && g != 0.0
end
