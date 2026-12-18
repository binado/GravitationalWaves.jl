using TestItems

@testsnippet Setup_whitened begin
    function whitening_allocations(out, data, W)
        whiten!(out, data, W)
        return @allocated whiten!(out, data, W)
    end
end

@testitem "Plain-array inner products" setup = [Common, Setup_whitened] begin
    f = 0.0:0.5:2.0
    df = step(f)
    h = ComplexF64[0, 1, 2im, -1, 0]
    d = 2 .* h
    W = whitening_diagonal(reshape(fill(2.0, 5), :, 1))
    @test complex_inner_product(h, d, W, df) ≈ 12
    @test complex_inner_product(h, d, vec(W), df) ≈ 12
    @test complex_inner_product(reshape(h, :, 1), reshape(d, :, 1), W, df) ≈ 12
    @test noise_weighted_inner_product(h, d, W, df) ≈ 12
    @test optimal_snr_squared(h, W, df) ≈ 6
    @test optimal_snr(h, W, df) ≈ sqrt(6)
    @test matched_filter_snr(h, d, W, df) ≈ 2sqrt(6)
    @test matched_filter_snr(h, im .* h, W, df) ≈ im * sqrt(6)
    @test optimal_snr(zero(h), W, df) == 0
    @test_throws DomainError check_template(zero(h), W, df)
    @test_throws DimensionMismatch check_template(
        ComplexF64[1 1; 1 1; 1 1; 1 1; 1 1],
        W,
        df,
    )
    @test check_template(h, W, df) === nothing
    @test isnan(matched_filter_snr(zero(h), d, W, df))
    @test residual_squared(d, h, W, df) ≈ 6
    stats = likelihood_statistics(h, d, W, df)
    @test stats.h_inner_d ≈ 12 && stats.h_inner_h ≈ 6
    @test log_likelihood_ratio(h, d, W, df) ≈ 9
    @test log_likelihood_ratio(h, d, W, df) ≈
        (optimal_snr_squared(d, W, df) - residual_squared(d, h, W, df)) / 2

    # Zero weights mark inactive bins.
    W0 = copy(W)
    W0[1:2] .= 0
    @test optimal_snr_squared(h, W0, df) ≈ 4df * (4 / 2 + 1 / 2)

    # Equicorrelated three-channel noise: the common-mode eigenvalue is 1+2r.
    r = 0.2
    S = repeat(reshape(fill(r, 3, 3) + (1 - r) * I, 3, 3, 1), 1, 1, length(f))
    Wb = whitening_blocks(S)
    common = ones(ComplexF64, length(f), 3)
    @test optimal_snr_squared(common, Wb, df) ≈ 4df * 5 * 3 / (1 + 2r)
    differential = repeat(reshape([1.0, -1.0, 0.0], 1, 3), length(f), 1)
    @test optimal_snr_squared(differential, Wb, df) ≈ 4df * 5 * 2 / (1 - r)
    # One channel in (1, 1, nf) block storage matches the diagonal path.
    Wone = reshape(vec(W), 1, 1, :)
    @test complex_inner_product(h, d, Wone, df) ≈ 12
    @test complex_inner_product(reshape(h, :, 1), reshape(d, :, 1), Wone, df) ≈ 12
end

@testitem "NoiseMetric" setup = [Common, Setup_whitened] begin
    h = ComplexF64[0, 1, 2im, -1, 0]
    data = (2 + 3im) .* h
    W = vec(whitening_diagonal(fill(2.0, length(h), 1)))
    df = 0.5
    metric = NoiseMetric(W, df)
    @test metric.W === W
    @test dot(h, metric, data) ≈ 12 + 18im
    @test dot(data, metric, h) ≈ 12 - 18im
    @test complex_inner_product(h, data, metric) ≈ dot(h, metric, data)
    @test noise_weighted_inner_product(h, data, metric) ≈ 12
    @test optimal_snr_squared(h, metric) ≈ 6
    @test optimal_snr(h, metric) ≈ sqrt(6)
    @test matched_filter_snr(h, data, metric) ≈ (2 + 3im) * sqrt(6)
    @test residual_squared(data, h, metric) ≈ 60
    @test likelihood_statistics(h, data, metric) == likelihood_statistics(h, data, W, df)
    @test log_likelihood_ratio(h, data, metric) ≈ 9
    @test check_template(h, metric) === nothing
    @test_throws DomainError check_template(zero(h), metric)
    @test_throws DimensionMismatch check_template(h[1:2], metric)
    @test check_shape(h, metric) === nothing
    @test_throws DimensionMismatch check_shape(h[1:2], metric)
    @test whiten(h, metric) == W .* h
    out = similar(h)
    @test whiten!(out, h, metric) === out && out == whiten(h, W)
    for bad_df in (0.0, -0.5, NaN, Inf, -Inf)
        @test_throws ArgumentError NoiseMetric(W, bad_df)
    end
    @test_throws MethodError NoiseMetric(df, W)
    @test_throws MethodError NoiseMetric(0.5, 0.5)
    @test_throws MethodError NoiseMetric(zeros(2, 2, 2, 2), 0.5)
    @test NoiseMetric{typeof(W), Float64}(W, df) == metric
    @test_throws ArgumentError NoiseMetric{typeof(W), Float64}(W, -1.0)
end

@testitem "Whitened contraction" setup = [Common, Setup_whitened] begin
    rng = Xoshiro(7)
    nf = 9
    h = randn(rng, ComplexF64, nf, 2)
    d = randn(rng, ComplexF64, nf, 2)
    Wd = whitening_diagonal(1 .+ rand(rng, nf, 2))
    @test GWMatchedFiltering.whitened_contraction(h, d, Wd) ≈ sum(conj.(h) .* Wd.^2 .* d)
    S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
    Wb = whitening_blocks(repeat(S0, 1, 1, nf))
    Wb[:, :, [1, nf]] .= 0
    # Oracle: explicit dense whitening per bin, then an ordinary dot.
    oracle = sum(dot(Wb[:, :, k] * h[k, :], Wb[:, :, k] * d[k, :]) for k in 1:nf)
    @test GWMatchedFiltering.whitened_contraction(h, d, Wb) ≈ oracle
    @test dot(h, NoiseMetric(Wb, 0.5), d) ≈ 2oracle
    # Views take the same kernels as arrays.
    @test complex_inner_product(view(h, :, :), view(d, :, :), Wb, 0.25) ≈
        complex_inner_product(h, d, Wb, 0.25)
    @test optimal_snr_squared(h .* 1.0e-22, Wd, 0.25) ≈
        1.0e-44 * optimal_snr_squared(h, Wd, 0.25)
    @test GWMatchedFiltering.filter_structure(Wd) isa GWMatchedFiltering.DiagonalFilter
    @test GWMatchedFiltering.filter_structure(Wb) isa GWMatchedFiltering.BlockFilter
end

@testitem "whiten" setup = [Common, Setup_whitened] begin
    rng = Xoshiro(3)
    nf = 6
    d = randn(rng, ComplexF64, nf, 2)
    Wd = rand(rng, nf, 2)
    @test whiten(d, Wd) == Wd .* d
    @test whiten(d[:, 1], Wd[:, 1]) == Wd[:, 1] .* d[:, 1]
    @test whiten(d[:, 1], Wd[:, 1:1]) == Wd[:, 1] .* d[:, 1]
    S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
    Wb = whitening_blocks(repeat(S0, 1, 1, nf))
    white = whiten(d, Wb)
    @test white[3, :] ≈ Wb[:, :, 3] * d[3, :]
    d1 = d[:, 1]
    Wb1 = Wb[1:1, 1:1, :]
    for (data, W) in ((d, Wd), (d, Wb), (d1, Wd[:, 1]), (d1, Wd[:, 1:1]), (d1, Wb1))
        out = similar(data)
        @test whiten!(out, data, W) === out && out ≈ whiten(data, W)
        @test whitening_allocations(out, data, W) == 0
        metric = NoiseMetric(W, 0.5)
        @test whitening_allocations(out, data, metric) == 0
    end
    # Strided SubArray views hit the zero-allocation paths.
    out_strided = similar(d)
    out_view = view(out_strided, 2:5, :)
    for (data, W, expected) in (
            (view(d, 2:5, :), view(Wd, 2:5, :), whiten(d[2:5, :], Wd[2:5, :])),
            (view(d, 2:5, :), view(Wb, :, :, 2:5), white[2:5, :]),
        )
        @test whiten!(out_view, data, W) === out_view && out_view ≈ expected
        @test whitening_allocations(out_view, data, W) == 0
    end
    out1_strided = similar(d1)
    out1_view = view(out1_strided, 2:5)
    for (data, W) in (
            (view(d, 2:5, 1), view(Wd, 2:5, 1)),
            (view(d, 2:5, 1), view(Wd, 2:5, 1:1)),
            (view(d, 2:5, 1), view(Wb1, :, :, 2:5)),
        )
        @test whiten!(out1_view, data, W) === out1_view && out1_view ≈ whiten(data, W)
        @test whitening_allocations(out1_view, data, W) == 0
    end
    # Real 3D block weights.
    Wb_real = whitening_blocks(repeat(Float64[2 0.3; 0.3 1], 1, 1, nf))
    out_real = similar(d)
    @test whiten!(out_real, d, Wb_real) === out_real && out_real ≈ whiten(d, Wb_real)
    @test whitening_allocations(out_real, d, Wb_real) == 0
    # Non-strided views take the generic fallback.
    data_view = view(d, [3, 1, 2], :)
    weights_view = view(Wb, :, :, [3, 1, 2])
    out = similar(data_view)
    @test whiten!(out, data_view, weights_view) === out && out ≈ white[[3, 1, 2], :]
    # Shape and rank mismatches throw DimensionMismatch without mutating out.
    @test_throws DimensionMismatch whiten!(Vector{ComplexF64}(undef, length(d)), d, Wd)
    @test_throws DimensionMismatch whiten!(Vector{ComplexF64}(undef, length(d)), d, Wb)
    @test_throws DimensionMismatch whiten!(
        Vector{ComplexF64}(undef, length(data_view)),
        data_view,
        weights_view,
    )
    @test_throws DimensionMismatch whiten!(similar(d, nf, 1), d1, Wd[:, 1])
    for W in (Wd, Wb)
        for bad_out in (
                fill(ComplexF64(-99), nf + 1, 2),
                fill(ComplexF64(-99), nf - 1, 2),
                fill(ComplexF64(-99), nf, 3),
                fill(ComplexF64(-99), nf, 1),
            )
            snapshot = copy(bad_out)
            @test_throws DimensionMismatch whiten!(bad_out, d, W)
            @test bad_out == snapshot
        end
    end
    @test_throws DimensionMismatch whiten!(similar(d), d, Wd[:, 1:1])
    @test_throws DimensionMismatch whiten!(similar(d), d[:, 1:1], Wd)
    @test_throws DimensionMismatch whiten!(similar(d), d, Wb[:, :, 1:(nf - 1)])
    @test_throws DimensionMismatch whiten!(similar(d), d, Wb1)
    @test_throws DimensionMismatch whiten!(similar(d), d, Wb[1:1, :, :])
    @test_throws DimensionMismatch whiten!(similar(d), d, Wb[:, 1:1, :])
    @test_throws DimensionMismatch whiten!(similar(d1), d1, Wd)
    @test_throws DimensionMismatch whiten!(similar(d1), d1, Wb)
    # Whitened Euclidean sums reproduce the inner product.
    @test 4 * 0.5 * sum(conj.(white) .* whiten(d, Wb)) ≈
        complex_inner_product(d, d, Wb, 0.5)
end
