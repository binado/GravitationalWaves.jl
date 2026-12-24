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
    @test dot(h, NoiseMetric(; W, df), d) ≈ 12
    @test dot(h, NoiseMetric(; W = vec(W), df), d) ≈ 12
    @test dot(reshape(h, :, 1), NoiseMetric(; W, df), reshape(d, :, 1)) ≈ 12
    @test inner(h, d, W, df) ≈ 12
    @test optimal_snr²(h, W, df) ≈ 6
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
        (optimal_snr²(d, W, df) - residual_squared(d, h, W, df)) / 2

    # Zero weights mark inactive bins.
    W0 = copy(W)
    W0[1:2] .= 0
    @test optimal_snr²(h, W0, df) ≈ 4df * (4 / 2 + 1 / 2)

    # Equicorrelated three-channel noise: the common-mode eigenvalue is 1+2r.
    r = 0.2
    S = repeat(reshape(fill(r, 3, 3) + (1 - r) * I, 3, 3, 1), 1, 1, length(f))
    Wb = whitening_blocks(S)
    common = ones(ComplexF64, length(f), 3)
    @test optimal_snr²(common, Wb, df) ≈ 4df * 5 * 3 / (1 + 2r)
    differential = repeat(reshape([1.0, -1.0, 0.0], 1, 3), length(f), 1)
    @test optimal_snr²(differential, Wb, df) ≈ 4df * 5 * 2 / (1 - r)
    # One channel in (1, 1, nf) block storage matches the diagonal path.
    Wone = reshape(vec(W), 1, 1, :)
    @test dot(h, NoiseMetric(; W = Wone, df), d) ≈ 12
    @test dot(reshape(h, :, 1), NoiseMetric(; W = Wone, df), reshape(d, :, 1)) ≈ 12
end

@testitem "NoiseMetric" setup = [Common, Setup_whitened] begin
    using GWSeries: channels

    h = ComplexF64[0, 1, 2im, -1, 0]
    data = (2 + 3im) .* h
    S = fill(2.0, length(h))
    W = vec(whitening_diagonal(reshape(S, :, 1)))
    df = 0.5
    metric = NoiseMetric(S, df)
    @test metric.W ≈ W
    @test parent(NoiseMetric(; W, df).W) === W
    @test dot(h, metric, data) ≈ 12 + 18im
    @test dot(data, metric, h) ≈ 12 - 18im
    @test metric(h, data) ≈ 12
    @test inner(h, data, metric) ≈ 12
    @test optimal_snr²(h, metric) ≈ 6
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
        @test_throws ArgumentError NoiseMetric(S, bad_df)
        @test_throws ArgumentError NoiseMetric(; W, df = bad_df)
    end
    @test_throws MethodError NoiseMetric(df, S)
    @test_throws MethodError NoiseMetric(0.5, 0.5)
    @test_throws MethodError NoiseMetric(zeros(2, 2, 2, 2), 0.5)
    @test_throws ArgumentError NoiseMetric([1.0, -1.0], 0.5)
    @test_throws ArgumentError NoiseMetric([1.0, NaN], 0.5)

    # Tuple of PSD vectors and callable PSDs on a frequency range.
    S2 = [0.0, 4.0, 2.0, 8.0, 0.0]
    m_pair = NoiseMetric((S, S2), df)
    @test size(m_pair.W) == (length(h), 2)
    @test m_pair[1].W == metric.W
    @test m_pair[2].W ≈ [0.0, 0.5, inv(sqrt(2.0)), inv(sqrt(8.0)), 0.0]
    @test m_pair[1:1].W == reshape(metric.W, :, 1)
    @test metric[1] === metric
    @test metric[1:1].W == reshape(metric.W, :, 1)
    @test_throws BoundsError metric[2]
    @test_throws BoundsError metric[1:2]
    @test size(NoiseMetric((S,), df).W) == (length(h), 1)
    @test_throws ArgumentError NoiseMetric((), df)
    @test_throws DimensionMismatch NoiseMetric((S, S[1:3]), df)

    f = 1.0:0.5:3.0
    m_fn = NoiseMetric(x -> 2.0 * x, f)
    @test m_fn.df == 0.5
    @test m_fn.W ≈ inv.(sqrt.(2.0 .* collect(f)))
    m_fns = NoiseMetric((x -> 2.0 * x, x -> 4.0 * x), f)
    @test size(m_fns.W) == (length(f), 2)
    @test m_fns[1].W ≈ m_fn.W
    @test m_fns[2].W ≈ inv.(sqrt.(4.0 .* collect(f)))
    @test size(NoiseMetric((x -> 2.0 * x,), f).W) == (length(f), 1)
    @test_throws ArgumentError NoiseMetric((), f)
    # Sampled PSDs take a spacing, not a range.
    @test_throws "step(f)" NoiseMetric(S, f)
    @test_throws "step(f)" NoiseMetric((S, S2), f)
    @test_throws "step(f)" NoiseMetric(S, f; channels = :H1)
    @test_throws "step(f)" NoiseMetric((; H1 = S, L1 = S2), f)

    # Channel slices keep `df` and split the inner product.
    x = hcat(h, (1 - 2im) .* h)
    y = hcat(data, reverse(data))
    @test m_pair[1].df == m_pair[1:2].df == df
    @test m_pair[1](x[:, 1], y[:, 1]) + m_pair[2](x[:, 2], y[:, 2]) ≈ m_pair(x, y)
    @test m_pair[[2, 1]](x[:, [2, 1]], y[:, [2, 1]]) ≈ m_pair(x, y)
    @test_throws BoundsError m_pair[3]
    @test_throws BoundsError m_pair[1:3]

    # Equality and hashing compare values, not storage.
    @test m_pair[1] == metric && hash(m_pair[1]) == hash(metric)
    @test isequal(NoiseMetric(copy(S), df), metric)
    @test metric != NoiseMetric(S, 2df)
    @test metric != NoiseMetric(S2, df)

    # The callable rejects data whose channels or bins differ from the metric.
    @test m_pair(x, y) ≈ real(dot(x, m_pair, y))
    @test_throws DimensionMismatch m_pair(h, h)
    @test_throws DimensionMismatch m_pair(x, h)
    @test_throws DimensionMismatch metric(x, x)
    @test_throws DimensionMismatch metric[1:1](x, x)
    @test_throws DimensionMismatch metric(h[1:3], h[1:3])

    # Correlated 3D PSD array.
    S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
    S3 = zeros(ComplexF64, 2, 2, 4)
    S3[:, :, 2] = S0
    S3[:, :, 3] = 3S0
    m3 = NoiseMetric(S3, df)
    @test m3.W ≈ whitening_blocks(S3)
    @test iszero(m3.W[:, :, 1]) && iszero(m3.W[:, :, 4])
    @test_throws ArgumentError m3[1]
    @test_throws ArgumentError m3[1:1]
    @test_throws DimensionMismatch m3(ones(ComplexF64, 4), ones(ComplexF64, 4))
    bad3 = copy(S3)
    bad3[:, :, 2] = ComplexF64[1 1; 1 1]
    @test_throws ArgumentError NoiseMetric(bad3, df)
    bad3[:, :, 2] = ComplexF64[1 1im; 1im 1]
    @test_throws ArgumentError NoiseMetric(bad3, df)
    @test_throws DimensionMismatch NoiseMetric(zeros(2, 3, 4), df)

    # Named channels and symbol slicing.
    m_named = NoiseMetric((; H1 = x -> 2.0 * x, L1 = x -> 4.0 * x), f)
    @test channels(m_named) == (:H1, :L1)
    @test channels(m_named[:H1]) == (:H1,)
    @test m_named[:H1].W == m_fns[1].W
    @test channels(m_named[:L1]) == (:L1,)
    @test m_named[:L1].W == m_fns[2].W
    @test channels(m_named[(:H1,)]) == (:H1,)
    @test size(m_named[(:H1,)].W) == (length(f), 1)
    @test channels(m_named[(:L1, :H1)]) == (:L1, :H1)
    @test m_named[(:L1, :H1)].W[:, 1] == m_named[:L1].W
    @test m_named[(:L1, :H1)].W[:, 2] == m_named[:H1].W
    @test m_named[[:H1]] == m_named[(:H1,)]
    @test channels(m_named[1]) == (:H1,)
    @test channels(m_named[1:1]) == (:H1,)
    @test channels(NoiseMetric((; H1 = S, L1 = S2), df)) == (:H1, :L1)
    @test parent(NoiseMetric((; H1 = S, L1 = S2), df).W) == parent(m_pair.W)
    @test NoiseMetric((S, S2), df; channels = (:H1, :L1)) != m_pair
    @test channels(NoiseMetric(S3, df; channels = (:E1, :E2))) == (:E1, :E2)
    @test_throws KeyError m_named[:V1]
    @test_throws ArgumentError m_fns[:H1]
    @test_throws ArgumentError m_named[()]
    @test_throws ArgumentError m_named[(:H1, :H1)]
    @test_throws ArgumentError NoiseMetric((;), df)
    @test_throws ArgumentError NoiseMetric((;), f)
    @test_throws DimensionMismatch NoiseMetric(S, df; channels = (:H1, :L1))
    @test_throws ArgumentError NoiseMetric(hcat(S, S2), df; channels = (:H1, :H1))
end

@testitem "FrequencySeries boundary dispatch" setup = [Common, Setup_whitened] begin
    using GWSeries

    f = 1.0:0.5:3.0
    a_raw = ComplexF64[1 + im 2 - im; 3 4im; -1 2; 0.5 -0.5im; 2 1]
    b_raw = ComplexF64[2 1; 1 - im 3; 2im -1; 1 2; 0.5 1.5im]
    a = FrequencySeries(a_raw, f, (:H1, :L1); start_time = 10.0)
    b = FrequencySeries(b_raw, f, (:H1, :L1); start_time = 10.0)
    metric = NoiseMetric((; H1 = x -> 2.0 * x, L1 = x -> 4.0 * x), f)

    # Construct NoiseMetric directly from a FrequencySeries PSD.
    S_series = FrequencySeries(hcat(2.0 .* collect(f), 4.0 .* collect(f)), f, (:H1, :L1))
    @test NoiseMetric(S_series) == metric

    @test dot(a, metric, b) ≈ dot(a_raw, metric, b_raw)
    @test metric(a, b) ≈ metric(a_raw, b_raw)
    @test inner(a, b, metric) ≈ inner(a_raw, b_raw, metric)
    @test optimal_snr²(a, metric) ≈ optimal_snr²(a_raw, metric)
    @test optimal_snr(a, metric) ≈ optimal_snr(a_raw, metric)
    @test matched_filter_snr(a, b, metric) ≈ matched_filter_snr(a_raw, b_raw, metric)
    @test residual_squared(b, a, metric) ≈ residual_squared(b_raw, a_raw, metric)
    @test likelihood_statistics(a, b, metric) == likelihood_statistics(a_raw, b_raw, metric)
    @test log_likelihood_ratio(a, b, metric) ≈ log_likelihood_ratio(a_raw, b_raw, metric)
    @test check_shape(a, metric) === nothing
    @test check_template(a, metric) === nothing

    # whiten / whiten! preserve FrequencySeries metadata.
    wa = whiten(a, metric)
    @test wa isa FrequencySeries
    @test channels(wa) == (:H1, :L1)
    @test parent(wa) ≈ whiten(a_raw, metric)
    wout = FrequencySeries(similar(a_raw), f, (:H1, :L1); start_time = 10.0)
    @test whiten!(wout, a, metric) === wout
    @test parent(wout) ≈ parent(wa)

    # Univariate FrequencySeries pairs with symbol-indexed NoiseMetric.
    a_h1 = a[Var = At(:H1)]
    b_h1 = b[Var = At(:H1)]
    @test optimal_snr(a_h1, metric[:H1]) ≈ optimal_snr(a_raw[:, 1], metric[1])
    @test dot(a_h1, metric[:H1], b_h1) ≈ dot(a_raw[:, 1], metric[1], b_raw[:, 1])
    @test_throws ArgumentError optimal_snr(a_h1, metric[:L1])

    # Swapped channels, mismatched epochs, and mismatched frequency spacing throw.
    swapped = a[Var = At([:L1, :H1])]
    @test_throws ArgumentError optimal_snr(swapped, metric)
    @test_throws ArgumentError dot(swapped, metric, b)
    @test_throws ArgumentError dot(
        a,
        metric,
        FrequencySeries(b_raw, f, (:H1, :L1); start_time = 11.0),
    )
    @test_throws ArgumentError optimal_snr(
        FrequencySeries(a_raw, 1.0:1.0:5.0, (:H1, :L1)),
        metric,
    )
    @test_throws DomainError check_template(zero(a), metric)
    @test_throws "do not match" check_template(swapped, metric)

    # A series PSD already has a spacing and names, so a second spacing is rejected.
    @test_throws "NoiseMetric(S)" NoiseMetric(S_series, 5.0)
    @test_throws "NoiseMetric(S)" NoiseMetric(S_series[Var = At(:H1)], 0.5)
end

@testitem "FrequencySeries argument checks" setup = [Common, Setup_whitened] begin
    using GWSeries

    f = 1.0:0.5:3.0
    a_raw = ComplexF64[1 + im 2 - im; 3 4im; -1 2; 0.5 -0.5im; 2 1]
    b_raw = ComplexF64[2 1; 1 - im 3; 2im -1; 1 2; 0.5 1.5im]
    a = FrequencySeries(a_raw, f, (:H1, :L1); start_time = 10.0)
    b = FrequencySeries(b_raw, f, (:H1, :L1); start_time = 10.0)
    metric = NoiseMetric((; H1 = x -> 2.0 * x, L1 = x -> 4.0 * x), f)
    unnamed = NoiseMetric((x -> 2.0 * x, x -> 4.0 * x), f)

    swapped = b[Var = At([:L1, :H1])]
    wide = FrequencySeries(b_raw, 1.0:1.0:5.0, (:H1, :L1); start_time = 10.0)
    offset = FrequencySeries(b_raw, 2.0:0.5:4.0, (:H1, :L1); start_time = 10.0)
    late = FrequencySeries(b_raw, f, (:H1, :L1); start_time = 11.0)

    product(x, y, m) = dot(x, m, y)
    statistics = (
        product,
        inner,
        matched_filter_snr,
        residual_squared,
        likelihood_statistics,
        log_likelihood_ratio,
    )
    for g in statistics
        expected = g(a_raw, b_raw, metric)
        # Mixed series and plain arrays give the plain result, in either position.
        @test g(a, b_raw, metric) == expected
        @test g(a_raw, b, metric) == expected
        # Only the second argument is wrong.
        @test_throws "channel orders differ" g(a, swapped, metric)
        @test_throws "channel orders differ" g(a, swapped, unnamed)
        @test_throws "epochs differ" g(a, late, metric)
        @test_throws "origins differ" g(a, offset, metric)
        # With a plain partner, the labelled side is still checked against the metric.
        for bad_call in ((a_raw, swapped), (swapped, a_raw))
            @test_throws "do not match NoiseMetric channels" g(bad_call..., metric)
        end
        for bad_call in ((a_raw, wide), (wide, a_raw))
            @test_throws "spacings differ" g(bad_call..., metric)
        end
        @test_throws DimensionMismatch g(a, b_raw[:, 1], metric)
    end

    out = similar(a_raw)
    @test whiten!(out, a, metric) === out
    @test out == whiten(a_raw, metric)
    @test_throws "do not match NoiseMetric channels" whiten!(out, swapped, metric)
    @test_throws "channel orders differ" whiten!(swapped, a, metric)
    @test_throws "epochs differ" whiten!(late, a, metric)
end

@testitem "NoiseMetric labels" setup = [Common, Setup_whitened] begin
    using GWSeries
    import DimensionalData as DD

    f = 20.0:0.25:22.0
    nf = length(f)
    S = hcat(1.0 .+ (1:nf), 2.0 .* (1:nf))
    psds = (; H1 = x -> x, L1 = x -> 2x)
    labelled = NoiseMetric(S, step(f); frequencies = f, channels = (:H1, :L1))
    names_only = NoiseMetric(S, step(f); channels = (:H1, :L1))
    plain = NoiseMetric(S, step(f))
    strain(f, names = (:H1, :L1); kwargs...) = FrequencySeries(
        complex.(reshape(1.0:2length(f), :, 2)),
        f,
        names;
        kwargs...,
    )
    h = strain(f; start_time = 1126259460.0)

    # Constructors keep the labels they are given.
    @test frequencies(labelled) === f && channels(labelled) == (:H1, :L1)
    @test frequencies(names_only) === nothing && channels(names_only) == (:H1, :L1)
    @test frequencies(plain) === nothing && channels(plain) === nothing
    @test frequencies(NoiseMetric(psds, f)) === f
    @test frequencies(NoiseMetric(psds.H1, f)) === f
    @test frequencies(NoiseMetric((; H1 = S[:, 1]), step(f); frequencies = f)) === f
    @test NoiseMetric(FrequencySeries(S, f, (:H1, :L1))) == labelled
    @test frequencies(NoiseMetric(S, step(f); frequencies = SpectralGrid(f))) === f
    @test labelled != names_only && names_only != plain
    @test hash(labelled) == hash(NoiseMetric(FrequencySeries(S, f, (:H1, :L1))))

    # The labels live in `W`, so DimensionalData selectors work on it.
    @test labelled.W[Var = At(:L1)] == parent(labelled.W)[:, 2]
    @test labelled.W[𝑓 = At(21.0), Var = At(:H1)] == parent(labelled.W)[5, 1]

    # Slices keep the frequencies; a labelled `W` can be passed on by reference.
    @test frequencies(labelled[:L1]) === frequencies(labelled[[2, 1]]) === f
    @test channels(labelled[:L1]) == (:L1,)
    for m in (labelled, names_only, plain, labelled[:L1])
        copied = NoiseMetric(; m.W, m.df)
        @test copied == m && parent(copied.W) === parent(m.W)
    end
    @test_throws "own labels" NoiseMetric(; labelled.W, df = step(f), channels = (:L1, :H1))
    @test_throws "must have dimensions" NoiseMetric(;
        W = permutedims(labelled.W),
        df = step(f),
    )

    # A labelled strain on a different band is rejected, whatever its start time.
    offset = strain(f .- 10)
    @test optimal_snr(h, labelled) == optimal_snr(parent(h), plain)
    @test_throws "origins differ" optimal_snr(offset, labelled)
    @test_throws "origins differ" optimal_snr(offset[Var = At(:H1)], labelled[:H1])
    @test_throws "origins differ" labelled(offset, offset)
    @test_throws "origins differ" dot(parent(h), labelled, offset)
    @test_throws "origins differ" whiten(offset, labelled)
    @test_throws "spacings differ" optimal_snr(strain(20.0:0.5:24.0), labelled)
    # Rounding of the frequencies is tolerated.
    rounded = range(20.0 * (1 + 2eps()); step = 0.25, length = nf)
    @test optimal_snr(strain(rounded), labelled) == optimal_snr(h, labelled)
    # Without frequencies only the names are compared, and without names only the spacing.
    @test optimal_snr(offset, names_only) == optimal_snr(h, names_only)
    @test_throws "do not match" optimal_snr(strain(f, (:L1, :H1)), names_only)
    @test optimal_snr(strain(f, (:L1, :H1)), plain) == optimal_snr(h, plain)
    @test_throws "spacings differ" optimal_snr(strain(20.0:0.5:24.0), plain)

    # Correlated metrics carry the same labels.
    S3 = repeat(ComplexF64[2 0.5im; -0.5im 1], 1, 1, nf)
    block = NoiseMetric(S3, step(f); frequencies = f, channels = (:H1, :L1))
    @test map(DD.name, DD.dims(block.W)) == (:row, :column, :𝑓)
    @test frequencies(block) === f && channels(block) == (:H1, :L1)
    @test NoiseMetric(; block.W, block.df) == block
    @test optimal_snr(h, block) == optimal_snr(parent(h), NoiseMetric(S3, step(f)))
    @test_throws "origins differ" optimal_snr(offset, block)
    @test_throws "do not match" optimal_snr(strain(f, (:L1, :H1)), block)

    # Labels must fit the whitening factor.
    @test_throws DimensionMismatch NoiseMetric(S, step(f); frequencies = 20.0:0.25:21.0)
    @test_throws "spacings differ" NoiseMetric(S, 0.5; frequencies = f)
    @test_throws "uniform range" NoiseMetric(S, step(f); frequencies = collect(f))
    @test_throws "must be Symbols" NoiseMetric(S, step(f); channels = ("H1", "L1"))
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
    @test dot(h, NoiseMetric(; W = Wb, df = 0.5), d) ≈ 2oracle
    # Views take the same kernels as arrays.
    @test dot(view(h, :, :), NoiseMetric(; W = Wb, df = 0.25), view(d, :, :)) ≈
        dot(h, NoiseMetric(; W = Wb, df = 0.25), d)
    @test optimal_snr²(h .* 1.0e-22, Wd, 0.25) ≈ 1.0e-44 * optimal_snr²(h, Wd, 0.25)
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
        metric = NoiseMetric(; W, df = 0.5)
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
        dot(d, NoiseMetric(; W = Wb, df = 0.5), d)
end
