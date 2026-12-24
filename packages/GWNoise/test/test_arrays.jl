using TestItems

@testsnippet Setup_arrays begin
    using LinearAlgebra
end

@testitem "Plain-array noise covariance" setup = [Common, Setup_arrays] begin
    @testset "whitening_factor" begin
        S = Float64[0 0; 2 8; 4 2; 0 0]
        W = whitening_factor(S)
        @test W == [0 0; 1 / sqrt(2) 1 / sqrt(8); 0.5 1 / sqrt(2); 0 0]
        @test_throws ArgumentError whitening_factor([1.0 -1.0])
        @test_throws ArgumentError whitening_factor([1.0 NaN])

        S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
        S3 = zeros(ComplexF64, 2, 2, 4)
        S3[:, :, 2] = S0
        S3[:, :, 3] = 3S0
        W3 = whitening_factor(S3)
        L = cholesky(Hermitian(S0)).L
        @test W3[:, :, 2] ≈ inv(L)
        @test W3[:, :, 3] ≈ inv(sqrt(3) * L)
        @test iszero(W3[:, :, 1]) && iszero(W3[:, :, 4])
        @test W3[1, 2, 2] == 0 # lower triangular
        for k in 2:3
            @test W3[:, :, k] * S3[:, :, k] * W3[:, :, k]' ≈ I atol = 1.0e-14
        end
        bad = copy(S3)
        bad[:, :, 2] = ComplexF64[1 1; 1 1]
        @test_throws ArgumentError whitening_factor(bad)
        bad[:, :, 2] = ComplexF64[1 1im; 1im 1]
        @test_throws ArgumentError whitening_factor(bad)
        bad[:, :, 2] = ComplexF64[1 NaN; NaN 1]
        @test_throws ArgumentError whitening_factor(bad)
        @test_throws DimensionMismatch whitening_factor(zeros(2, 3, 4))
        @test whitening_factor(reshape(S[:, 2], 1, 1, :)) ≈
            reshape(whitening_factor(S[:, 2:2]), 1, 1, :)
    end

    @testset "GaussianNoise and sampling" begin
        curve_end = InterpolatedPSD([0, 64], [1, 129])
        f_end = range(0.0; step = 1.0, length = 65)
        S_end = reshape([0 < x < 64 ? curve_end(x) : 0.0 for x in f_end], :, 1)
        noise_end = GaussianNoise(S_end, 1.0)
        draw_end = rand(Xoshiro(5), noise_end)
        @test size(draw_end) == size(S_end) && eltype(draw_end) == ComplexF64
        @test draw_end == rand(Xoshiro(5), noise_end)
        @test draw_end != rand(Xoshiro(6), noise_end)
        @test all(iszero, draw_end[[1, end], :])

        df = 0.25
        curve = InterpolatedPSD([0, 1], [1, 2])
        f_small = range(0.0; step = df, length = 5)
        Sv = [0 < x < 1 ? curve(x) : 0.0 for x in f_small]
        Sd = hcat(Sv, reverse(Sv) .* [1, 0, 2, 3, 1])
        for S in (Sv, Sd)
            S_copy = copy(S)
            noise = GaussianNoise(S_copy, df)
            W_expected = whitening_factor(S)
            @test size(noise) == size(S)
            @test step(noise) == df
            @test length(noise) == length(S)
            @test eltype(noise) == ComplexF64
            @test eltype(typeof(noise)) == ComplexF64
            rng = Xoshiro(5)
            reference = [sqrt(s / df) / 2 * complex(randn(rng), randn(rng)) for s in S]
            @test rand(Xoshiro(5), noise) == reference
            @test size(rand(noise)) == size(S)
            @test whitening_factor(noise) == W_expected
            @test size(whitening_factor(noise)) == size(S)
            out = Array{eltype(noise)}(undef, size(noise))
            @test rand!(noise, out) === out
            @test rand!(Xoshiro(5), noise, out) === out && out == reference
            fill!(S_copy, 0)
            @test rand(Xoshiro(5), noise) == reference
            @test whitening_factor(noise) == W_expected
        end
        @test rand(Xoshiro(5), GaussianNoise(Sv, df)) ==
            rand(Xoshiro(5), GaussianNoise(reshape(Sv, :, 1), df))[:, 1]
        @test_throws DimensionMismatch rand!(
            GaussianNoise(Sv, df),
            zeros(ComplexF64, length(Sv), 1),
        )
        @test_throws DimensionMismatch rand!(
            GaussianNoise(Sd, df),
            zeros(ComplexF64, size(Sd, 1)),
        )
        @test_throws DimensionMismatch rand!(GaussianNoise(Sd, df), zeros(ComplexF64, 3, 2))
        @test_throws ArgumentError GaussianNoise([-1.0], df)
        for bad_df in (0.0, -0.25, Inf, NaN)
            @test_throws ArgumentError GaussianNoise(Sv, bad_df)
            @test_throws ArgumentError GaussianNoise(Sd, bad_df)
        end

        S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
        Sb = zeros(ComplexF64, 2, 2, 3)
        Sb[:, :, 2] = S0
        noise = GaussianNoise(Sb, df)
        @test size(noise) == (3, 2)
        @test length(noise) == 6
        @test eltype(noise) == ComplexF64
        @test eltype(typeof(noise)) == ComplexF64
        W = whitening_factor(Sb)
        rng = Xoshiro(8)
        reference_rng = Xoshiro(8)
        n = rand(rng, noise)
        z = [complex(randn(reference_rng), randn(reference_rng)) for _ in 1:2, _ in 1:3]
        @test n[2, :] ≈ cholesky(Hermitian(S0)).L * z[:, 2] / (2sqrt(df))
        @test iszero(n[[1, 3], :])
        @test rand(rng) == rand(reference_rng)
        narrow = similar(n, ComplexF32)
        @test rand!(Xoshiro(8), noise, narrow) === narrow && narrow == ComplexF32.(n)
        view_buf = zeros(ComplexF64, 4, 3)
        view_out = view(view_buf, 1:3, 1:2)
        @test rand!(Xoshiro(8), noise, view_out) === view_out && view_out == n
        fill!(Sb, 0)
        @test rand(Xoshiro(8), noise) == n
        @test whitening_factor(noise) == W
        @test_throws DimensionMismatch rand!(noise, zeros(ComplexF64, 3))
        @test_throws DimensionMismatch rand!(noise, zeros(ComplexF64, 2, 2))
        bad = reshape(ComplexF64[1 1; 1 1], 2, 2, 1)
        @test_throws ArgumentError GaussianNoise(bad, df)
        for bad_df in (0.0, -0.25, Inf, NaN)
            @test_throws ArgumentError GaussianNoise(Sb, bad_df)
        end

        # Real 3D PSD path: real.(L) branch and Float64 whitening factor.
        S0_real = Float64[2.0 0.3; 0.3 1.0]
        Sb_real = zeros(Float64, 2, 2, 3)
        Sb_real[:, :, 2] = S0_real
        noise_real = GaussianNoise(Sb_real, df)
        W_real = whitening_factor(noise_real)
        @test eltype(W_real) == Float64
        @test W_real[1, 2, 2] == 0
        @test W_real[:, :, 2] * S0_real * W_real[:, :, 2]' ≈ I atol = 1.0e-14
        @test iszero(W_real[:, :, 1]) && iszero(W_real[:, :, 3])
        n_real = rand(Xoshiro(13), noise_real)
        ref_rng_real = Xoshiro(13)
        z_real = [complex(randn(ref_rng_real), randn(ref_rng_real)) for _ in 1:2, _ in 1:3]
        @test n_real[2, :] ≈ cholesky(Hermitian(S0_real)).L * z_real[:, 2] / (2sqrt(df))
        out_real = Array{eltype(noise_real)}(undef, size(noise_real))
        @test rand!(Xoshiro(13), noise_real, out_real) === out_real && out_real == n_real
    end

    @testset "GaussianNoise callable constructors and hcat" begin
        f = 1.0:0.5:3.0
        c1 = InterpolatedPSD([1.0, 3.0], [2.0, 6.0])
        c2 = InterpolatedPSD([1.0, 3.0], [4.0, 8.0])
        n1 = GaussianNoise(c1, f)
        n2 = GaussianNoise(c2, f)
        @test step(n1) == 0.5
        @test n1.factors ≈ sqrt.(c1.(f))
        n12 = GaussianNoise((c1, c2), f)
        @test size(n12) == (length(f), 2)
        @test step(n12) == 0.5
        @test n12.factors ≈ hcat(n1.factors, n2.factors)
        @test_throws ArgumentError GaussianNoise((), f)

        # Single-argument hcat promotes vector noise to (nf, 1).
        n1_mat = hcat(n1)
        @test size(n1_mat) == (length(f), 1)
        @test step(n1_mat) == 0.5
        @test rand(Xoshiro(9), n1_mat)[:, 1] == rand(Xoshiro(9), n1)
        @test hcat(n12) === n12

        # Diagonal hcat combines without recomputing factors.
        joined = hcat(n1, n2)
        @test size(joined) == (length(f), 2)
        @test step(joined) == 0.5
        @test joined.factors == n12.factors
        @test joined.scale == n12.scale
        @test rand(Xoshiro(12), joined) == rand(Xoshiro(12), n12)

        # Mixed diagonal + correlated hcat produces block-diagonal Cholesky factors.
        S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
        Sb = repeat(S0, 1, 1, length(f))
        nb = GaussianNoise(Sb, step(f))
        mixed = hcat(n1, nb, n2)
        @test size(mixed) == (length(f), 4)
        @test step(mixed) == step(f)
        S_full = zeros(ComplexF64, 4, 4, length(f))
        for k in eachindex(f)
            S_full[1, 1, k] = c1(f[k])
            S_full[2:3, 2:3, k] = S0
            S_full[4, 4, k] = c2(f[k])
        end
        ref = GaussianNoise(S_full, step(f))
        @test mixed.factors ≈ ref.factors
        @test whitening_factor(mixed) ≈ whitening_factor(ref)
        @test rand(Xoshiro(14), mixed) ≈ rand(Xoshiro(14), ref)

        # Matrix-shaped diagonal noise keeps channel order and offsets.
        mixed_matrix = hcat(n12, nb)
        S_matrix = zeros(ComplexF64, 4, 4, length(f))
        S_matrix[1, 1, :] = c1.(f)
        S_matrix[2, 2, :] = c2.(f)
        S_matrix[3:4, 3:4, :] = Sb
        ref_matrix = GaussianNoise(S_matrix, step(f))
        @test whitening_factor(mixed_matrix) ≈ whitening_factor(ref_matrix)
        @test rand(Xoshiro(15), mixed_matrix) ≈ rand(Xoshiro(15), ref_matrix)

        # Models may be inactive in different bins, in either direction and order.
        S_gap = c1.(f)
        S_gap[1] = 0
        Sb_gap = copy(Sb)
        Sb_gap[:, :, end] .= 0
        n_gap = GaussianNoise(S_gap, step(f))
        nb_gap = GaussianNoise(Sb_gap, step(f))
        W_expected = zeros(ComplexF64, 3, 3, length(f))
        W_expected[1, 1, :] = whitening_factor(n_gap)
        W_expected[2:3, 2:3, :] = whitening_factor(nb_gap)
        @test whitening_factor(hcat(n_gap, nb_gap)) ≈ W_expected
        order = [2, 3, 1]
        @test whitening_factor(hcat(nb_gap, n_gap)) ≈ W_expected[order, order, :]
        draw = rand(Xoshiro(16), hcat(n_gap, nb_gap))
        @test iszero(draw[1, 1]) && !iszero(draw[1, 2])
        @test !iszero(draw[end, 1]) && iszero(draw[end, 2:3])

        # Sampled PSDs take a spacing, not a range.
        @test_throws "step(f)" GaussianNoise(c1.(f), f)
        @test_throws "step(f)" GaussianNoise((c1.(f), c2.(f)), f)

        @test_throws DimensionMismatch hcat(n1, GaussianNoise(c2, 1.0:0.5:2.0))
        @test_throws ArgumentError hcat(n1, GaussianNoise(c1.(f), 1.0))
    end

    @testset "Sampler covariance is S/(2df)" begin
        rng = Xoshiro(2026)
        df = 0.25
        draws = 40_000
        # Independent channels with different spectra.
        Sd = [0.0 0.0; 2.0 8.0; 4.5 0.5]
        acc = zeros(ComplexF64, size(Sd))
        noise = GaussianNoise(Sd, df)
        nd = Array{eltype(noise)}(undef, size(noise))
        for _ in 1:draws
            acc .+= abs2.(rand!(rng, noise, nd))
        end
        @test acc[1, :] == [0, 0]
        @test (acc ./ draws)[2:3, :] ≈ Sd[2:3, :] ./ (2df) rtol = 0.03
        # Correlated channels: E[n n†] = S/(2df) per bin, E[n nᵀ] = 0.
        S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
        Sb = zeros(ComplexF64, 2, 2, 3)
        Sb[:, :, 2] = S0
        Sb[:, :, 3] = 2S0
        cov = zeros(ComplexF64, 2, 2, 3)
        pseudo = zeros(ComplexF64, 2, 2, 3)
        noise = GaussianNoise(Sb, df)
        nb = Array{eltype(noise)}(undef, size(noise))
        for _ in 1:draws
            n = rand!(rng, noise, nb)
            for k in 1:3
                cov[:, :, k] .+= n[k, :] * n[k, :]'
                pseudo[:, :, k] .+= n[k, :] * transpose(n[k, :])
            end
        end
        cov ./= draws
        pseudo ./= draws
        @test iszero(cov[:, :, 1])
        @test cov[:, :, 2] ≈ S0 / (2df) rtol = 0.04
        @test cov[:, :, 3] ≈ 2S0 / (2df) rtol = 0.04
        @test maximum(abs, pseudo[:, :, 2]) < 0.05 * maximum(abs, S0 / (2df))
    end
end

@testitem "Noise and matched-filtering normalization contract" setup = [
    Common,
    Setup_arrays,
] begin
    using GWMatchedFiltering: NoiseMetric, channels, dot, frequencies, whiten, optimal_snr²
    rng = Xoshiro(11)
    df = 0.25
    draws = 20_000
    # Whitening drawn noise gives E[(W n)(W n)†] = I/(2df) per active bin, independent of the PSD.
    Sv = [0.0, 2.0, 4.5]
    Wv = whitening_factor(Sv)
    Sd = [0.0 0.0; 2.0 8.0; 4.5 0.5]
    Wd = whitening_factor(Sd)
    S0 = ComplexF64[2 0.3 + 0.4im; 0.3 - 0.4im 1]
    Sb = zeros(ComplexF64, 2, 2, 3)
    Sb[:, :, 2] = S0
    Sb[:, :, 3] = 2S0
    Wb = whitening_factor(Sb)
    cases = ((GaussianNoise(Sd, df), Wd, 4), (GaussianNoise(Sb, df), Wb, 4))
    for (noise, W, nactive) in cases
        energy = 0.0
        buf = Array{eltype(noise)}(undef, size(noise))
        for _ in 1:draws
            n = rand!(rng, noise, buf)
            white = whiten(n, W)
            @test size(white) == size(n)
            energy += sum(abs2, white)
            # Euclidean sum of whitened components reproduces the 4df-weighted product.
        end
        # Each active (bin, channel) component carries E|z|² = 1/(2df).
        @test energy / draws ≈ nactive / (2df) rtol = 0.01
    end
    # ⟨n, n⟩ = 4df Σ |W n|² has mean 2 per active complex component (chi-squared, 2 dof).
    for (noise, W, nactive) in cases
        buf = Array{eltype(noise)}(undef, size(noise))
        mean_snr2 = sum(optimal_snr²(rand!(rng, noise, buf), W, df) for _ in 1:draws) /
            draws
        @test mean_snr2 ≈ 2nactive rtol = 0.01
    end
    # The matched-filter statistic ⟨h, n⟩/√⟨h, h⟩ has E|ρ|² = 2 (unit variance in Re and Im).
    noise_b = cases[2][1]
    h = ones(ComplexF64, size(noise_b))
    norm = sqrt(optimal_snr²(h, Wb, df))
    buf_b = Array{eltype(noise_b)}(undef, size(noise_b))
    rho = [dot(h, NoiseMetric(noise_b), rand!(rng, noise_b, buf_b)) / norm for _ in 1:draws]
    @test sum(abs2, rho) / draws ≈ 2 rtol = 0.03
    @test abs(sum(rho) / draws) < 0.05

    # Extension constructors: NoiseMetric(::GaussianNoise) and tuple of GaussianNoise.
    @testset "NoiseMetric extension" begin
        n1 = GaussianNoise(Sv, df)
        n2 = GaussianNoise([0.0, 4.0, 1.0], df)
        m1 = NoiseMetric(n1)
        @test m1.W == Wv && m1.df == df
        m_pair = NoiseMetric((n1, n2))
        @test m_pair.W == hcat(Wv, whitening_factor(n2)) && m_pair.df == df
        m_single = NoiseMetric((n1,))
        @test size(m_single.W) == (length(Sv), 1)
        @test m_single.W[:, 1] == Wv
        m_named = NoiseMetric((; H1 = n1, L1 = n2))
        @test channels(m_named) == (:H1, :L1)
        @test parent(m_named.W) == parent(m_pair.W) && m_named.df == df
        @test NoiseMetric((n1, n2); channels = (:H1, :L1)) == m_named
        f3 = range(20.0; step = df, length = length(Sv))
        for m in (
                NoiseMetric(n1; frequencies = f3),
                NoiseMetric((n1, n2); frequencies = f3),
                NoiseMetric((; H1 = n1, L1 = n2); frequencies = f3),
            )
            @test frequencies(m) === f3
        end
        @test channels(NoiseMetric(n1; channels = :H1)) == (:H1,)
        @test_throws ArgumentError NoiseMetric(())
        @test_throws ArgumentError NoiseMetric((;))

        # A tuple with a correlated member equals the sum of the separate metrics, including
        # where the models have different inactive bins.
        n3 = GaussianNoise([3.0, 0.0, 5.0], df)
        nb = GaussianNoise(Sb, df)
        x = [complex(k + c, k - 2c) for k in 1:3, c in 1:4]
        y = [complex(k * c, c - k) for k in 1:3, c in 1:4]
        joined = NoiseMetric((n3, nb, n2))
        @test dot(x, joined, y) ≈
            dot(x[:, 1], NoiseMetric(n3), y[:, 1]) +
                dot(x[:, 2:3], NoiseMetric(nb), y[:, 2:3]) +
                dot(x[:, 4], NoiseMetric(n2), y[:, 4])
    end

    # GWMatchedFiltering whitens PSDs itself, without depending on GWNoise: both must agree.
    @testset "PSD whitening agrees across packages" begin
        for S in (Sv, Sd, Sb, real.(Sb))
            W = NoiseMetric(S, df).W
            @test W ≈ whitening_factor(S)
            @test eltype(W) == eltype(whitening_factor(S))
            @test W ≈ NoiseMetric(GaussianNoise(S, df)).W
        end
        f = 1.0:0.5:3.0
        curves = (
            InterpolatedPSD([1.0, 3.0], [2.0, 6.0]),
            InterpolatedPSD([1.0, 3.0], [4.0, 8.0]),
        )
        @test NoiseMetric(curves, f).W ≈ NoiseMetric(GaussianNoise(curves, f)).W
        @test NoiseMetric(curves[1], f).W ≈ NoiseMetric(GaussianNoise(curves[1], f)).W
        @test_throws DomainError NoiseMetric(curves[1], 0.0:0.5:3.0)
    end

    # Single-channel 1D vector normalization contract.
    @testset "1D vector normalization" begin
        rng_v = Xoshiro(11)
        noise_v = GaussianNoise(Sv, df)
        buf_v = Array{eltype(noise_v)}(undef, size(noise_v))
        energy_v = 0.0
        for _ in 1:draws
            n_v = rand!(rng_v, noise_v, buf_v)
            white_v = whiten(n_v, Wv)
            @test size(white_v) == size(n_v)
            energy_v += sum(abs2, white_v)
        end
        @test energy_v / draws ≈ 2 / (2df) rtol = 0.03
        mean_snr2_v = sum(
            optimal_snr²(rand!(rng_v, noise_v, buf_v), Wv, df)
            for _ in 1:draws
        ) /
            draws
        @test mean_snr2_v ≈ 4 rtol = 0.03
        hv = ones(ComplexF64, size(noise_v))
        norm_v = sqrt(optimal_snr²(hv, Wv, df))
        rho_v = [
            dot(hv, NoiseMetric(noise_v), rand!(rng_v, noise_v, buf_v)) / norm_v
            for _ in 1:draws
        ]
        @test sum(abs2, rho_v) / draws ≈ 2 rtol = 0.03
        @test abs(sum(rho_v) / draws) < 0.05
    end
end
