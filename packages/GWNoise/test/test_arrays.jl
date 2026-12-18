using TestItems

@testsnippet Setup_arrays begin
    using LinearAlgebra
end

@testitem "Plain-array noise covariance" setup = [Common, Setup_arrays] begin
    @testset "band_psd" begin
        curve = TabulatedPSD([0, 64], [2, 2])
        f = range(0.0; step = 1.0, length = 65)
        S = band_psd(curve, f; fmin = 10.5, fmax = 30)
        @test S == [10.5 <= x <= 30 ? 2.0 : 0.0 for x in f]
        full = band_psd(curve, f)
        @test full[1] == 0 && full[end] == 0 && all(==(2.0), full[2:(end - 1)])
        @test_throws ArgumentError band_psd(curve, f; fmax = 65)
        @test_throws ArgumentError band_psd(curve, f; fmin = 40, fmax = 10)
    end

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
        curve_end = TabulatedPSD([0, 64], [1, 129])
        S_end = reshape(band_psd(curve_end, range(0.0; step = 1.0, length = 65)), :, 1)
        noise_end = GaussianNoise(S_end, 1.0)
        draw_end = rand(Xoshiro(5), noise_end)
        @test size(draw_end) == size(S_end) && eltype(draw_end) == ComplexF64
        @test draw_end == rand(Xoshiro(5), noise_end)
        @test draw_end != rand(Xoshiro(6), noise_end)
        @test all(iszero, draw_end[[1, end], :])

        df = 0.25
        curve = TabulatedPSD([0, 1], [1, 2])
        Sv = band_psd(curve, range(0.0; step = df, length = 5))
        Sd = hcat(Sv, reverse(Sv) .* [1, 0, 2, 3, 1])
        for S in (Sv, Sd)
            S_copy = copy(S)
            noise = GaussianNoise(S_copy, df)
            W_expected = whitening_factor(S)
            @test size(noise) == size(S)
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
    using GWMatchedFiltering:
        whiten,
        complex_inner_product,
        noise_weighted_inner_product,
        optimal_snr_squared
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
        mean_snr2 = sum(
            optimal_snr_squared(rand!(rng, noise, buf), W, df)
            for _ in 1:draws
        ) /
            draws
        @test mean_snr2 ≈ 2nactive rtol = 0.01
    end
    # The matched-filter statistic ⟨h, n⟩/√⟨h, h⟩ has E|ρ|² = 2 (unit variance in Re and Im).
    noise_b = cases[2][1]
    h = ones(ComplexF64, size(noise_b))
    norm = sqrt(optimal_snr_squared(h, Wb, df))
    buf_b = Array{eltype(noise_b)}(undef, size(noise_b))
    rho = [
        complex_inner_product(h, rand!(rng, noise_b, buf_b), Wb, df) / norm
        for _ in 1:draws
    ]
    @test sum(abs2, rho) / draws ≈ 2 rtol = 0.03
    @test abs(sum(rho) / draws) < 0.05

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
            optimal_snr_squared(rand!(rng_v, noise_v, buf_v), Wv, df)
            for _ in 1:draws
        ) /
            draws
        @test mean_snr2_v ≈ 4 rtol = 0.03
        hv = ones(ComplexF64, size(noise_v))
        norm_v = sqrt(optimal_snr_squared(hv, Wv, df))
        rho_v = [
            complex_inner_product(hv, rand!(rng_v, noise_v, buf_v), Wv, df) / norm_v
            for _ in 1:draws
        ]
        @test sum(abs2, rho_v) / draws ≈ 2 rtol = 0.03
        @test abs(sum(rho_v) / draws) < 0.05
    end
end
