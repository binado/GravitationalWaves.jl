using TestItems

@testsnippet Setup_fourier begin
    # A storage type no backend implements: the generic AbstractFFTs fallbacks would recurse or fail obscurely.
    struct OpaqueMatrix <: AbstractMatrix{Float64}
        data::Matrix{Float64}
    end
    Base.size(a::OpaqueMatrix) = size(a.data)
    Base.getindex(a::OpaqueMatrix, i::Int, j::Int) = a.data[i, j]
end

@testitem "Physical AbstractFFTs transforms" setup = [Common, Setup_fourier] begin
    h32 = FrequencySeries(
        ones(ComplexF32, 5, 2);
        frequency_spacing = 0.5,
        time_samples = 8,
        channels = (:plus, :cross),
    )
    x32 = irfft(h32)
    @test eltype(x32) == Float32
    @test parent(x32) ≈ parent(plan_irfft(h32) * h32)

    rng = MersenneTwister(37)
    for T in (Float32, Float64), n in (7, 8, 17, 32), nc in (1, 3)
        a = randn(rng, T, n, nc)
        x = TimeSeries(
            a;
            start_time = 1126259460.125,
            sampling_interval = 0.125,
            channels = Tuple(Symbol("c", i) for i in 1:nc)
        )
        h = rfft(x)
        @test h isa FrequencySeries
        @test parent(h) ≈ rfft(a, 1) .* 0.125
        @test frequency_spacing(h) == inv(n * 0.125)
        @test epoch(h) == epoch(x)
        @test channels(h) == channels(x)
        @test parent(irfft(h, n)) ≈ a
        @test grid_metadata(irfft(h, n)) == grid_metadata(x)
        @test parent(to_timedomain(to_frequencydomain(x); nsamples = n)) ≈ a
        @test_throws ArgumentError rfft(x, 2)
        @test_throws ArgumentError ifft(h)
        @test_throws ArgumentError fft(x)
        @test_throws ArgumentError fft!(x)
        @test_throws ArgumentError to_timedomain(h[2:end, :]; nsamples = n)
        @test h[2:end, :] isa FrequencySeries
        @test_throws ArgumentError rfft(h)
        @test_throws ArgumentError irfft(x, n)
        @test_throws ArgumentError plan_rfft(h)
        @test_throws ArgumentError plan_irfft(x, n)
        @test time_samples(h) == n
        @test parent(to_timedomain(h)) ≈ a
        @test parent(irfft(h)) ≈ a
        @test parent(plan_irfft(h) * h) ≈ a
        # N and N+1 (or N-1) can share a bin count; the recorded length disambiguates.
        @test_throws ArgumentError irfft(h, n + 1)
        @test_throws ArgumentError irfft(h, n - 1)
        @test_throws ArgumentError to_timedomain(h; nsamples = n + 1)
        @test_throws ArgumentError irfft(h, 2n)
        let
            p = plan_rfft(x)
            actual = p * x
            expected = h
            @test parent(actual) ≈ parent(expected)
            @test grid_metadata(p) == grid_metadata(expected)
            raw = p * parent(x)
            @test raw ≈ parent(expected)
            target = copy(expected)
            mul!(target, p, x)
            @test parent(target) ≈ parent(expected)
            @test mul!(parent(target), p, x) === parent(target)
            @test mul!(target, p, parent(x)) === target
            wrong_epoch = FrequencySeries(
                copy(parent(target));
                grid_metadata(target)...,
                start_time = (epoch(target) - reference_time(target)) + 1,
            )
            @test_throws ArgumentError mul!(wrong_epoch, p, parent(x))
            shifted_input = TimeSeries(
                copy(parent(x));
                grid_metadata(x)...,
                start_time = (epoch(x) - reference_time(x)) + 1,
            )
            @test_throws ArgumentError mul!(parent(target), p, shifted_input)
            @test_throws ArgumentError p * expected
            inverse = plan_irfft(actual, n)
            saved = copy(parent(actual))
            @test parent(inverse * actual) ≈ a
            @test parent(actual) == saved
            @test inverse * parent(actual) ≈ a
        end
    end
    x = TimeSeries(
        randn(rng, 16, 2) .+ im .* randn(rng, 16, 2);
        start_time = -2,
        sampling_frequency = 8,
        channels = (:plus, :cross),
    )
    @test_throws ArgumentError rfft(x)
    @test_throws ArgumentError plan_fft(x)
    @test_throws ArgumentError to_frequencydomain(x)
    @test_throws ArgumentError plan_rfft(x)
    h = to_frequencydomain(real.(x))
    @test sum(abs2, parent(x)) ≈ sum(abs2, fft(parent(x), 1)) / size(x, 1)
    @test_throws ArgumentError to_frequencydomain(TimeSeries(
        ones(1);
        start_time = 0,
        sampling_frequency = 1,
        channels = (:H1,),
    ))
    @test_throws DimensionMismatch mul!(zeros(1, 1), plan_rfft(real.(x)), parent(real.(x)))
    @test to_timedomain(h; nsamples = 16) isa TimeSeries
    bins = frequency_bins(h; fmin = 1.1, fmax = 2.6)
    full = copy(h)
    fill!(full, 0)
    full[bins, :] = h[bins, :]
    reference = zeros(eltype(h), size(h))
    reference[bins, :] = parent(h)[bins, :]
    @test parent(irfft(full, 16)) ≈ irfft(reference, 16, 1) .* (16 * frequency_spacing(h))
end

@testitem "Recorded time length" setup = [Common, Setup_fourier] begin
    x = TimeSeries(
        randn(MersenneTwister(5), 8);
        start_time = 0,
        sampling_interval = 0.25,
        channels = (:H1,),
    )
    h = rfft(x)
    # Spectra that did not come from a series FFT leave the length unrecorded and need it explicitly.
    bare = FrequencySeries(
        copy(parent(h));
        start_time = 0,
        frequency_spacing = frequency_spacing(h),
        channels = (:H1,),
    )
    @test time_samples(bare) === nothing
    @test_throws ArgumentError irfft(bare)
    @test_throws ArgumentError to_timedomain(bare)
    @test irfft(bare, 8) isa TimeSeries
    @test irfft(bare, 9) isa TimeSeries
    # Recorded and unrecorded spectra share a grid; two different recorded lengths do not.
    @test check_same_grid(h, bare) === nothing
    odd = FrequencySeries(copy(parent(h)); grid_metadata(h)..., time_samples = 9)
    @test_throws ArgumentError check_same_grid(h, odd)
    @test_throws DimensionMismatch FrequencySeries(
        copy(parent(h));
        grid_metadata(h)...,
        time_samples = 6,
    )
    @test_throws ArgumentError FrequencySeries(
        copy(parent(h));
        grid_metadata(h)...,
        time_samples = 1,
    )
    # Arithmetic and full-row slices keep the record; contiguous bands do too.
    @test time_samples(h .+ h) == 8
    @test time_samples(h[:, :]) == 8
    @test time_samples(2h) == 8
    @test time_samples(h[2:end, :]) == 8
end

@testitem "Series assignment checks the destination grid" setup = [
    Common,
    Setup_fourier,
] begin
    x = TimeSeries(
        reshape(collect(1.0:16.0), 8, 2);
        start_time = 100,
        sampling_interval = 0.25,
        channels = (:H1, :L1),
    )
    out = copy(x)
    out[:, :] = 2x
    @test parent(out) == 2 .* parent(x)
    shifted = TimeSeries(copy(parent(x)); grid_metadata(x)..., start_time = 101)
    @test_throws ArgumentError (out[:, :] = shifted)
    # Label-indexed assignment compares against the selected channel only.
    single = TimeSeries(
        ones(8, 1);
        start_time = 100,
        sampling_interval = 0.25,
        channels = (:L1,),
    )
    out[Var = At([:L1])] = single
    @test all(==(1), parent(out)[:, 2])
    wrong = TimeSeries(
        ones(8, 1);
        start_time = 100,
        sampling_interval = 0.25,
        channels = (:H1,),
    )
    @test_throws ArgumentError (out[Var = At([:L1])] = wrong)
    # Validation must not copy the destination block.
    big = TimeSeries(
        zeros(100_000, 2);
        start_time = 0,
        sampling_interval = 1,
        channels = (:H1, :L1),
    )
    src = copy(big)
    big[:, :] = src
    @test @allocated(big[:, :] = src) < 10_000
end

@testitem "Missing AbstractFFTs backend" setup = [Common, Setup_fourier] begin
    @test GWSeries.backend_loaded(AbstractFFTs.plan_rfft, Tuple{Matrix{Float64}, Int})
    @test GWSeries.backend_loaded(
        AbstractFFTs.plan_brfft,
        Tuple{Matrix{ComplexF64}, Int, Int},
    )
    opaque = OpaqueMatrix(randn(MersenneTwister(2), 8, 1))
    @test !GWSeries.backend_loaded(AbstractFFTs.plan_rfft, Tuple{OpaqueMatrix, Int})
    @test !GWSeries.backend_loaded(AbstractFFTs.plan_brfft, Tuple{OpaqueMatrix, Int, Int})
    @test_throws "no AbstractFFTs backend" GWSeries.require_backend(opaque, false)
    @test_throws "no AbstractFFTs backend" GWSeries.require_backend(opaque, true)
    # rfft reads the wrapped storage directly; the plans and irfft copy into ordinary arrays first.
    x = TimeSeries(opaque; start_time = 0, sampling_interval = 0.25, channels = (:H1,))
    @test_throws "no AbstractFFTs backend" rfft(x)
end

@testitem "Named FFT dimensions" setup = [Common, Setup_fourier] begin
    x = TimeSeries(
        reshape(collect(1.0:16.0), 8, 2);
        start_time = 100,
        sampling_interval = 0.25,
        channels = (:H1, :L1),
    )
    h = rfft(x, 1)
    for d in (1, 𝑡(), 𝑡, :𝑡, Val(:𝑡), Val{1}, Val((1,)), (𝑡,), [𝑡], (:𝑡,), [1])
        actual = rfft(x, d)
        @test parent(actual) ≈ parent(h)
        @test grid_metadata(actual) == grid_metadata(h)
    end
    for d in (1, 𝑓(), 𝑓, :𝑓, Val(:𝑓), Val{1}, Val((1,)), (𝑓,), [𝑓], (:𝑓,), [1])
        actual = irfft(h, 8, d)
        @test parent(actual) ≈ parent(irfft(h, 8, 1))
        @test grid_metadata(actual) == grid_metadata(x)
    end
    for d in (2, Var(), Var, :Var, Val(:Var), (1, 2), [1, 2], (), Int[], :unknown, 0, 3)
        @test_throws ArgumentError rfft(x, d)
        @test_throws ArgumentError irfft(h, 8, d)
    end
    @test_throws ArgumentError rfft(x, 𝑓)
    @test_throws ArgumentError irfft(h, 8, 𝑡)
end

@testitem "Explicit frequency band padding" setup = [Common] begin
    for n in (8, 9)
        x = TimeSeries(
            randn(n, 2);
            sampling_frequency = n,
            start_time = 100,
            channels = (:H1, :L1),
        )
        h = rfft(x)
        for bins in (2:4, 1:4, 2:5)
            band = view(h, bins, :)
            @test_throws ArgumentError irfft(band)
            @test_throws ArgumentError plan_irfft(band)
            @test_throws ArgumentError pad(band; time_samples = n + 1)
            full = pad(band)
            expected = zero(parent(h))
            expected[bins, :] .= parent(h)[bins, :]
            @test grid_metadata(full) == grid_metadata(h)
            @test parent(full) == expected
            @test parent(irfft(full)) ≈ irfft(expected, n, 1) .* n
            @test parent(plan_irfft(full) * full) ≈ parent(irfft(full))
        end
    end
    meta = (; start_time = 0, channels = (:plus,), frequency_spacing = 0.1)
    band = FrequencySeries(ones(3); meta..., minimum_frequency = 0.3)
    @test_throws ArgumentError pad(band)
    @test_throws ArgumentError irfft(band, 4)
    @test_throws ArgumentError plan_irfft(band, 4)
    @test_throws DimensionMismatch pad(band; time_samples = 8)
    @test vec(parent(pad(band; time_samples = 10))) == [0, 0, 0, 1, 1, 1]
    offgrid = FrequencySeries(ones(3); meta..., minimum_frequency = 0.35)
    @test_throws ArgumentError pad(offgrid; time_samples = 16)
    @test_throws ArgumentError band .+ offgrid
    @test_throws ArgumentError FrequencySeries(ones(3); meta..., minimum_frequency = -1)
end

@testitem "AbstractFFTs plan API" setup = [Common] begin
    rng = MersenneTwister(11)
    for n in (7, 8), nc in (1, 2)
        a = randn(rng, n, nc)
        x = TimeSeries(
            a;
            start_time = 100.5,
            sampling_interval = 0.125,
            channels = Tuple(Symbol(:c, i) for i in 1:nc)
        )
        p = plan_rfft(x)
        @test p isa AbstractFFTs.Plan{Float64}
        @test eltype(p) == Float64
        @test size(p) == size(x)
        @test AbstractFFTs.output_size(p) == (n ÷ 2 + 1, nc)
        h = p * x
        @test h isa FrequencySeries
        @test parent(h) ≈ parent(rfft(x))
        @test grid_metadata(h) == grid_metadata(rfft(x))
        @test parent(x) == a
        # The inverse is the opposite plan between the same grids.
        q = inv(p)
        @test q isa AbstractFFTs.Plan{ComplexF64}
        @test size(q) == AbstractFFTs.output_size(p) &&
            AbstractFFTs.output_size(q) == size(p)
        back = q * h
        @test back isa TimeSeries
        @test parent(back) ≈ a
        @test grid_metadata(back) == grid_metadata(x)
        @test q.scale ≈ n * frequency_spacing(h)
        @test inv(q).scale ≈ sampling_interval(x)
        @test parent(inv(q) * x) ≈ parent(h)
        @test grid_metadata(inv(q)) == grid_metadata(p)
        # A spectrum without a recorded length gets one from the inverse's inverse.
        bare = FrequencySeries(copy(parent(h)); grid_metadata(h)..., time_samples = nothing)
        qb = plan_irfft(bare, n)
        @test time_samples(inv(qb) * (qb * bare)) == n
        @test_throws ArgumentError plan_irfft(bare)
        @test parent(plan_irfft(h) * h) ≈ a
        # Preallocated output through mul!, with series or raw storage.
        out = similar(h)
        @test mul!(out, p, x) === out
        @test parent(out) ≈ parent(h)
        raw = zeros(ComplexF64, n ÷ 2 + 1, nc)
        @test mul!(raw, p, a) === raw
        @test raw ≈ parent(h)
        @test_throws ArgumentError mul!(out, p, h)
        @test_throws ArgumentError p * h
        @test_throws ArgumentError q * x
        @test_throws DimensionMismatch p * zeros(n + 1, nc)
        @test_throws ArgumentError plan_rfft(h)
        @test_throws ArgumentError plan_irfft(x, n)
        @test_throws ArgumentError plan_rfft(x, 2)
        @test ldiv!(zeros(n, nc), p, parent(h)) ≈ a
    end
    @test !isdefined(GWSeries, :plan_to_frequencydomain) && !isdefined(GWSeries, :transform)
end
