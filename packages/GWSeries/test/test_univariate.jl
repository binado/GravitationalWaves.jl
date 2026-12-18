using TestItems

@testitem "Univariate series construction and slicing" setup = [Common] begin
    v = collect(1.0:8.0)
    u = TimeSeries(
        v;
        channel = :H1,
        start_time = 0.5,
        reference_time = 10,
        sampling_frequency = 8,
    )
    @test u isa TimeSeries{Float64, 1}
    @test u isa AbstractVector{Float64}
    @test parent(u) === v
    @test size(u) == (8,)
    @test channels(u) == (:H1,)
    @test length(dims(u)) == 1
    @test refdims(u) isa Tuple{Var}
    @test epoch(u) == 10.5
    @test sampling_interval(u) == 0.125
    meta = grid_metadata(u)
    @test meta.channel === :H1
    @test !haskey(meta, :channels)
    raw, m = flatten(u)
    @test raw === v
    @test grid_metadata(TimeSeries(raw; m...)) == meta
    @test TimeSeries(raw; m...) isa TimeSeries{Float64, 1}
    # Positional constructors share the validated grid path.
    p = TimeSeries(v, TimeGrid(0.5, 0.125, 8; reference = 10), :H1)
    @test p == u && grid_metadata(p) == meta
    @test_throws DimensionMismatch TimeSeries(v, TimeGrid(0.5, 0.125, 7), :H1)
    @test_throws ArgumentError TimeSeries(
        v;
        channel = :H1,
        channels = (:H1,),
        sampling_interval = 1,
    )
    @test_throws ArgumentError TimeSeries(v; sampling_interval = 1)
    @test_throws ArgumentError TimeSeries(
        reshape(v, 4, 2);
        channel = :H1,
        sampling_interval = 1,
    )
    # The `channels` keyword keeps the one-column storage of a vector.
    @test size(TimeSeries(v; channels = (:H1,), sampling_interval = 1)) == (8, 1)

    # A column slice of a matrix series is univariate, with the channel in the refdims.
    m2 = TimeSeries(
        reshape(collect(1.0:16.0), 8, 2);
        start_time = 0.5,
        reference_time = 10,
        sampling_frequency = 8,
        channels = (:H1, :L1),
    )
    col = m2[Var = At(:L1)]
    @test col isa TimeSeries{Float64, 1}
    @test channels(col) == (:L1,)
    @test parent(col) == 9.0:16.0
    @test grid_metadata(col) ==
        merge(Base.structdiff(grid_metadata(m2), (; channels = nothing)), (; channel = :L1))
    @test m2[:, 1] isa TimeSeries{Float64, 1}
    # Time slices keep the series and the channel; a row slice is just labelled values.
    @test u[2:5] isa TimeSeries{Float64, 1}
    @test channels(u[2:5]) == (:H1,)
    @test start_time(u[2:5]) == 0.5 + 0.125
    @test !(m2[3, :] isa AbstractSeries)
    @test !(rebuild(u; refdims = ()) isa AbstractSeries)
    @test !(rebuild(u; refdims = (Var([:a, :b]),)) isa AbstractSeries)
    # Unary operations keep the series; reorderings do not.
    @test (u .+ 1) isa TimeSeries{Float64, 1}
    @test map(abs2, u) isa TimeSeries{Float64, 1}
    @test !(reverse(u) isa AbstractSeries)
    @test crop(u; start = 0.625, stop = 1.125) isa TimeSeries{Float64, 1}
    @test nsamples(crop(u; start = 0.625, stop = 1.125)) == 4
    padded = pad(u; before = 2, after = 1)
    @test padded isa TimeSeries{Float64, 1}
    @test parent(padded) == [0.0; 0.0; v; 0.0]
    @test start_time(padded) == 0.5 - 2 * 0.125
    @test channels(timeshift(u, 3)) == (:H1,)
    @test reference_time(reference_time(reference_time(u, 12), 10)) == 10

    h = FrequencySeries(
        complex.(v);
        channel = :V1,
        frequency_spacing = 0.5,
        start_time = 1,
        time_samples = 14,
    )
    @test h isa FrequencySeries{ComplexF64, 1}
    @test channels(h) == (:V1,)
    @test grid_metadata(FrequencySeries(flatten(h)[1]; grid_metadata(h)...)) ==
        grid_metadata(h)
    @test h[2:4] isa FrequencySeries{ComplexF64, 1}
    @test time_samples(h[2:4]) == 14
    @test pad(h[1:4]; time_samples = 14) isa FrequencySeries{ComplexF64, 1}
    @test_throws DimensionMismatch FrequencySeries(
        v;
        frequencies = 0.0:0.5:2.0,
        channel = :V1,
    )
end

@testitem "Univariate series broadcasting with matrices" setup = [Common] begin
    a = reshape(collect(1.0:16.0), 8, 2)
    kw = (; sampling_interval = 0.125, start_time = 0.0, reference_time = 5)
    s = TimeSeries(a; kw..., channels = (:H1, :L1))
    u = TimeSeries(a[:, 1]; kw..., channel = :H1)
    sum_series = u .+ u
    @test sum_series isa TimeSeries{Float64, 1}
    @test parent(sum_series) == 2 .* a[:, 1]
    @test u + u isa TimeSeries{Float64, 1}
    # A matrix and a vector broadcast over the shared time dimension.
    mixed = s .+ u
    @test mixed isa TimeSeries{Float64, 2}
    @test parent(mixed) == a .+ a[:, 1]
    # Grid mismatches keep their labelled errors.
    later = TimeSeries(a[:, 1]; kw..., start_time = 0.125, channel = :H1)
    @test_throws "epochs differ" u .+ later
    @test_throws "epochs differ" s .+ later
    @test_throws "epochs differ" later .+ s
    other = TimeSeries(a[:, 1]; kw..., reference_time = 6, channel = :H1)
    @test_throws "reference times differ" u .+ other
    @test_throws "reference times differ" s .+ other
    @test_throws ArgumentError check_same_grid(u, TimeSeries(a[:, 1]; kw..., channel = :L1))
    @test_throws ArgumentError check_same_grid(u, rfft(u))
    @test check_same_grid(u, u .+ 1) === nothing
end

@testitem "Univariate Fourier transforms and windows" setup = [Common] begin
    rng = MersenneTwister(5)
    for T in (Float32, Float64), n in (7, 8, 33)
        a = randn(rng, T, n)
        x = TimeSeries(
            a;
            channel = :H1,
            start_time = 1126259460.125,
            sampling_interval = 0.125,
        )
        h = rfft(x)
        @test h isa FrequencySeries{<:Complex, 1}
        @test parent(h) ≈ rfft(a) .* T(0.125)
        @test channels(h) == (:H1,)
        @test time_samples(h) == n
        @test parent(h) ≈
            parent(rfft(TimeSeries(
                reshape(a, :, 1);
                start_time = 1126259460.125,
                sampling_interval = 0.125,
                channels = (:H1,),
            )))[:, 1]
        back = irfft(h)
        @test back isa TimeSeries{<:Real, 1}
        @test parent(back) ≈ a
        @test grid_metadata(back) == grid_metadata(x)
        @test parent(to_timedomain(to_frequencydomain(x))) ≈ a
        plan = plan_rfft(x)
        @test parent(plan * x) ≈ parent(h)
        out = FrequencySeries(zeros(Complex{T}, n ÷ 2 + 1); grid_metadata(h)...)
        mul!(out, plan, x)
        @test parent(out) ≈ parent(h)
        inverse = plan_irfft(h)
        @test parent(inverse * h) ≈ a
        @test_throws ArgumentError rfft(h)
    end
    td = TimeSeries(ones(16); channel = :H1, sampling_interval = 0.5)
    w = PlanckWindow(td; start_width = 1.5, end_width = 1.5)
    @test check_compatible(td, w) === nothing
    @test check_data(td, ones(16)) === nothing
    @test_throws DimensionMismatch check_data(td, ones(16, 2))
    tapered = apply_window(w, td)
    @test tapered isa TimeSeries{Float64, 1}
    @test parent(tapered) == w.weights
    out = similar(td)
    @test apply_window!(out, w, td) === out
    @test parent(out) == w.weights
    @test apply_window(w, parent(td)) == w.weights
end

@testitem "Univariate series under AD" tags = [:ad] setup = [Common] begin
    using ForwardDiff, Mooncake, DifferentiationInterface
    n, dt = 9, 0.25
    a = sin.(1.0:n)
    fourier(x) = parent(to_frequencydomain(TimeSeries(
        x;
        channel = :H1,
        start_time = 0.0,
        sampling_interval = dt,
    )))
    dft = [dt * cis(-2π * k * j / n) for k in 0:(n ÷ 2), j in 0:(n - 1)]
    @test fourier(a) ≈ dft * a
    weights = (0.3 .+ 0.2im) .* ones(n ÷ 2 + 1)
    loss(x) = sum(real, conj.(weights) .* fourier(x))
    expected = real.(adjoint(dft) * weights)
    for backend in (AutoForwardDiff(), AutoMooncake(; config = nothing))
        @test gradient(loss, backend, a) ≈ expected
    end
end
