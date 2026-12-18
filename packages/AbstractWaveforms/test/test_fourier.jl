using TestItems

# Analytic mocks: a Gaussian-enveloped sinusoid peaking at `params.τ` (plus: cosine, cross:
# sine) and its closed-form continuous Fourier transform.
@testsnippet FourierMocks begin
    using FFTW
    using AbstractWaveforms: approximant, reference_frequency, supports_time_domain, supports_frequency_domain
    using AbstractWaveforms: spin_support, supports_tides, is_differentiable, supports_mode_array, supports_amplitude_phase

    const σ = 0.05
    const f0 = 40.0
    const fs = 1024.0
    # The model span of the time-domain mock: SPAN seconds starting at the peak-relative SPAN_START.
    const SPAN_START = -0.37
    const SPAN = 0.8

    pulse_plus(t) = exp(-t^2 / (2σ^2)) * cospi(2 * f0 * t)
    pulse_cross(t) = exp(-t^2 / (2σ^2)) * sinpi(2 * f0 * t)
    gauss_hat(f) = σ * sqrt(2π) * exp(-2π^2 * σ^2 * f^2)
    plus_hat(f) = complex((gauss_hat(f - f0) + gauss_hat(f + f0)) / 2)
    cross_hat(f) = (gauss_hat(f - f0) - gauss_hat(f + f0)) / 2im

    analytic_td(t, p) = hcat(p.a .* pulse_plus.(t .- p.τ), p.a .* pulse_cross.(t .- p.τ))
    analytic_fd(f, p) = hcat(p.a .* plus_hat.(f) .* cis.(-2π .* f .* p.τ), p.a .* cross_hat.(f) .* cis.(-2π .* f .* p.τ))
    in_band(f, lo, hi) = lo <= f <= hi

    # Time-domain only; counts every backend evaluation.
    struct PulseTD <: AbstractWaveformGenerator
        minimum::Float64
        maximum::Union{Nothing, Float64}
        calls::Base.RefValue{Int}
    end
    PulseTD(; minimum_frequency = 0.0, maximum_frequency = nothing) = PulseTD(minimum_frequency, maximum_frequency, Ref(0))
    AbstractWaveforms.approximant(::PulseTD) = "PulseTD"
    AbstractWaveforms.reference_frequency(::PulseTD) = 20.0
    AbstractWaveforms.minimum_frequency(g::PulseTD) = g.minimum
    AbstractWaveforms.maximum_frequency(g::PulseTD) = g.maximum
    AbstractWaveforms.supports_time_domain(::PulseTD) = true
    AbstractWaveforms.spin_support(::PulseTD) = :precessing
    AbstractWaveforms.supports_tides(::PulseTD) = true
    AbstractWaveforms.is_differentiable(::PulseTD) = true
    function AbstractWaveforms.validate_parameters(f::AbstractRange{Float64}, params::NamedTuple, ::PulseTD)
        haskey(params, :a) || throw(ArgumentError("PulseTD needs an amplitude a"))
        return nothing
    end
    function AbstractWaveforms.hphc_td(t::AbstractVector{<:Real}, params::NamedTuple, g::PulseTD)
        g.calls[] += 1
        return analytic_td(t, params)
    end
    function AbstractWaveforms.hphc_td(g::PulseTD, params::NamedTuple; dt)
        g.calls[] += 1
        t = range(SPAN_START; step = dt, length = round(Int, SPAN / dt))
        return TimeSeries(analytic_td(t, params); start_time = first(t), sampling_interval = dt, channels = (:plus, :cross))
    end

    # Frequency-domain only, with the closed-form spectrum; counts every backend evaluation.
    struct PulseFD <: AbstractWaveformGenerator
        calls::Base.RefValue{Int}
    end
    PulseFD() = PulseFD(Ref(0))
    AbstractWaveforms.approximant(::PulseFD) = "PulseFD"
    AbstractWaveforms.reference_frequency(::PulseFD) = 20.0
    AbstractWaveforms.minimum_frequency(::PulseFD) = 0.0
    AbstractWaveforms.maximum_frequency(::PulseFD) = nothing
    AbstractWaveforms.supports_frequency_domain(::PulseFD) = true
    function AbstractWaveforms.hphc_fd(f::AbstractRange{Float64}, params::NamedTuple, g::PulseFD)
        g.calls[] += 1
        step(f) <= 2.0 || throw(ArgumentError("PulseFD needs a frequency spacing of at most 2 Hz"))
        return analytic_fd(f, params)
    end

    # Replays a stored time series as its model span, to close the FD → TD → FD round trip.
    struct Tabulated{S <: TimeSeries} <: AbstractWaveformGenerator
        series::S
    end
    AbstractWaveforms.minimum_frequency(::Tabulated) = 0.0
    AbstractWaveforms.maximum_frequency(::Tabulated) = nothing
    AbstractWaveforms.supports_time_domain(::Tabulated) = true
    function AbstractWaveforms.hphc_td(g::Tabulated, params::NamedTuple; dt)
        dt ≈ sampling_interval(g.series) || throw(ArgumentError("tabulated at a different sampling interval"))
        return g.series
    end

    # Storage that no FFT backend implements, to reach GWSeries' missing-backend error.
    struct OpaqueMatrix <: AbstractMatrix{Float64}
        data::Matrix{Float64}
    end
    Base.size(a::OpaqueMatrix) = size(a.data)
    Base.getindex(a::OpaqueMatrix, i::Int, j::Int) = a.data[i, j]
    Base.setindex!(a::OpaqueMatrix, x, i::Int, j::Int) = setindex!(a.data, x, i, j)
    Base.similar(::OpaqueMatrix, ::Type{Float64}, dims::Dims{2}) = OpaqueMatrix(Matrix{Float64}(undef, dims))

    struct OpaqueTD <: AbstractWaveformGenerator end
    AbstractWaveforms.minimum_frequency(::OpaqueTD) = 0.0
    AbstractWaveforms.maximum_frequency(::OpaqueTD) = nothing
    AbstractWaveforms.supports_time_domain(::OpaqueTD) = true
    function AbstractWaveforms.hphc_td(::OpaqueTD, params::NamedTuple; dt)
        data = OpaqueMatrix(zeros(8, 2))
        return TimeSeries(data; start_time = -4dt, sampling_interval = dt, channels = (:plus, :cross))
    end

    const P = (; a = 2.0, τ = 0.03)

    # The band of an `n`-sample real FFT at `fs`, starting `offset` bins above DC.
    function band_grid(n; offset = 10, len = 200, kwargs...)
        df = fs / n
        return SpectralGrid(range(offset * df; step = df, length = len); time_samples = n, kwargs...)
    end
end

@testitem "TD → FD matches the analytic transform" setup = [Common, FourierMocks] begin
    for n in (4095, 4096)
        g = PulseTD()
        w = FourierTransformed(g)
        # A band starting above DC; the model span starts at SPAN_START = -0.37 s, not at the peak.
        grid = band_grid(n)
        f = parent(grid)
        @test first(f) > 0
        H = hphc(grid, P, w)
        @test size(H) == (length(f), 2)
        @test eltype(H) <: Complex
        @test isapprox(H, analytic_fd(f, P); atol = 1.0e-10)
        # The full band from DC to Nyquist.
        full = SpectralGrid(range(0.0; step = fs / n, length = n ÷ 2 + 1); time_samples = n)
        @test isapprox(hphc(full, P, w), analytic_fd(parent(full), P); atol = 1.0e-10)
    end
end

@testitem "TD → FD zeroes bins outside the frequency bounds" setup = [Common, FourierMocks] begin
    n = 4096
    g = PulseTD(; minimum_frequency = 30.0, maximum_frequency = 45.0)
    w = FourierTransformed(g)
    grid = band_grid(n)
    f = parent(grid)
    H = hphc(grid, P, w)
    inside = in_band.(f, 30.0, 45.0)
    @test any(inside) && !all(inside)
    @test all(iszero, H[.!inside, :])
    @test isapprox(H[inside, :], analytic_fd(f[inside], P); atol = 1.0e-10)
    @test frequency_bounds(w, f) == (30.0, 45.0)
end

@testitem "TD → FD taper composition" setup = [Common, FourierMocks] begin
    for n in (4095, 4096)
        taper = (0.35, 0.3)
        g = PulseTD()
        w = FourierTransformed(g; taper)
        grid = band_grid(n)
        f = parent(grid)
        dt = inv(n * step(f))
        H = hphc(grid, P, w)
        # Explicit composition: Planck window via apply_window, zero padding, physical rfft, rephasing.
        ht = AbstractWaveforms.hphc_td(g, P; dt)
        tapered = apply_window(PlanckWindow(ht; start_width = taper[1], end_width = taper[2]), ht)
        padded = vcat(parent(tapered), zeros(n - nsamples(ht), 2))
        offset = round(Int, first(f) / step(f))
        spectrum = rfft(padded, 1)[(offset + 1):(offset + length(f)), :] .* dt
        expected = spectrum .* cis.(-2π .* f .* start_time(ht))
        @test isapprox(H, expected; atol = 1.0e-12)
        # The taper reaches into the pulse, so it changes the spectrum.
        @test !isapprox(H, hphc(grid, P, FourierTransformed(g)); atol = 1.0e-6)
    end
    # A zero taper is the identity.
    grid = band_grid(4096)
    @test isapprox(hphc(grid, P, FourierTransformed(PulseTD(); taper = (0, 0))), hphc(grid, P, FourierTransformed(PulseTD())); atol = 1.0e-14)
end

@testitem "FD → TD matches analytic samples" setup = [Common, FourierMocks] begin
    for n in (1000, 1001), t0 in (-0.37, -0.45)
        g = PulseFD()
        v = FourierTransformed(g)
        tgrid = TimeGrid(t0, 1 / fs, n; reference = 1.0e9)
        h = hphc(tgrid, P, v)
        @test size(h) == (n, 2)
        @test eltype(h) <: Real
        @test isapprox(h, analytic_td(parent(tgrid), P); atol = 1.0e-10)
    end
end

@testitem "FD → TD → FD round trip" setup = [Common, FourierMocks] begin
    for n in (1000, 1001)
        dt = 1 / fs
        v = FourierTransformed(PulseFD())
        series = TimeSeries(zeros(n, 1); start_time = -0.37, sampling_interval = dt, channels = (:H1,))
        ht = hphc(series, P, v)
        # N dt contains the signal, so the series transforms back to the input spectrum.
        df = inv(n * dt)
        f = range(10df; step = df, length = 200)
        back = hphc(SpectralGrid(f; time_samples = n), P, FourierTransformed(Tabulated(ht)))
        @test isapprox(back, hphc(SpectralGrid(f), P, PulseFD()); atol = 1.0e-10)
    end
end

@testitem "model span of a wrapper" setup = [Common, FourierMocks] begin
    g = PulseTD()
    w = FourierTransformed(g)
    span = hphc(P, w; dt = 1 / fs)
    @test span isa TimeSeries
    @test span == AbstractWaveforms.hphc_td(g, P; dt = 1 / fs)
    @test start_time(span) == SPAN_START
    @test_throws "frequency-domain model" hphc(P, FourierTransformed(PulseFD()); dt = 1 / fs)
    @test_throws ArgumentError hphc(P, FourierTransformed(PulseFD()); dt = 1 / fs)
end

@testitem "native paths of a wrapper" setup = [Common, FourierMocks] begin
    f = range(0.0; step = 0.25, length = 400)
    fd = PulseFD()
    v = FourierTransformed(fd)
    @test hphc(SpectralGrid(f), P, v) == hphc(SpectralGrid(f), P, fd)
    @test AbstractWaveforms.hphc_fd(f, P, v) == AbstractWaveforms.hphc_fd(f, P, fd)
    out = fill(complex(NaN, NaN), length(f), 2)
    @test hphc!(out, SpectralGrid(f), P, v) === out
    @test out == hphc(SpectralGrid(f), P, fd)
    fs_series = FrequencySeries(zeros(length(f)); frequency_spacing = 0.25, channel = :H1)
    @test hphc(fs_series, P, v) == hphc(fs_series, P, fd)

    td = PulseTD()
    w = FourierTransformed(td)
    tgrid = TimeGrid(-0.37, 1 / fs, 512)
    @test hphc(tgrid, P, w) == hphc(tgrid, P, td)
    @test AbstractWaveforms.hphc_td(parent(tgrid), P, w) == AbstractWaveforms.hphc_td(parent(tgrid), P, td)
    out = fill(NaN, 512, 2)
    @test hphc!(out, tgrid, P, w) === out
    @test out == hphc(tgrid, P, td)
    @test AbstractWaveforms.hphc_td!(fill(NaN, 512, 2), parent(tgrid), P, w) == out
    ts = TimeSeries(zeros(512); start_time = -0.37, sampling_interval = 1 / fs, channel = :H1)
    @test hphc(ts, P, w) == hphc(ts, P, td)
end

@testitem "wrapper accessors and show" setup = [Common, FourierMocks] begin
    g = PulseTD(; minimum_frequency = 15.0, maximum_frequency = 300.0)
    w = FourierTransformed(g)
    @test approximant(w) == "PulseTD"
    @test reference_frequency(w) == 20.0
    @test minimum_frequency(w) == 15.0
    @test maximum_frequency(w) == 300.0
    @test spin_support(w) === :precessing
    @test supports_tides(w) === true
    @test is_differentiable(w) === true
    @test supports_frequency_domain(w) && supports_time_domain(w)
    @test supports_mode_array(w) === false
    @test supports_amplitude_phase(w) === false
    f = 0.0:1.0:10.0
    @test validate_parameters(f, P, w) === nothing
    @test_throws "amplitude a" validate_parameters(f, (; τ = 0.0), w)
    @test sprint(show, w) == "FourierTransformed(" * sprint(show, g) * "; taper=nothing)"
    wt = FourierTransformed(g; taper = (1, 0))
    @test wt.taper === (1.0, 0.0)
    @test sprint(show, wt) == "FourierTransformed(" * sprint(show, g) * "; taper=(1.0, 0.0))"
    @test w isa AbstractWaveformGenerator
end

@testitem "FourierTransformed construction errors" setup = [Common, FourierMocks] begin
    @test_throws "supports both domains" FourierTransformed(Counting())
    @test_throws "supports neither domain" FourierTransformed(FallbackGenerator())
    # A wrapper declares both domains, so wrappers do not nest.
    @test_throws ArgumentError FourierTransformed(FourierTransformed(PulseTD()))
    @test_throws ArgumentError FourierTransformed(FourierTransformed(PulseFD()))
    @test_throws "only to time-domain" FourierTransformed(PulseFD(); taper = (0.1, 0.0))
    @test_throws ArgumentError FourierTransformed(PulseFD(); taper = (0.0, 0.0))
    for taper in (0.1, (0.1,), (0.1, 0.2, 0.3), [0.1, 0.2], ("a", "b"), (0.1, nothing))
        @test_throws "tuple of reals" FourierTransformed(PulseTD(); taper)
    end
    for taper in ((-0.1, 0.0), (0.0, -1), (Inf, 0.0), (0.0, NaN))
        @test_throws "finite and nonnegative" FourierTransformed(PulseTD(); taper)
    end
end

@testitem "TD → FD errors" setup = [Common, FourierMocks] begin
    w = FourierTransformed(PulseTD())
    p = P
    # The grid must record its time length.
    f = range(10.0; step = 0.25, length = 200)
    @test_throws "time_samples" hphc(SpectralGrid(f), p, w)
    @test_throws "time_samples" hphc!(zeros(ComplexF64, 200, 2), SpectralGrid(f), p, w)
    @test_throws "time_samples" hphc(FrequencySeries(zeros(200); frequency_spacing = 0.25, minimum_frequency = 10.0, channel = :H1), p, w)
    # Hooks get raw ranges and never transform.
    @test_throws "never transform" AbstractWaveforms.hphc_fd(f, p, w)
    @test_throws ArgumentError AbstractWaveforms.hphc_fd!(zeros(ComplexF64, 200, 2), f, p, w)
    # The model span (819 samples) is longer than the 512 samples of the grid.
    short = SpectralGrid(range(0.0; step = fs / 512, length = 257); time_samples = 512)
    @test_throws "more than the 512 time samples" hphc(short, p, w)
    # Taper widths must fit in the 0.8 s model span.
    @test_throws "taper widths must fit" hphc(band_grid(4096), p, FourierTransformed(PulseTD(); taper = (0.5, 0.5)))
    # Without a backend for the storage type, GWSeries' error surfaces.
    opaque = FourierTransformed(OpaqueTD())
    @test_throws "no AbstractFFTs backend" hphc(SpectralGrid(range(0.0; step = 1.0, length = 9); time_samples = 16), p, opaque)
end

@testitem "FD → TD errors" setup = [Common, FourierMocks] begin
    v = FourierTransformed(PulseFD())
    tgrid = TimeGrid(-0.37, 1 / fs, 64)
    single = TimeGrid(-0.37, 1 / fs, 1)
    @test_throws "at least two time samples" hphc(single, P, v)
    @test_throws "at least two time samples" hphc!(zeros(1, 2), single, P, v)
    @test_throws "never transform" AbstractWaveforms.hphc_td(parent(tgrid), P, v)
    @test_throws ArgumentError AbstractWaveforms.hphc_td!(zeros(64, 2), parent(tgrid), P, v)
    @test_throws ArgumentError AbstractWaveforms.hphc_td(collect(parent(tgrid)), P, v)
    ts = TimeSeries(zeros(64, 2); start_time = -0.37, sampling_interval = 1 / fs, channels = (:plus, :cross))
    @test_throws "no keyword arguments" hphc(tgrid, P, v; scale = 2.0)
    @test_throws "no keyword arguments" hphc(ts, P, v; scale = 2.0)
    @test_throws "no keyword arguments" hphc!(zeros(64, 2), tgrid, P, v; scale = 2.0)
    @test_throws "no keyword arguments" hphc!(zeros(64, 2), ts, P, v; scale = 2.0)
    @test_throws "no keyword arguments" hphc!(ts, P, v; scale = 2.0)
    # Inner FD grid restrictions surface as the inner generator's own errors.
    @test_throws "at most 2 Hz" hphc(tgrid, P, v)
end

@testitem "series metadata of transformed results" setup = [Common, FourierMocks] begin
    n = 4096
    grid = band_grid(n)
    f = parent(grid)
    w = FourierTransformed(PulseTD())
    for series in (
            FrequencySeries(zeros(length(f)); start_time = 3.0, reference_time = 1.0e9, frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channel = :H1),
            FrequencySeries(zeros(ComplexF64, length(f), 3); start_time = 3.0, frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:H1, :L1, :V1)),
        )
        h = hphc(series, P, w)
        @test h isa FrequencySeries
        @test channels(h) == (:plus, :cross)
        @test frequencies(h) == frequencies(series)
        @test time_samples(h) == n
        @test start_time(h) == 0.0 && reference_time(h) == 0.0 && epoch(h) == 0.0
        @test parent(h) == hphc(grid, P, w)
    end

    v = FourierTransformed(PulseFD())
    tgrid = TimeGrid(-0.37, 1 / fs, 1000; reference = 1.0e9)
    for series in (
            TimeSeries(zeros(1000); start_time = -0.37, reference_time = 1.0e9, sampling_interval = 1 / fs, channel = :H1),
            TimeSeries(zeros(1000, 3); start_time = -0.37, reference_time = 1.0e9, sampling_interval = 1 / fs, channels = (:H1, :L1, :V1)),
        )
        h = hphc(series, P, v)
        @test h isa TimeSeries
        @test channels(h) == (:plus, :cross)
        @test times(h) == times(series)
        @test start_time(h) == -0.37 && reference_time(h) == 1.0e9
        @test parent(h) == hphc(tgrid, P, v)
    end
end

@testitem "one inner evaluation per transformed call" setup = [Common, FourierMocks] begin
    n = 4096
    grid = band_grid(n)
    f = parent(grid)
    g = PulseTD()
    w = FourierTransformed(g; taper = (0.1, 0.1))
    fseries = FrequencySeries(fill(complex(NaN, NaN), length(f), 2); frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:plus, :cross))
    @test_throws ArgumentError hphc!(fseries, grid, P, w)
    @test g.calls[] == 0
    hphc(grid, P, w)
    @test g.calls[] == 1
    hphc(fseries, P, w)
    @test g.calls[] == 2
    hphc!(zeros(ComplexF64, length(f), 2), grid, P, w)
    @test g.calls[] == 3
    hphc!(zeros(ComplexF64, length(f), 2), fseries, P, w)
    @test g.calls[] == 4
    hphc!(fseries, P, w)
    @test g.calls[] == 5
    hphc(P, w; dt = 1 / fs)
    @test g.calls[] == 6

    fd = PulseFD()
    v = FourierTransformed(fd)
    tgrid = TimeGrid(-0.37, 1 / fs, 1000)
    tseries = TimeSeries(fill(NaN, 1000, 2); start_time = -0.37, sampling_interval = 1 / fs, channels = (:plus, :cross))
    @test_throws ArgumentError hphc!(tseries, tgrid, P, v)
    @test fd.calls[] == 0
    hphc(tgrid, P, v)
    @test fd.calls[] == 1
    hphc(tseries, P, v)
    @test fd.calls[] == 2
    hphc!(zeros(1000, 2), tgrid, P, v)
    @test fd.calls[] == 3
    hphc!(zeros(1000, 2), tseries, P, v)
    @test fd.calls[] == 4
    hphc!(tseries, P, v)
    @test fd.calls[] == 5
end

@testitem "hphc! on transformed paths" setup = [Common, FourierMocks] begin
    n = 4096
    grid = band_grid(n)
    f = parent(grid)
    m = length(f)
    w = FourierTransformed(PulseTD())
    H = hphc(grid, P, w)
    out = fill(complex(NaN, NaN), m, 2)
    @test hphc!(out, grid, P, w) === out
    @test out == H
    fseries = FrequencySeries(fill(complex(NaN, NaN), m, 2); frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:plus, :cross))
    fill!(out, complex(NaN, NaN))
    @test hphc!(out, fseries, P, w) === out
    @test out == H
    storage = parent(fseries)
    @test hphc!(fseries, P, w) === fseries
    @test parent(fseries) === storage
    @test fseries == hphc(fseries, P, w)
    @test parent(fseries) == H

    v = FourierTransformed(PulseFD())
    tgrid = TimeGrid(-0.37, 1 / fs, 1001)
    h = hphc(tgrid, P, v)
    out = fill(NaN, 1001, 2)
    @test hphc!(out, tgrid, P, v) === out
    @test out == h
    tseries = TimeSeries(fill(NaN, 1001, 2); start_time = -0.37, reference_time = 1.0e9, sampling_interval = 1 / fs, channels = (:plus, :cross))
    fill!(out, NaN)
    @test hphc!(out, tseries, P, v) === out
    @test out == h
    storage = parent(tseries)
    @test hphc!(tseries, P, v) === tseries
    @test parent(tseries) === storage
    @test parent(tseries) == h
    @test start_time(tseries) == -0.37 && reference_time(tseries) == 1.0e9
end

@testitem "hphc! destination checks on transformed paths" setup = [Common, FourierMocks] begin
    n = 4096
    grid = band_grid(n)
    f = parent(grid)
    m = length(f)
    g = PulseTD()
    w = FourierTransformed(g)
    for dims in ((m, 1), (m, 3), (m + 1, 2), (m - 1, 2), (1, 2), (2m, 1))
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, dims), grid, P, w)
    end
    @test_throws MethodError hphc!(zeros(ComplexF64, m, 2, 1), grid, P, w)
    bad_channels = FrequencySeries(zeros(ComplexF64, m, 2); frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:cross, :plus))
    @test_throws "(:plus, :cross)" hphc!(bad_channels, P, w)
    started = FrequencySeries(zeros(ComplexF64, m, 2); start_time = 2.0, frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:plus, :cross))
    @test_throws "start_time = 0" hphc!(started, P, w)
    referenced = FrequencySeries(zeros(ComplexF64, m, 2); reference_time = 1.0e9, frequency_spacing = step(f), minimum_frequency = first(f), time_samples = n, channels = (:plus, :cross))
    @test_throws ArgumentError hphc!(referenced, P, w)
    # Destination errors are raised before the model runs.
    @test g.calls[] == 0

    fd = PulseFD()
    v = FourierTransformed(fd)
    tgrid = TimeGrid(-0.37, 1 / fs, 64)
    for dims in ((64, 1), (64, 3), (65, 2), (63, 2), (1, 2), (128, 1))
        @test_throws DimensionMismatch hphc!(zeros(dims), tgrid, P, v)
    end
    td = TimeSeries(zeros(64, 2); start_time = -0.37, sampling_interval = 1 / fs, channels = (:h1, :l1))
    @test_throws "(:plus, :cross)" hphc!(td, P, v)
    @test fd.calls[] == 0
end
