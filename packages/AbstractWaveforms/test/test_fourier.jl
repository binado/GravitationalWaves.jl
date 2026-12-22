using TestItems

# Analytic mocks: a Gaussian-enveloped sinusoid peaking at `params.τ` (plus: cosine, cross:
# sine) and its closed-form continuous Fourier transform.
@testsnippet FourierMocks begin
    using FFTW
    using AbstractWaveforms: approximant, reference_frequency
    using AbstractWaveforms: spin_support, supports_tides, is_differentiable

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
    analytic_fd(f, p) = hcat(
        p.a .* plus_hat.(f) .* cis.(-2π .* f .* p.τ),
        p.a .* cross_hat.(f) .* cis.(-2π .* f .* p.τ),
    )
    in_band(f, lo, hi) = lo <= f <= hi

    # Time-domain only; counts every backend evaluation.
    struct PulseTD <: AbstractWaveformGenerator{TimeDomain}
        minimum::Float64
        maximum::Union{Nothing, Float64}
        calls::Base.RefValue{Int}
    end
    PulseTD(; minimum_frequency = 0.0, maximum_frequency = nothing) = PulseTD(
        minimum_frequency,
        maximum_frequency,
        Ref(0),
    )
    AbstractWaveforms.approximant(::PulseTD) = "PulseTD"
    AbstractWaveforms.reference_frequency(::PulseTD) = 20.0
    AbstractWaveforms.minimum_frequency(g::PulseTD) = g.minimum
    AbstractWaveforms.maximum_frequency(g::PulseTD) = g.maximum
    AbstractWaveforms.spin_support(::PulseTD) = :precessing
    AbstractWaveforms.supports_tides(::PulseTD) = true
    AbstractWaveforms.is_differentiable(::PulseTD) = true
    function AbstractWaveforms.waveform_parameters(::PulseTD, params::NamedTuple)
        haskey(params, :a) || throw(ArgumentError("PulseTD needs an amplitude a"))
        return params
    end
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::PulseTD,
    )
        g.calls[] += 1
        return analytic_td(t, params)
    end
    function AbstractWaveforms.hphc(params::NamedTuple, g::PulseTD; dt)
        g.calls[] += 1
        t = range(SPAN_START; step = dt, length = round(Int, SPAN / dt))
        return TimeSeries(
            analytic_td(t, params);
            start_time = first(t),
            sampling_interval = dt,
            channels = (:plus, :cross),
        )
    end

    # Frequency-domain only, with the closed-form spectrum; counts every backend evaluation.
    struct PulseFD <: AbstractWaveformGenerator{FrequencyDomain}
        calls::Base.RefValue{Int}
    end
    PulseFD() = PulseFD(Ref(0))
    AbstractWaveforms.waveform_parameters(::PulseFD, params::NamedTuple) = params
    AbstractWaveforms.approximant(::PulseFD) = "PulseFD"
    AbstractWaveforms.reference_frequency(::PulseFD) = 20.0
    AbstractWaveforms.minimum_frequency(::PulseFD) = 0.0
    AbstractWaveforms.maximum_frequency(::PulseFD) = nothing
    function AbstractWaveforms.polarizations(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::PulseFD,
    )
        g.calls[] += 1
        step(f) <= 2.0 ||
            throw(ArgumentError("PulseFD needs a frequency spacing of at most 2 Hz"))
        return analytic_fd(f, params)
    end

    # Replays a stored time series as its model span, to close the FD → TD → FD round trip.
    struct Tabulated{S <: TimeSeries} <: AbstractWaveformGenerator{TimeDomain}
        series::S
    end
    AbstractWaveforms.waveform_parameters(::Tabulated, params::NamedTuple) = params
    AbstractWaveforms.minimum_frequency(::Tabulated) = 0.0
    AbstractWaveforms.maximum_frequency(::Tabulated) = nothing
    function AbstractWaveforms.hphc(params::NamedTuple, g::Tabulated; dt)
        dt ≈ sampling_interval(g.series) ||
            throw(ArgumentError("tabulated at a different sampling interval"))
        return g.series
    end

    # Storage that no FFT backend implements, to reach GWSeries' missing-backend error.
    struct OpaqueMatrix <: AbstractMatrix{Float64}
        data::Matrix{Float64}
    end
    Base.size(a::OpaqueMatrix) = size(a.data)
    Base.getindex(a::OpaqueMatrix, i::Int, j::Int) = a.data[i, j]
    Base.setindex!(a::OpaqueMatrix, x, i::Int, j::Int) = setindex!(a.data, x, i, j)
    Base.similar(::OpaqueMatrix, ::Type{Float64}, dims::Dims{2}) = OpaqueMatrix(Matrix{
        Float64,
    }(undef, dims))

    struct OpaqueTD <: AbstractWaveformGenerator{TimeDomain} end
    AbstractWaveforms.waveform_parameters(::OpaqueTD, params::NamedTuple) = params
    AbstractWaveforms.minimum_frequency(::OpaqueTD) = 0.0
    AbstractWaveforms.maximum_frequency(::OpaqueTD) = nothing
    function AbstractWaveforms.hphc(params::NamedTuple, ::OpaqueTD; dt)
        data = OpaqueMatrix(zeros(8, 2))
        return TimeSeries(
            data;
            start_time = -4dt,
            sampling_interval = dt,
            channels = (:plus, :cross),
        )
    end

    const P = (; a = 2.0, τ = 0.03)

    # The band of an `n`-sample real FFT at `fs`, starting `offset` bins above DC.
    function band_frequencies(n; offset = 10, len = 200)
        df = fs / n
        return range(offset * df; step = df, length = len)
    end
end

@testitem "TD → FD matches the analytic transform" setup = [Common, FourierMocks] begin
    for n in (4095, 4096)
        w = FourierTransformed(PulseTD())
        # A band starting above DC; the model span starts before the peak.
        f = band_frequencies(n)
        H = hphc(f, P, w; time_samples = n)
        @test first(f) > 0
        @test H isa FrequencySeries
        @test size(H) == (length(f), 2)
        @test frequencies(H) == f
        @test channels(H) == (:plus, :cross)
        @test time_samples(H) == n
        @test start_time(H) == 0.0 && reference_time(H) == 0.0
        @test isapprox(parent(H), analytic_fd(f, P); atol = 1.0e-10)

        full = range(0.0; step = fs / n, length = n ÷ 2 + 1)
        @test isapprox(
            parent(hphc(full, P, w; time_samples = n)),
            analytic_fd(full, P);
            atol = 1.0e-10,
        )
        # Never inferred from the band, even one ending at Nyquist.
        @test_throws "FFT length" hphc(full, P, w)
        @test_throws "FFT length" hphc!(zeros(ComplexF64, length(f), 2), f, P, w)
    end
end

@testitem "TD → FD zeroes bins outside the frequency bounds" setup = [
    Common,
    FourierMocks,
] begin
    n = 4096
    g = PulseTD(; minimum_frequency = 30.0, maximum_frequency = 45.0)
    w = FourierTransformed(g)
    f = band_frequencies(n)
    H = parent(hphc(f, P, w; time_samples = n))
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
        f = band_frequencies(n)
        dt = inv(n * step(f))
        H = parent(hphc(f, P, w; time_samples = n))
        # Compose a Planck window, zero padding, physical rfft and rephasing.
        ht = hphc(P, g; dt)
        tapered = apply_window(
            PlanckWindow(ht; start_width = taper[1], end_width = taper[2]),
            ht,
        )
        padded = vcat(parent(tapered), zeros(n - nsamples(ht), 2))
        offset = round(Int, first(f) / step(f))
        spectrum = rfft(padded, 1)[(offset + 1):(offset + length(f)), :] .* dt
        expected = spectrum .* cis.(-2π .* f .* start_time(ht))
        @test isapprox(H, expected; atol = 1.0e-12)
        @test !isapprox(
            H,
            parent(hphc(f, P, FourierTransformed(g); time_samples = n));
            atol = 1.0e-6,
        )
    end
    n = 4096
    f = band_frequencies(n)
    g = PulseTD()
    tapered = hphc(f, P, FourierTransformed(g; taper = (0, 0)); time_samples = n)
    untapered = hphc(f, P, FourierTransformed(g); time_samples = n)
    @test isapprox(parent(tapered), parent(untapered); atol = 1.0e-14)
end

@testitem "FD → TD matches analytic samples" setup = [Common, FourierMocks] begin
    for n in (1000, 1001), t0 in (-0.37, -0.45)
        v = FourierTransformed(PulseFD())
        t = range(t0; step = 1 / fs, length = n)
        h = hphc(t, P, v)
        @test h isa TimeSeries
        @test size(h) == (n, 2)
        @test eltype(h) <: Real
        @test channels(h) == (:plus, :cross)
        @test times(h) == t
        @test start_time(h) == t0 && reference_time(h) == 0.0
        @test isapprox(parent(h), analytic_td(t, P); atol = 1.0e-10)
    end
end

@testitem "FD → TD → FD round trip" setup = [Common, FourierMocks] begin
    for n in (1000, 1001)
        dt = 1 / fs
        v = FourierTransformed(PulseFD())
        t = range(-0.37; step = dt, length = n)
        ht = hphc(t, P, v)
        # N dt contains the signal, so the series transforms back to the input spectrum.
        df = inv(n * dt)
        f = range(10df; step = df, length = 200)
        back = hphc(f, P, FourierTransformed(Tabulated(ht)); time_samples = n)
        @test isapprox(parent(back), parent(hphc(f, P, PulseFD())); atol = 1.0e-10)
    end
end

@testitem "a wrapper changes the output domain" setup = [Common, FourierMocks] begin
    td = PulseTD()
    fd = PulseFD()
    w = @inferred FourierTransformed(td)
    v = @inferred FourierTransformed(fd)
    wt = @inferred FourierTransformed(td; taper = (0.1, 0.2))
    @test w isa FourierTransformed{FrequencyDomain, PulseTD, Nothing}
    @test v isa FourierTransformed{TimeDomain, PulseFD, Nothing}
    @test wt isa FourierTransformed{FrequencyDomain, PulseTD, NTuple{2, Float64}}
    @test domain(td) == domain(v) == TimeDomain
    @test domain(fd) == domain(w) == FrequencyDomain

    t = range(SPAN_START; step = 1 / fs, length = 1000)
    f = range(0.0; step = 1.0, length = 500)
    @test hphc(t, P, td) isa TimeSeries
    @test hphc(t, P, v) isa TimeSeries
    @test hphc(f, P, fd) isa FrequencySeries
    @test hphc(f, P, w; time_samples = 1024) isa FrequencySeries
    @test_throws "explicit output coordinates" hphc(P, w; dt = 1 / fs)
    @test_throws "explicit output coordinates" hphc(P, v; dt = 1 / fs)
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
    @test waveform_parameters(w, P) === waveform_parameters(g, P)
    @test_throws "amplitude a" waveform_parameters(w, (; τ = 0.0))
    @test sprint(show, w) == "FourierTransformed(" * sprint(show, g) * "; taper=nothing)"
    wt = FourierTransformed(g; taper = (1, 0))
    @test wt.taper === (1.0, 0.0)
    @test sprint(show, wt) ==
        "FourierTransformed(" * sprint(show, g) * "; taper=(1.0, 0.0))"
end

@testitem "FourierTransformed construction errors" setup = [Common, FourierMocks] begin
    struct OtherDomain <: AbstractDomain end
    struct OtherDomainGenerator <: AbstractWaveformGenerator{OtherDomain} end
    @test_throws MethodError FourierTransformed(OtherDomainGenerator())
    @test_throws MethodError FourierTransformed(nothing)
    @test_throws ArgumentError FourierTransformed(FourierTransformed(PulseTD()))
    @test_throws ArgumentError FourierTransformed(FourierTransformed(PulseFD()))
    @test_throws "only to time-domain" FourierTransformed(PulseFD(); taper = (0.1, 0.0))
    for taper in (0.1, (0.1,), (0.1, 0.2, 0.3), [0.1, 0.2], ("a", "b"), (0.1, nothing))
        @test_throws "tuple of reals" FourierTransformed(PulseTD(); taper)
    end
    for taper in ((-0.1, 0.0), (0.0, -1), (Inf, 0.0), (0.0, NaN))
        @test_throws "finite and nonnegative" FourierTransformed(PulseTD(); taper)
    end
end

@testitem "TD → FD errors" setup = [Common, FourierMocks] begin
    w = FourierTransformed(PulseTD())
    f = range(0.0; step = fs / 512, length = 257)
    @test_throws "more than the 512 time samples" hphc(f, P, w; time_samples = 512)
    @test_throws DimensionMismatch hphc(f, P, w; time_samples = 256)
    unrecorded = FrequencySeries(zeros(ComplexF64, length(f), 2), f, (:plus, :cross))
    @test_throws "FFT length" hphc!(unrecorded, P, w)
    off_bin = range(10.5 * fs / 512; step = fs / 512, length = 20)
    @test_throws ArgumentError hphc(off_bin, P, w; time_samples = 512)
    @test_throws "taper widths must fit" hphc(
        band_frequencies(4096),
        P,
        FourierTransformed(PulseTD(); taper = (0.5, 0.5));
        time_samples = 4096,
    )
    opaque = FourierTransformed(OpaqueTD())
    @test_throws "no AbstractFFTs backend" hphc(0.0:1.0:8.0, P, opaque; time_samples = 16)
end

@testitem "FD → TD errors" setup = [Common, FourierMocks] begin
    v = FourierTransformed(PulseFD())
    t = range(-0.37; step = 1 / fs, length = 64)
    single = range(-0.37; step = 1 / fs, length = 1)
    @test_throws "at least two time samples" hphc(single, P, v)
    @test_throws "at least two time samples" hphc!(zeros(1, 2), single, P, v)
    @test_throws MethodError hphc(t, P, v; scale = 2.0)
    @test_throws MethodError hphc!(zeros(64, 2), t, P, v; scale = 2.0)
    @test_throws "at most 2 Hz" hphc(t, P, v)
end

@testitem "hphc! on transformed paths runs the model once" setup = [
    Common,
    FourierMocks,
] begin
    n = 4095
    f = band_frequencies(n)
    g = PulseTD()
    w = FourierTransformed(g)
    H = hphc(f, P, w; time_samples = n)
    @test g.calls[] == 1
    out = fill(complex(NaN, NaN), length(f), 2)
    @test hphc!(out, f, P, w; time_samples = n) === out
    @test out == parent(H)
    @test g.calls[] == 2

    fseries = FrequencySeries(
        fill(complex(NaN, NaN), length(f), 2),
        f,
        (:plus, :cross);
        time_samples = n,
    )
    storage = parent(fseries)
    @test hphc!(fseries, P, w) === fseries
    @test parent(fseries) === storage
    @test fseries == H
    @test g.calls[] == 3

    g = PulseFD()
    v = FourierTransformed(g)
    t = range(-0.37; step = 1 / fs, length = 1001)
    h = hphc(t, P, v)
    @test g.calls[] == 1
    out = fill(NaN, length(t), 2)
    @test hphc!(out, t, P, v) === out
    @test out == parent(h)
    @test g.calls[] == 2

    tseries = TimeSeries(
        fill(NaN, length(t), 2),
        t,
        (:plus, :cross);
        reference_time = 1.0e9,
    )
    storage = parent(tseries)
    @test hphc!(tseries, P, v) === tseries
    @test parent(tseries) === storage
    @test parent(tseries) == parent(h)
    @test start_time(tseries) == -0.37 && reference_time(tseries) == 1.0e9
    @test g.calls[] == 3
end

@testitem "hphc! destination checks on transformed paths" setup = [
    Common,
    FourierMocks,
] begin
    n = 4096
    f = band_frequencies(n)
    m = length(f)
    g = PulseTD()
    w = FourierTransformed(g)
    @test_throws DimensionMismatch hphc!(zeros(ComplexF64, m, 1), f, P, w)
    bad_channels = FrequencySeries(
        zeros(ComplexF64, m, 2),
        f,
        (:cross, :plus);
        time_samples = n,
    )
    @test_throws "(:plus, :cross)" hphc!(bad_channels, P, w)
    started = FrequencySeries(
        zeros(ComplexF64, m, 2),
        f,
        (:plus, :cross);
        start_time = 2.0,
        time_samples = n,
    )
    @test_throws "start_time = 0" hphc!(started, P, w)
    @test g.calls[] == 0

    fd = PulseFD()
    v = FourierTransformed(fd)
    t = range(-0.37; step = 1 / fs, length = 64)
    @test_throws DimensionMismatch hphc!(zeros(64, 3), t, P, v)
    td = TimeSeries(zeros(64, 2), t, (:h1, :l1))
    @test_throws "(:plus, :cross)" hphc!(td, P, v)
    @test fd.calls[] == 0
end

@testitem "transforms use a typed grid's metadata" setup = [Common, FourierMocks] begin
    w = FourierTransformed(PulseTD())
    n = 4095
    f = band_frequencies(n)
    grid = SpectralGrid(f; time_samples = n)
    H = hphc(f, P, w; time_samples = n)
    @test hphc(grid, P, w) == H
    out = zeros(ComplexF64, length(f), 2)
    @test hphc!(out, grid, P, w) == parent(H)

    v = FourierTransformed(PulseFD())
    t = range(-0.5; step = 1 / 1024, length = 1024)
    h = hphc(TimeGrid(t; reference = 1.0e9), P, v)
    @test reference_time(h) == 1.0e9
    @test parent(h) == parent(hphc(t, P, v))

    @test_throws ArgumentError hphc(TimeGrid(t), P, w)
    @test_throws ArgumentError hphc(grid, P, v)
end

@testitem "a wrapper checks the inner generator's coordinates at evaluation" setup = [
    Common,
    FourierMocks,
] begin
    v = FourierTransformed(Dummy(nothing))
    t = range(-0.5; step = 1 / 1024, length = 1024)
    # `Dummy` checks a frequency grid from DC, which these times are not.
    p = waveform_parameters(v, (;))
    @test hphc(t, p, v) == hphc(t, (;), v)
    @test_throws ArgumentError hphc(reverse(t), p, v)
    g = PulseTD()
    w = FourierTransformed(g)
    for f in (-1.0:1.0:4.0, 4.0:-1.0:0.0, range(1.0; step = 1.0, length = 1))
        @test_throws ArgumentError hphc(f, P, w; time_samples = 1024)
    end
    @test g.calls[] == 0
end
