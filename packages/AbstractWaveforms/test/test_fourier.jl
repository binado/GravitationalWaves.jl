using TestItems

# Analytic mocks: a Gaussian-enveloped sinusoid peaking at `params.τ` (plus: cosine, cross:
# sine) and its closed-form continuous Fourier transform.
@testsnippet FourierMocks begin
    using FFTW
    using AbstractWaveforms: approximant, fref
    using AbstractWaveforms: spin_support, supports_tides, isdifferentiable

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
    PulseTD(; fmin = 0.0, fmax = nothing) = PulseTD(fmin, fmax, Ref(0))
    AbstractWaveforms.approximant(::PulseTD) = "PulseTD"
    AbstractWaveforms.fref(::PulseTD) = 20.0
    AbstractWaveforms.fmin(g::PulseTD) = g.minimum
    AbstractWaveforms.fmax(g::PulseTD) = g.maximum
    AbstractWaveforms.spin_support(::PulseTD) = :precessing
    AbstractWaveforms.supports_tides(::PulseTD) = true
    AbstractWaveforms.isdifferentiable(::PulseTD) = true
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
        return (; t, h = analytic_td(t, params))
    end

    # Frequency-domain only, with the closed-form spectrum; counts every backend evaluation.
    struct PulseFD <: AbstractWaveformGenerator{FrequencyDomain}
        calls::Base.RefValue{Int}
    end
    PulseFD() = PulseFD(Ref(0))
    AbstractWaveforms.waveform_parameters(::PulseFD, params::NamedTuple) = params
    AbstractWaveforms.approximant(::PulseFD) = "PulseFD"
    AbstractWaveforms.fref(::PulseFD) = 20.0
    AbstractWaveforms.fmin(::PulseFD) = 0.0
    AbstractWaveforms.fmax(::PulseFD) = nothing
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
    struct Tabulated{T <: AbstractRange} <: AbstractWaveformGenerator{TimeDomain}
        t::T
        h::Matrix{Float64}
    end
    AbstractWaveforms.waveform_parameters(::Tabulated, params::NamedTuple) = params
    AbstractWaveforms.fmin(::Tabulated) = 0.0
    AbstractWaveforms.fmax(::Tabulated) = nothing
    function AbstractWaveforms.hphc(params::NamedTuple, g::Tabulated; dt)
        dt ≈ step(g.t) || throw(ArgumentError("tabulated at a different sampling interval"))
        return (; g.t, g.h)
    end

    # Storage that no FFT backend implements, to reach the missing-backend error.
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
    AbstractWaveforms.fmin(::OpaqueTD) = 0.0
    AbstractWaveforms.fmax(::OpaqueTD) = nothing
    function AbstractWaveforms.hphc(params::NamedTuple, ::OpaqueTD; dt)
        data = OpaqueMatrix(zeros(8, 2))
        return (; t = range(-4dt; step = dt, length = 8), h = data)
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
        w = FourierTransformed(PulseTD(); ntimes = n)
        # A band starting above DC; the model span starts before the peak.
        f = band_frequencies(n)
        H = hphc(f, P, w)
        @test first(f) > 0
        @test H isa Matrix{ComplexF64}
        @test size(H) == (length(f), 2)
        @test isapprox(H, analytic_fd(f, P); atol = 1.0e-10)

        full = range(0.0; step = fs / n, length = n ÷ 2 + 1)
        @test isapprox(hphc(full, P, w), analytic_fd(full, P); atol = 1.0e-10)
    end
end

@testitem "TD → FD zeroes bins outside the frequency bounds" setup = [
    Common,
    FourierMocks,
] begin
    n = 4096
    g = PulseTD(; fmin = 30.0, fmax = 45.0)
    w = FourierTransformed(g; ntimes = n)
    f = band_frequencies(n)
    H = hphc(f, P, w)
    inside = in_band.(f, 30.0, 45.0)
    @test any(inside) && !all(inside)
    @test all(iszero, H[.!inside, :])
    @test isapprox(H[inside, :], analytic_fd(f[inside], P); atol = 1.0e-10)
    @test frequency_bounds(w, f) == (30.0, 45.0)
end

@testitem "TD → FD taper composition" setup = [Common, FourierMocks] begin
    for n in (4095, 4096)
        widths = (0.35, 0.3)
        g = PulseTD()
        w = FourierTransformed(g; ntimes = n, taper = widths)
        f = band_frequencies(n)
        dt = inv(n * step(f))
        H = hphc(f, P, w)
        # Compose a Planck window, zero padding, physical rfft and rephasing.
        (; t, h) = hphc(P, g; dt)
        window = AbstractWaveforms.planck_window(
            length(t),
            dt;
            start_width = widths[1],
            end_width = widths[2],
        )
        padded = vcat(window .* h, zeros(n - length(t), 2))
        offset = round(Int, first(f) / step(f))
        spectrum = rfft(padded, 1)[(offset + 1):(offset + length(f)), :] .* dt
        expected = spectrum .* cis.(-2π .* f .* first(t))
        @test isapprox(H, expected; atol = 1.0e-12)
        @test !isapprox(H, hphc(f, P, FourierTransformed(g; ntimes = n)); atol = 1.0e-6)
    end
    n = 4096
    f = band_frequencies(n)
    g = PulseTD()
    tapered = hphc(f, P, FourierTransformed(g; ntimes = n, taper = (0, 0)))
    untapered = hphc(f, P, FourierTransformed(g; ntimes = n))
    @test isapprox(tapered, untapered; atol = 1.0e-14)
end

@testitem "FD → TD matches analytic samples" setup = [Common, FourierMocks] begin
    for n in (1000, 1001), t0 in (-0.37, -0.45)
        v = FourierTransformed(PulseFD())
        t = range(t0; step = 1 / fs, length = n)
        h = hphc(t, P, v)
        @test h isa Matrix{Float64}
        @test size(h) == (n, 2)
        @test eltype(h) <: Real
        @test isapprox(h, analytic_td(t, P); atol = 1.0e-10)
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
        back = hphc(f, P, FourierTransformed(Tabulated(t, ht); ntimes = n))
        @test isapprox(back, hphc(f, P, PulseFD()); atol = 1.0e-10)
    end
end

@testitem "a wrapper changes the output domain" setup = [Common, FourierMocks] begin
    td = PulseTD()
    fd = PulseFD()
    w = @inferred FourierTransformed(td; ntimes = 1024)
    v = @inferred FourierTransformed(fd)
    wt = @inferred FourierTransformed(td; ntimes = 1024, taper = (0.1, 0.2))
    @test w isa FourierTransformed{FrequencyDomain, PulseTD, Nothing}
    @test v isa FourierTransformed{TimeDomain, PulseFD, Nothing}
    @test wt isa FourierTransformed{FrequencyDomain, PulseTD, NTuple{2, Float64}}
    @test domain(td) == domain(v) == TimeDomain
    @test domain(fd) == domain(w) == FrequencyDomain

    t = range(SPAN_START; step = 1 / fs, length = 1000)
    f = range(0.0; step = 1.0, length = 500)
    @test hphc(t, P, td) isa Matrix{Float64}
    @test hphc(t, P, v) isa Matrix{Float64}
    @test hphc(f, P, fd) isa Matrix{ComplexF64}
    @test hphc(f, P, w) isa Matrix{ComplexF64}
    @test_throws "explicit output coordinates" hphc(P, w; dt = 1 / fs)
    @test_throws "explicit output coordinates" hphc(P, v; dt = 1 / fs)
end

@testitem "wrapper accessors and show" setup = [Common, FourierMocks] begin
    g = PulseTD(; fmin = 15.0, fmax = 300.0)
    w = FourierTransformed(g; ntimes = 1024)
    @test approximant(w) == "PulseTD"
    @test fref(w) == 20.0
    @test fmin(w) == 15.0
    @test fmax(w) == 300.0
    @test spin_support(w) === :precessing
    @test supports_tides(w) === true
    @test isdifferentiable(w) === true
    @test waveform_parameters(w, P) === waveform_parameters(g, P)
    @test_throws "amplitude a" waveform_parameters(w, (; τ = 0.0))
    @test sprint(show, w) ==
        "FourierTransformed(" * sprint(show, g) * "; ntimes=1024, taper=nothing)"
    wt = FourierTransformed(g; ntimes = 1024, taper = (1, 0))
    @test wt.taper === (1.0, 0.0)
    @test sprint(show, wt) ==
        "FourierTransformed(" * sprint(show, g) * "; ntimes=1024, taper=(1.0, 0.0))"
    fd = PulseFD()
    @test sprint(show, FourierTransformed(fd)) ==
        "FourierTransformed(" * sprint(show, fd) * ")"
end

@testitem "FourierTransformed construction errors" setup = [Common, FourierMocks] begin
    struct OtherDomain <: AbstractDomain end
    struct OtherDomainGenerator <: AbstractWaveformGenerator{OtherDomain} end
    @test_throws MethodError FourierTransformed(OtherDomainGenerator())
    @test_throws MethodError FourierTransformed(nothing)
    @test_throws ArgumentError FourierTransformed(FourierTransformed(
        PulseTD();
        ntimes = 16,
    ))
    @test_throws ArgumentError FourierTransformed(
        FourierTransformed(PulseFD());
        ntimes = 16,
    )
    @test_throws "only to time-domain" FourierTransformed(PulseFD(); taper = (0.1, 0.0))
    @test_throws "only to time-domain" FourierTransformed(PulseFD(); ntimes = 16)
    # The FFT length is never inferred from a frequency band.
    @test_throws UndefKeywordError FourierTransformed(PulseTD())
    @test_throws "at least two time samples" FourierTransformed(PulseTD(); ntimes = 1)
    for taper in (0.1, (0.1,), (0.1, 0.2, 0.3), [0.1, 0.2], ("a", "b"), (0.1, nothing))
        @test_throws "tuple of reals" FourierTransformed(PulseTD(); ntimes = 16, taper)
    end
    for taper in ((-0.1, 0.0), (0.0, -1), (Inf, 0.0), (0.0, NaN))
        @test_throws "finite and nonnegative" FourierTransformed(
            PulseTD();
            ntimes = 16,
            taper,
        )
    end
end

@testitem "TD → FD errors" setup = [Common, FourierMocks] begin
    w = FourierTransformed(PulseTD(); ntimes = 512)
    f = range(0.0; step = fs / 512, length = 257)
    @test_throws "more than the 512 time samples" hphc(f, P, w)
    @test_throws DimensionMismatch hphc(f, P, FourierTransformed(PulseTD(); ntimes = 256))
    off_bin = range(10.5 * fs / 512; step = fs / 512, length = 20)
    @test_throws ArgumentError hphc(off_bin, P, w)
    @test_throws "taper widths must fit" hphc(
        band_frequencies(4096),
        P,
        FourierTransformed(PulseTD(); ntimes = 4096, taper = (0.5, 0.5)),
    )
    opaque = FourierTransformed(OpaqueTD(); ntimes = 16)
    @test_throws "no AbstractFFTs backend" hphc(0.0:1.0:8.0, P, opaque)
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
    w = FourierTransformed(g; ntimes = n)
    H = hphc(f, P, w)
    @test g.calls[] == 1
    out = fill(complex(NaN, NaN), length(f), 2)
    @test hphc!(out, f, P, w) === out
    @test out == H
    @test g.calls[] == 2

    g = PulseFD()
    v = FourierTransformed(g)
    t = range(-0.37; step = 1 / fs, length = 1001)
    h = hphc(t, P, v)
    @test g.calls[] == 1
    out = fill(NaN, length(t), 2)
    @test hphc!(out, t, P, v) === out
    @test out == h
    @test g.calls[] == 2
end

@testitem "hphc! destination checks on transformed paths" setup = [
    Common,
    FourierMocks,
] begin
    n = 4096
    f = band_frequencies(n)
    m = length(f)
    g = PulseTD()
    w = FourierTransformed(g; ntimes = n)
    @test_throws DimensionMismatch hphc!(zeros(ComplexF64, m, 1), f, P, w)
    @test g.calls[] == 0

    fd = PulseFD()
    v = FourierTransformed(fd)
    t = range(-0.37; step = 1 / fs, length = 64)
    @test_throws DimensionMismatch hphc!(zeros(64, 3), t, P, v)
    @test fd.calls[] == 0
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
    w = FourierTransformed(g; ntimes = 1024)
    for f in (-1.0:1.0:4.0, 4.0:-1.0:0.0, range(1.0; step = 1.0, length = 1))
        @test_throws ArgumentError hphc(f, P, w)
    end
    @test g.calls[] == 0
end

@testitem "planck_window" setup = [Common] begin
    using AbstractWaveforms: planck_window
    w = planck_window(17, 1 / 8; start_width = 0.5, end_width = 0.75)
    @test w isa Vector{Float64} && length(w) == 17
    @test iszero(w[1]) && iszero(w[end]) && all(isone, w[5:11])
    @test w[3] ≈ 0.5 && w[14] ≈ 0.5
    @test issorted(w[1:5]) && issorted(w[11:17]; rev = true)
    @test all(isone, planck_window(5, 0.1; start_width = 0, end_width = 0))
    @test planck_window(9, 0.125f0; start_width = 0.25f0, end_width = 0.0f0) isa
        Vector{Float32}
    @test_throws "must fit" planck_window(17, 1 / 8; start_width = 1.5, end_width = 0.75)
    for bad in (-0.1, Inf, NaN)
        @test_throws "finite and nonnegative" planck_window(
            9,
            0.1;
            start_width = bad,
            end_width = 0,
        )
    end
end
