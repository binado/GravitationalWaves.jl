using TestItems

@testsnippet Setup_contract begin
    using AbstractWaveformsTests
end

@testitem "generator contract" setup = [Common, Setup_contract] begin
    params = (
        mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3,
    )
    f = range(0, 512; step = 0.25)
    for g in (
            TaylorF2(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            IMRPhenomD(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            IMRPhenomXAS(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            IMRPhenomXAS_NRTidalv3(; minimum_frequency = 30.0, maximum_frequency = 400.0),
        )
        test_generator_contract(g; params, f)
        test_generator_contract(g; params, f = 35.0:0.25:512.0)
    end
end

@testitem "native in-place dispatch" setup = [Common] begin
    import AbstractWaveforms
    using AbstractWaveforms: hphc_fd!

    f = range(0, 512; step = 0.25)
    bbh = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
    precessing = merge(bbh, (; a_1 = 0.6, a_2 = 0.4, tilt_1 = 0.7, tilt_2 = 1.9, phi_jl = 2.5, phi_12 = 1.1))
    aligned = CBCParameters(merge(bbh, (; a_1 = 0.3, a_2 = 0.2, tilt_1 = 0.0, tilt_2 = 0.0)))
    aligned = CBCParameters(aligned; spins = AlignedSpins(aligned.spins))
    tidal = CBCParameters(aligned; tides = Tides(400.0, 50.0))
    # Every parameter family each generator accepts natively.
    families = (
        (TaylorF2(), (bbh, aligned)),
        (IMRPhenomD(), (bbh, aligned)),
        (IMRPhenomXAS(), (bbh, aligned)),
        (IMRPhenomXAS_NRTidalv3(), (merge(bbh, (; lambda_1 = 400.0, lambda_2 = 50.0)), aligned, tidal)),
        (IMRPhenomXP(), (precessing, CBCParameters(precessing), aligned)),
        (IMRPhenomXPHM(), (precessing, CBCParameters(precessing), aligned)),
    )
    fallback = which(hphc_fd!, Tuple{AbstractMatrix, AbstractRange{Float64}, Any, AbstractWaveformGenerator})
    @test fallback.module === AbstractWaveforms
    for (g, params) in families, p in params
        @testset "$(approximant(g)) / $(nameof(typeof(p)))" begin
            native = which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), typeof(p), typeof(g)})
            @test native.module === FrequencyDomainWaveforms
            @test native !== fallback
            out = fill(complex(NaN, NaN), length(f), 2)
            @test hphc!(out, SpectralGrid(f), p, g) === out
            @test out == hphc(SpectralGrid(f), p, g)
        end
    end
    # Parameters outside a model's families reach the fallback, which propagates the MethodError.
    @test which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), typeof(CBCParameters(precessing)), IMRPhenomD}) === fallback
    @test_throws MethodError hphc!(zeros(ComplexF64, length(f), 2), SpectralGrid(f), CBCParameters(precessing), IMRPhenomD())
end

@testsnippet Setup_fourier begin
    using AbstractWaveformsTests
    using FFTW: FFTW

    const FOURIER_PARAMS = (
        mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3,
        a_1 = 0.3, a_2 = 0.2, tilt_1 = 0.0, tilt_2 = 0.0,
    )
    const FOURIER_GENERATOR = IMRPhenomD(; minimum_frequency = 20.0, maximum_frequency = 512.0)
    # 4 s at 2048 Hz, peak-relative: the merger sits 0.5 s before the end.
    const FOURIER_TIMES = TimeGrid(-3.5, 1 / 2048, 8192)
end

@testitem "FourierTransformed IMRPhenomD contract" setup = [Common, Setup_fourier] begin
    w = FourierTransformed(FOURIER_GENERATOR)
    @test w.generator === FOURIER_GENERATOR
    @test_throws ArgumentError FourierTransformed(FOURIER_GENERATOR; taper = (0.1, 0.1))
    @test_throws ArgumentError hphc(FOURIER_PARAMS, w; dt = 1 / 2048)
    test_fourier_transformed_contract(w; params = FOURIER_PARAMS, grid = FOURIER_TIMES)
    test_fourier_transformed_contract(w; params = FOURIER_PARAMS, grid = SpectralGrid(range(0, 1024; step = 0.25)))
end

@testitem "FourierTransformed IMRPhenomD round trip" setup = [Common, Setup_fourier] begin
    w = FourierTransformed(FOURIER_GENERATOR)
    t = parent(FOURIER_TIMES)
    n = length(t)
    f = range(0.0; step = 1 / (n * step(t)), length = n ÷ 2 + 1)

    # On its own domain the wrapper is the native generator, bit for bit.
    native = hphc(SpectralGrid(f), FOURIER_PARAMS, FOURIER_GENERATOR)
    @test hphc(SpectralGrid(f), FOURIER_PARAMS, w) == native

    # FD → TD → FD: the forward transform of the peak-relative samples, referenced back to
    # merger at t = 0, reproduces the native spectrum. DC and Nyquist lie outside the support.
    series = TimeSeries(zeros(n, 1), FOURIER_TIMES, (:H1,))
    ht = hphc(series, FOURIER_PARAMS, w)
    @test times(ht) == t
    @test eltype(parent(ht)) === Float64
    spectrum = to_frequencydomain(ht)
    @test frequencies(spectrum) == f
    recovered = parent(spectrum) .* cis.(-2π .* f .* first(t))
    @test iszero(native[1, :]) && iszero(native[end, :])
    @test maximum(abs, recovered .- native) <= 1.0e-12 * maximum(abs, native)

    # The merger, the peak of |h|, sits near t = 0.
    peak = argmax(abs2.(parent(ht)[:, 1]) .+ abs2.(parent(ht)[:, 2]))
    @test abs(t[peak]) < 0.05
end
