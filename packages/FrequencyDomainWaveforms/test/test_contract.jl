using TestItems

@testsnippet Setup_contract begin
    using AbstractWaveformsTests
end

@testitem "generator contract" setup = [Common, Setup_contract] begin
    params = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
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
    precessing = merge(
        params,
        (; a_1 = 0.6, a_2 = 0.4, tilt_1 = 0.7, tilt_2 = 1.9, phi_jl = 2.5, phi_12 = 1.1),
    )
    fp = range(0.0, 1024.0; step = 1.0)
    for g in (
            IMRPhenomXP(; maximum_frequency = 500.0),
            IMRPhenomXPHM(; maximum_frequency = 500.0),
        )
        test_generator_contract(g; params = precessing, f = fp)
    end
end

@testitem "native in-place dispatch" setup = [Common] begin
    import AbstractWaveforms

    f = range(0, 512; step = 0.25)
    bbh = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    precessing = merge(
        bbh,
        (; a_1 = 0.6, a_2 = 0.4, tilt_1 = 0.7, tilt_2 = 1.9, phi_jl = 2.5, phi_12 = 1.1),
    )
    aligned = CBCParameters(merge(
        bbh,
        (; a_1 = 0.3, a_2 = 0.2, tilt_1 = 0.0, tilt_2 = 0.0),
    ))
    aligned = CBCParameters(aligned; spins = AlignedSpins(aligned.spins))
    tidal = CBCParameters(aligned; tides = Tides(400.0, 50.0))
    # Every parameter family each generator accepts natively.
    families = (
        (TaylorF2(), (bbh, aligned)),
        (IMRPhenomD(), (bbh, aligned)),
        (IMRPhenomXAS(), (bbh, aligned)),
        (
            IMRPhenomXAS_NRTidalv3(),
            (merge(bbh, (; lambda_1 = 400.0, lambda_2 = 50.0)), aligned, tidal),
        ),
        (IMRPhenomXP(), (precessing, CBCParameters(precessing), aligned)),
        (IMRPhenomXPHM(), (precessing, CBCParameters(precessing), aligned)),
    )
    f32 = 0.0f0:0.25f0:512.0f0
    fallback = which(
        AbstractWaveforms.polarizations!,
        Tuple{AbstractMatrix, AbstractVector{<:Real}, Any, AbstractWaveformGenerator},
    )
    @test fallback.module === AbstractWaveforms
    for (g, params) in families, p in params
        @testset "$(approximant(g)) / $(nameof(typeof(p)))" begin
            native = which(
                AbstractWaveforms.polarizations!,
                Tuple{Matrix{ComplexF64}, typeof(f), typeof(p), typeof(g)},
            )
            @test native.module === FrequencyDomainWaveforms
            @test native !== fallback
            native32 = which(
                AbstractWaveforms.polarizations!,
                Tuple{Matrix{ComplexF32}, typeof(f32), typeof(p), typeof(g)},
            )
            @test native32.module === FrequencyDomainWaveforms
            @test native32 !== fallback
            out = fill(complex(NaN, NaN), length(f), 2)
            @test hphc!(out, f, p, g) === out
            @test out == hphc(f, p, g)
        end
    end
    # Parameters outside a model's families reach the fallback, which propagates the MethodError.
    @test which(
        AbstractWaveforms.polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), typeof(CBCParameters(precessing)), IMRPhenomD},
    ) ===
        fallback
    @test_throws MethodError hphc!(
        zeros(ComplexF64, length(f), 2),
        f,
        CBCParameters(precessing),
        IMRPhenomD(),
    )
end

@testsnippet Setup_fourier begin
    using AbstractWaveformsTests
    # fatou-ignore unused-import: registers the FFT backend used by the contract tests
    using FFTW: FFTW

    const FOURIER_PARAMS = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        a_1 = 0.3,
        a_2 = 0.2,
        tilt_1 = 0.0,
        tilt_2 = 0.0,
    )
    const FOURIER_GENERATOR = IMRPhenomD(;
        minimum_frequency = 20.0,
        maximum_frequency = 512.0,
    )
    # 4 s at 2048 Hz, peak-relative: the merger sits 0.5 s before the end.
    const FOURIER_TIMES = range(-3.5; step = 1 / 2048, length = 8192)
end

@testitem "FourierTransformed IMRPhenomD contract" setup = [Common, Setup_fourier] begin
    w = FourierTransformed(FOURIER_GENERATOR)
    @test w.generator === FOURIER_GENERATOR
    @test_throws ArgumentError FourierTransformed(FOURIER_GENERATOR; taper = (0.1, 0.1))
    @test_throws ArgumentError hphc(FOURIER_PARAMS, w; dt = 1 / 2048)
    test_fourier_transformed_contract(w; params = FOURIER_PARAMS, grid = FOURIER_TIMES)
end

@testitem "FourierTransformed IMRPhenomD round trip" setup = [Common, Setup_fourier] begin
    w = FourierTransformed(FOURIER_GENERATOR)
    t = FOURIER_TIMES
    n = length(t)
    f = range(0.0; step = 1 / (n * step(t)), length = n ÷ 2 + 1)

    native = hphc(f, FOURIER_PARAMS, FOURIER_GENERATOR)
    @test domain(w) == TimeDomain

    # FD → TD → FD: the forward transform of the peak-relative samples, referenced back to
    # merger at t = 0, reproduces the native spectrum. DC and Nyquist lie outside the support.
    ht = hphc(t, FOURIER_PARAMS, w)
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

@testitem "Float32, Int, and exact Float64 grids" setup = [Common] begin
    f32 = 0.0f0:0.25f0:512.0f0
    f64 = 0.0:0.25:512.0
    fint = 0:1:512
    fint_64 = 0.0:1.0:512.0

    bbh32 = (
        mass_1 = 36.0f0,
        mass_2 = 29.0f0,
        luminosity_distance = 500.0f0,
        theta_jn = 0.4f0,
        phase = 1.3f0,
        a_1 = 0.3f0,
        a_2 = 0.2f0,
        tilt_1 = 0.0f0,
        tilt_2 = 0.0f0,
    )
    bbh64 = map(Float64, bbh32)
    tidal32 = merge(bbh32, (; lambda_1 = 400.0f0, lambda_2 = 50.0f0))
    tidal64 = map(Float64, tidal32)
    prec32 = merge(
        bbh32,
        (;
            a_1 = 0.6f0,
            a_2 = 0.4f0,
            tilt_1 = 0.7f0,
            tilt_2 = 1.9f0,
            phi_jl = 2.5f0,
            phi_12 = 1.1f0,
        ),
    )
    prec64 = map(Float64, prec32)

    aligned_cbc32 = CBCParameters(
        36.0f0,
        29.0f0,
        500.0f0,
        0.4f0,
        1.3f0,
        AlignedSpins(0.3f0, -0.2f0),
        NoTides(),
        QuasiCircular(),
    )
    tidal_cbc32 = CBCParameters(aligned_cbc32; tides = Tides(400.0f0, 50.0f0))
    prec_cbc32 = CBCParameters(prec32)

    cases = (
        (
            TaylorF2(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            bbh32,
            bbh64,
            aligned_cbc32,
        ),
        (
            IMRPhenomD(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            bbh32,
            bbh64,
            aligned_cbc32,
        ),
        (
            IMRPhenomXAS(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            bbh32,
            bbh64,
            aligned_cbc32,
        ),
        (
            IMRPhenomXAS_NRTidalv3(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            tidal32,
            tidal64,
            tidal_cbc32,
        ),
        (
            IMRPhenomXP(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            prec32,
            prec64,
            prec_cbc32,
        ),
        (
            IMRPhenomXPHM(; minimum_frequency = 30.0, maximum_frequency = 400.0),
            prec32,
            prec64,
            prec_cbc32,
        ),
    )

    for (g, p32, p64, cbc32) in cases
        @testset "$(approximant(g))" begin
            @test validate_parameters(f32, p32, g) === nothing
            @test validate_parameters(f32, cbc32, g) === nothing
            @test validate_parameters(fint, p32, g) === nothing

            h32 = hphc(f32, p32, g)
            h64 = hphc(f64, p64, g)
            @test eltype(h32) === ComplexF32
            @test eltype(frequencies(h32)) === Float32
            @test parent(h32) ≈ parent(h64) rtol = 1.0e-6

            h32_cbc = hphc(f32, cbc32, g)
            @test eltype(h32_cbc) === ComplexF32
            @test eltype(frequencies(h32_cbc)) === Float32

            # Mixed Float32 grid + Float64 parameters promotes output element type while keeping grid eltype.
            hmix = hphc(f32, p64, g)
            @test eltype(hmix) === ComplexF64
            @test eltype(frequencies(hmix)) === Float32
            @test parent(hmix) == parent(h64)

            # Integer frequency grid with Float32 and Float64 parameters.
            hi32 = hphc(fint, p32, g)
            hi64 = hphc(fint_64, p64, g)
            @test eltype(hi32) === ComplexF32
            @test eltype(frequencies(hi32)) === Int
            @test parent(hi32) ≈ parent(hi64) rtol = 1.0e-6
            @test eltype(hphc(fint, p64, g)) === ComplexF64

            if g isa AlignedSpinQuadrupolarWaveformGenerator
                ap32 = amplitude_phase(f32, p32, g)
                ap64 = amplitude_phase(f64, p64, g)
                @test ap32.amplitude isa Vector{Float32}
                @test ap32.phase isa Vector{Float32}
                @test ap32.amplitude ≈ ap64.amplitude rtol = 1.0e-6
                @test ap32.phase ≈ ap64.phase rtol = 1.0e-6
            end
        end
    end

    # Long-duration BNS (high unwrapped phase ~ 1e5 rad) stays accurate in Float32.
    f_bns_32 = 0.0f0:(1.0f0 / 128):2048.0f0
    f_bns_64 = range(
        Float64(first(f_bns_32));
        step = Float64(step(f_bns_32)),
        length = length(f_bns_32),
    )
    p_bns_32 = (
        mass_1 = 1.4f0,
        mass_2 = 1.4f0,
        luminosity_distance = 40.0f0,
        theta_jn = 0.4f0,
        phase = 1.3f0,
        a_1 = 0.02f0,
        a_2 = 0.01f0,
        tilt_1 = 0.0f0,
        tilt_2 = 0.0f0,
        lambda_1 = 400.0f0,
        lambda_2 = 400.0f0,
    )
    p_bns_64 = map(Float64, p_bns_32)
    for g in (
            TaylorF2(; minimum_frequency = 20.0),
            IMRPhenomD(; minimum_frequency = 20.0),
            IMRPhenomXAS(; minimum_frequency = 20.0),
            IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0),
        )
        p32_use = supports_tides(g) ?
            p_bns_32 :
            Base.structdiff(p_bns_32, (; lambda_1 = 0.0f0, lambda_2 = 0.0f0))
        p64_use = supports_tides(g) ?
            p_bns_64 :
            Base.structdiff(p_bns_64, (; lambda_1 = 0.0, lambda_2 = 0.0))
        h32 = hphc(f_bns_32, p32_use, g)
        h64 = hphc(f_bns_64, p64_use, g)
        @test eltype(h32) === ComplexF32
        a = ComplexF64.(parent(h32)[:, 1])
        b = parent(h64)[:, 1]
        mismatch = 1 - abs(sum(conj.(a) .* b)) / sqrt(sum(abs2, a) * sum(abs2, b))
        @test mismatch < 1.0e-10
        @test parent(h32) ≈ parent(h64) rtol = 1.0e-5
    end

    # Non-dyadic Float64 range keeps its exact object identity and bin arithmetic.
    f_nondyadic = range(0.0, 100.0; length = 1001)
    h_nd = hphc(f_nondyadic, bbh64, IMRPhenomD())
    @test frequencies(h_nd) === f_nondyadic
end
