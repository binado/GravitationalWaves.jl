using TestItems

@testitem "Single-detector injection with prepared noise" setup = [Common] begin
    using FrequencyDomainWaveforms
    using GWDetectors
    using GWNoise
    using GWSeries

    f = 0.0:0.25:512.0
    g = IMRPhenomD(; fmin = 20.0)
    # One joint sample supplies both the source and the sky position.
    θ = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        ra = 1.2,
        dec = -0.4,
        psi = 0.7,
        geocent_time = 1126259462.25,
    )
    t0 = 1126259460.0
    pol = parent(hphc(f, θ, g))
    h = project(pol, θ, detectors.H1; frequencies = f, start_time = t0)

    curve = InterpolatedPSD(sensitivities.H1)
    S = [20.0 <= x < last(f) ? curve(x) : 0.0 for x in f]
    noise = GaussianNoise(S, step(f))
    metric = NoiseMetric(noise)
    @test metric.W == whitening_factor(noise)
    @test metric.df == step(noise)
    n = rand(Xoshiro(42), noise)
    data = h + n
    @test check_template(h, metric) === nothing
    @test metric(h, data) ≈ real(dot(h, metric, data))
    @test log_likelihood_ratio(h, data, metric) ≈
        real(dot(h, metric, data)) - optimal_snr²(h, metric) / 2

    fill!(pol, ComplexF64(NaN, NaN))
    out = fill(ComplexF64(NaN, NaN), size(h))
    @test hphc!(pol, f, waveform_parameters(g, θ), g) === pol
    project!(out, pol, θ, detectors.H1; frequencies = f, start_time = t0)
    @test out == h
    noise_buf = fill(ComplexF64(NaN, NaN), size(noise))
    @test rand!(Xoshiro(42), noise, noise_buf) === noise_buf
    @test noise_buf == n
    white = fill(ComplexF64(NaN, NaN), size(h))
    @test whiten!(white, out, metric) ≈ whiten(h, metric)
end
