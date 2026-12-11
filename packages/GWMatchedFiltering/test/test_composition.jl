using TestItems

@testitem "Single-detector injection with prepared noise" setup = [Common] begin
    using FrequencyDomainWaveforms
    using GWDetectors
    using GWNoise

    f = 0.0:0.5:512.0
    g = IMRPhenomD(; minimum_frequency = 20.0)
    p = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    t0 = 1126259460.0
    pol = g(f, p)
    h = project_fd(pol, sky, detectors.H1; frequencies = f, epoch = t0)

    S = band_psd(TabulatedPSD(sensitivities.H1), f; fmin = 20.0)
    noise = GaussianNoise(S, step(f))
    metric = NoiseMetric(whitening_factor(noise), step(f))
    data = h + rand(Xoshiro(42), noise)
    @test check_template(h, metric) === nothing
    @test log_likelihood_ratio(h, data, metric) ≈ real(dot(h, metric, data)) - optimal_snr_squared(h, metric) / 2

    out = similar(h)
    hphc_fd!(pol, f, p, g)
    project_fd!(out, pol, sky, detectors.H1; frequencies = f, epoch = t0)
    @test out == h
    white = similar(h)
    @test whiten!(white, out, metric) ≈ whiten(h, metric)
end
