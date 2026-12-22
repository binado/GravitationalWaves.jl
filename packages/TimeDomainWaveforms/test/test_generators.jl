using TestItems

# The surrogate needs its model data, downloaded on first use unless `GWSURROGATES_DATA_DIR` is set.
@testitem "one bilby sample across generators" tags = [:reference] setup = [
    Common,
    Setup_reference,
] begin
    using FrequencyDomainWaveforms: IMRPhenomXAS
    using GWMatchedFiltering: optimal_snr_squared
    using GWSourceParameters: CBCParameters, source_parameters
    using SurrogateWaveforms: SurrogateWaveforms

    if lal_configured()
        # A joint inference sample. The masses and spins are unequal, so a generator that reads the
        # ratio upside down or swaps the bodies gives a different waveform.
        θ = (;
            chirp_mass = 24.0,
            mass_ratio = 0.5,
            chi_1 = 0.4,
            chi_2 = -0.3,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 0.7,
            ra = 1.2,
            dec = -0.4,
            psi = 0.7,
            geocent_time = 1126259462.25,
        )
        f = 0.0:0.25:1024.0
        grid = SpectralGrid(f; time_samples = 8192)
        band = (; minimum_frequency = 20.0, reference_frequency = 30.0)
        taper = (0.1, 0.005)
        surrogate = SurrogateWaveforms.PrecessingGenerator(
            SurrogateWaveforms.load_surrogate(:NRSur7dq4);
            f_ref = 30.0,
            ell_max = 2,
        )
        lal = LALWaveformGenerator{FrequencyDomain}("IMRPhenomXAS"; band...)
        generators = (;
            frequency_domain = IMRPhenomXAS(; band...),
            time_domain = FourierTransformed(IMRPhenomT(; band...); taper),
            surrogate = FourierTransformed(surrogate; taper),
        )
        W = AbstractWaveformsTests.flat_whitening(
            f;
            nchannels = 2,
            minimum_frequency = 35.0,
            maximum_frequency = 200.0,
        )
        reference = parent(hphc(grid, θ, lal))
        norm = optimal_snr_squared(reference, W, step(f))
        @testset "$name" for (name, g) in pairs(generators)
            h = parent(hphc(grid, θ, g))
            # The models agree to about 5e-5. Swapped spins give 0.26, and a ratio of 0.9 instead
            # of 0.5 gives 6e-3.
            @test mismatch(h, reference, W, f) < 2.0e-4
            @test optimal_snr_squared(h, W, step(f)) ≈ norm rtol = 0.02
        end
        # The physical binary and the prepared value replace the sample in every generator.
        source = source_parameters(θ)
        @test source isa CBCParameters
        @testset "input forms, $(nameof(typeof(g)))" for g in (generators..., lal)
            h = hphc(grid, θ, g)
            @test hphc(grid, source, g) == h
            @test hphc(grid, waveform_parameters(g, θ), g) == h
        end
    end
end
