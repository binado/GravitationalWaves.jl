using TestItems

@testsnippet Setup_contract begin
    using AbstractWaveformsTests
    using FFTW

    const PARAMS = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
end

@testitem "generator contract" setup = [Common, Setup_contract] begin
    f = range(0, 512; step = 0.25)
    settings = (minimum_frequency = 30.0, maximum_frequency = 400.0)
    precessing = (a_1 = 0.4, a_2 = 0.2, tilt_1 = 0.7, tilt_2 = 1.9, phi_jl = 0.3)
    # IMRPhenomD is native FD, IMRPhenomXPHM is precessing with a mode array, TaylorT4 goes
    # through the time-domain path.
    for (name, spins) in (
            ("IMRPhenomD", (chi_1 = 0.3, chi_2 = -0.2)),
            ("IMRPhenomXPHM", precessing),
            ("TaylorT4", (;)),
        )
        params = merge(PARAMS, spins)
        test_generator_contract(
            LALWaveformGenerator{FrequencyDomain}(name; settings...);
            params,
            source = CBCParameters(params),
            other = LALWaveformGenerator{FrequencyDomain}(
                name;
                settings...,
                reference_frequency = 30.0,
            ),
            f,
        )
    end
end

@testitem "Fourier-transformed contract" setup = [Common, Setup_contract] begin
    test_fourier_transformed_contract(
        FourierTransformed(LALWaveformGenerator{TimeDomain}("IMRPhenomT"));
        params = PARAMS,
        source = CBCParameters(PARAMS),
        other = FourierTransformed(LALWaveformGenerator{TimeDomain}(
            "IMRPhenomT";
            reference_frequency = 30.0,
        )),
        grid = 0.0:0.25:2048.0,
        time_samples = 16384,
    )
end
