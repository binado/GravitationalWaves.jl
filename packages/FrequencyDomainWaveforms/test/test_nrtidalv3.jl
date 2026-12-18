using TestItems

@testsnippet Setup_nrtidal begin
    using ForwardDiff: ForwardDiff
    using FiniteDifferences: central_fdm, grad
end

@testitem "NRTidalv3 tides" setup = [Common, Setup_nrtidal] begin
    bns = (
        mass_1 = 1.4,
        mass_2 = 1.2,
        luminosity_distance = 100.0,
        theta_jn = 0.3,
        phase = 0.4,
        a_1 = 0.05,
        a_2 = -0.02,
        tilt_2 = Float64(π),
        lambda_1 = 500.0,
        lambda_2 = 400.0,
    )
    f = range(0, 1024; step = 1.0)
    generator = IMRPhenomXAS_NRTidalv3(;
        reference_frequency = 50.0,
        minimum_frequency = 20.0,
    )
    @test validate_parameters(f, bns, generator) === nothing
    @test is_differentiable(generator)
    @test spin_support(generator) === :aligned

    quiet = merge(bns, (; lambda_1 = 0.0, lambda_2 = 0.0))
    loud = merge(bns, (; lambda_1 = 1500.0, lambda_2 = 1200.0))
    h_quiet = hphc(f, quiet, generator)
    h_ref = hphc(f, bns, generator)
    h_loud = hphc(f, loud, generator)
    band = 20 .<= f .<= 1024
    @test maximum(abs, h_ref[band, 1] .- h_quiet[band, 1]) > 1.0e-25
    @test maximum(abs, h_loud[band, 1] .- h_ref[band, 1]) >
        maximum(abs, h_ref[band, 1] .- h_quiet[band, 1])
    @test all(isfinite, h_ref)

    # The black-hole generator still refuses tidal parameters.
    @test_throws ArgumentError validate_parameters(f, bns, IMRPhenomXAS())

    # Larger deformabilities move the tidal merger earlier.
    f_low = FrequencyDomainWaveforms.nrtidalv3_merger_frequency(
        1.4,
        1.4,
        0.0,
        0.0,
        0.0,
        0.0,
    )
    f_high = FrequencyDomainWaveforms.nrtidalv3_merger_frequency(
        1.4,
        1.4,
        0.0,
        0.0,
        2000.0,
        2000.0,
    )
    @test f_high < f_low
    @test f_low > 0

    model = FrequencyDomainWaveforms.nrtidalv3_model(1.4, 1.2, 0.05, -0.02, 500.0, 400.0)
    Mf_merger = (1.4 + 1.2) * FrequencyDomainWaveforms.MTSUN_SI * f_low
    # The last point sits just above the phase taper, where the Planck argument is huge.
    for Mf in (
            1.0e-4,
            1.0e-3,
            0.01,
            0.02,
            1.15 * Mf_merger + 1.0e-4,
            1.2 * Mf_merger,
            1.25 * Mf_merger,
        )
        correction(x) = FrequencyDomainWaveforms.nrtidalv3_phase_correction(
            x,
            model,
            Mf_merger,
        )
        expected = ForwardDiff.derivative(correction, Mf)
        analytic = FrequencyDomainWaveforms.nrtidalv3_phase_derivative(Mf, model, Mf_merger)
        @test analytic ≈ expected rtol = 1.0e-8 atol = 1.0e-8
    end

    # Inspiral band below the BNS merger: the taper is outside the grid, so the loss is smooth.
    ad_f = range(0, 256; step = 1.0)
    ad_generator = IMRPhenomXAS_NRTidalv3(;
        minimum_frequency = 30.0,
        maximum_frequency = 200.0,
    )
    function loss(x)
        params = (
            mass_1 = 1.4,
            mass_2 = 1.2,
            luminosity_distance = 100.0,
            theta_jn = 0.2,
            phase = 0.3,
            a_1 = x[3],
            a_2 = x[4],
            lambda_1 = x[1],
            lambda_2 = x[2],
        )
        h = hphc(ad_f, params, ad_generator)
        # Early-inspiral |h|^2 is ~1e-45; scale it into an O(1) loss so the
        # finite-difference comparison is not absorbed by an absolute tolerance.
        return 1.0e48 * sum(abs2, h[:, 1])
    end
    x0 = [500.0, 400.0, 0.04, -0.03]
    automatic = ForwardDiff.gradient(loss, x0)
    finite = grad(central_fdm(5, 1), loss, x0)[1]
    @test all(isfinite, automatic)
    @test all(!=(0), automatic[1:2])
    @test automatic ≈ finite rtol = 1.0e-6 atol = 1.0e-8

    # A 1 Hz bin just above merger makes the Planck argument ~1e4. The taper must
    # stay finite there, and a loss that crosses the merger window must too.
    f_merger = FrequencyDomainWaveforms.nrtidalv3_merger_frequency(
        1.4,
        1.4,
        0.0,
        0.0,
        800.0,
        800.0,
    )
    M = 2.8 * FrequencyDomainWaveforms.MTSUN_SI
    bin = ceil(f_merger)
    edge_taper(y) = FrequencyDomainWaveforms.planck_taper(M * bin, y[1], 1.2 * y[1])
    edge = ForwardDiff.gradient(edge_taper, [M * f_merger])
    edge_slope = FrequencyDomainWaveforms.planck_taper_derivative(
        M * bin,
        M * f_merger,
        1.2 * M * f_merger,
    )
    @test all(isfinite, edge)
    @test isfinite(edge_slope)
    @test edge[1] ≈ 0 atol = 1.0e-30
    @test edge_slope ≈ 0 atol = 1.0e-30

    f_hi = ceil(1.3 * f_merger) + 1
    taper_f = range(0, f_hi; step = 1.0)
    taper_generator = IMRPhenomXAS_NRTidalv3(;
        minimum_frequency = 20.0,
        maximum_frequency = f_hi,
    )
    function taper_loss(x)
        params = (
            mass_1 = 1.4,
            mass_2 = 1.4,
            luminosity_distance = 100.0,
            theta_jn = 0.3,
            phase = 0.2,
            lambda_1 = x[1],
            lambda_2 = x[2],
        )
        h = hphc(taper_f, params, taper_generator)
        return 1.0e46 * sum(abs2, h[:, 1])
    end
    taper_x0 = [800.0, 800.0]
    taper_automatic = ForwardDiff.gradient(taper_loss, taper_x0)
    taper_finite = grad(central_fdm(5, 1), taper_loss, taper_x0)[1]
    @test all(isfinite, taper_automatic)
    @test all(!=(0), taper_automatic)
    @test taper_automatic ≈ taper_finite rtol = 1.0e-6 atol = 1.0e-8
end

# Complex h+ and hx from ripplegw 0.5.1 (GW-JAX-Team/ripple 3a61e76),
# `IMRPhenomXAS_NRTidalv3` with component lambdas, coalescence time 0, and the
# same reference frequency. The grid reaches 2048 Hz so the merger alignment matches.
@testitem "NRTidalv3 matches ripple" setup = [Common] begin
    cases = (
        equal = (
            params = (
                mass_1 = 1.4,
                mass_2 = 1.4,
                luminosity_distance = 40.0,
                theta_jn = 0.4,
                phase = 0.5,
                a_1 = 0.0,
                a_2 = 0.0,
                lambda_1 = 400.0,
                lambda_2 = 400.0,
            ),
            fref = 50.0,
        ),
        unequal = (
            params = (
                mass_1 = 1.6,
                mass_2 = 1.2,
                luminosity_distance = 80.0,
                theta_jn = 0.8,
                phase = 1.1,
                a_1 = 0.1,
                a_2 = 0.05,
                tilt_2 = Float64(π),
                lambda_1 = 800.0,
                lambda_2 = 200.0,
            ),
            fref = 40.0,
        ),
        high = (
            params = (
                mass_1 = 1.4,
                mass_2 = 1.35,
                luminosity_distance = 150.0,
                theta_jn = 0.0,
                phase = 0.0,
                a_1 = 0.02,
                a_2 = 0.02,
                lambda_1 = 1500.0,
                lambda_2 = 1200.0,
            ),
            fref = 20.0,
        ),
        lowlam = (
            params = (
                mass_1 = 1.5,
                mass_2 = 1.3,
                luminosity_distance = 60.0,
                theta_jn = 1.0,
                phase = 0.7,
                a_1 = 0.0,
                a_2 = 0.08,
                lambda_1 = 0.4,
                lambda_2 = 30.0,
            ),
            fref = 30.0,
        ),
    )
    # name, frequency, real(h+), imag(h+), real(hx), imag(hx)
    samples = (
        (
            "equal",
            20.0,
            5.7329621582955875e-23,
            -2.8608710489689213e-23,
            -2.8512261742752492e-23,
            -5.7136345826398261e-23,
        ),
        (
            "equal",
            100.0,
            6.4114477453278645e-24,
            -7.1928453127843248e-24,
            -7.1685960227795295e-24,
            -6.3898327864393815e-24,
        ),
        (
            "equal",
            800.0,
            -6.5440333866189376e-25,
            -3.1987099260361279e-25,
            -3.1879260927594958e-25,
            6.5219714408252278e-25,
        ),
        (
            "equal",
            1800.0,
            -1.2928765804142949e-25,
            -1.3391888224825786e-25,
            -1.3346740057841238e-25,
            1.2885178965033325e-25,
        ),
        (
            "unequal",
            40.0,
            1.1159008417514554e-23,
            -1.7572896283286573e-24,
            -1.6484654334930778e-24,
            -1.0467961201038091e-23,
        ),
        (
            "unequal",
            400.0,
            -6.1948859489815603e-25,
            -3.6339898584467524e-25,
            -3.4089466931022589e-25,
            5.8112534136109712e-25,
        ),
        (
            "unequal",
            1600.0,
            4.1927250094818384e-26,
            -1.0011286917675294e-26,
            -9.3913149901563385e-27,
            -3.9330808870967239e-26,
        ),
        (
            "high",
            20.0,
            -1.2877517364644806e-23,
            -1.2877517364675009e-23,
            -1.2877517364675009e-23,
            1.2877517364644806e-23,
        ),
        (
            "high",
            600.0,
            -3.7958827403362208e-27,
            3.0038998229638903e-25,
            3.0038998229638903e-25,
            3.7958827403362208e-27,
        ),
        (
            "high",
            1400.0,
            -1.6656914358818729e-26,
            -5.2971827256845073e-26,
            -5.2971827256845073e-26,
            1.6656914358818729e-26,
        ),
        (
            "lowlam",
            50.0,
            9.9495211109776456e-24,
            -2.0378053387141932e-24,
            -1.7044790919099335e-24,
            -8.3220660904139453e-24,
        ),
        (
            "lowlam",
            300.0,
            -1.0480524789052211e-24,
            5.8519607001230163e-25,
            4.8947485172121493e-25,
            8.7662128643037714e-25,
        ),
        (
            "lowlam",
            1200.0,
            -1.9332701940565704e-25,
            6.3239073004538105e-26,
            5.2894982499169343e-26,
            1.6170428853922275e-25,
        ),
    )
    f = range(0, 2048; step = 1.0)
    waveforms = Dict{String, Matrix{ComplexF64}}()
    for (name, case) in pairs(cases)
        generator = IMRPhenomXAS_NRTidalv3(;
            reference_frequency = case.fref,
            minimum_frequency = 20.0,
            maximum_frequency = 2048.0,
        )
        waveforms[string(name)] = hphc(f, case.params, generator)
    end
    for sample in samples
        name, frequency, hpr, hpi, hcr, hci = sample
        i = findfirst(==(frequency), f)
        h = waveforms[name]
        @test h[i, 1] ≈ complex(hpr, hpi) rtol = 1.0e-9 atol = 1.0e-34
        @test h[i, 2] ≈ complex(hcr, hci) rtol = 1.0e-9 atol = 1.0e-34
    end
end
