using TestItems

@testsnippet Setup_quality begin
    using AbstractWaveformsTests

    using Aqua
    using JET
    import AbstractWaveforms
end

@testitem "Aqua" setup = [Common, Setup_quality] begin
    Aqua.test_all(FrequencyDomainWaveforms)
end

@testitem "JET" setup = [Common, Setup_quality] begin
    if JET.JET_AVAILABLE
        @testset "JET" begin
            JET.test_package(
                FrequencyDomainWaveforms;
                target_modules = (FrequencyDomainWaveforms,),
            )
        end

        # The waveform kernels must be free of runtime dispatch for the AD backends.
        @testset "JET optimisation" begin
            f = range(0, 128; step = 0.5)
            f32 = range(0.0f0, 128.0f0; step = 0.5f0)
            params = (
                mass_1 = 36.0,
                mass_2 = 29.0,
                luminosity_distance = 500.0,
                theta_jn = 0.4,
                phase = 1.3,
                a_1 = 0.5,
                a_2 = 0.3,
                tilt_1 = 0.0,
                tilt_2 = Float64(π),
            )
            params32 = (
                mass_1 = 36.0f0,
                mass_2 = 29.0f0,
                luminosity_distance = 500.0f0,
                theta_jn = 0.4f0,
                phase = 1.3f0,
                a_1 = 0.5f0,
                a_2 = 0.3f0,
                tilt_1 = 0.0f0,
                tilt_2 = 0.0f0,
            )
            for generator in (
                    TaylorF2(),
                    IMRPhenomD(),
                    IMRPhenomXAS(),
                    IMRPhenomXAS_NRTidalv3(),
                )
                JET.@test_opt target_modules = (
                    FrequencyDomainWaveforms,
                    AbstractWaveforms,
                ) hphc(f, params, generator)
                JET.@test_opt target_modules = (FrequencyDomainWaveforms,) amplitude_phase(
                    f,
                    params,
                    generator,
                )
                JET.@test_opt target_modules = (
                    FrequencyDomainWaveforms,
                    AbstractWaveforms,
                ) hphc(f32, params32, generator)
                JET.@test_opt target_modules = (FrequencyDomainWaveforms,) amplitude_phase(
                    f32,
                    params32,
                    generator,
                )
                JET.@test_opt target_modules = (
                    FrequencyDomainWaveforms,
                    AbstractWaveforms,
                ) hphc(f32, params, generator)
            end
        end
    end
end

@testitem "type stability" setup = [Common, Setup_quality] begin
    f = range(0, 128; step = 0.5)
    f32 = range(0.0f0, 128.0f0; step = 0.5f0)
    params = (
        chirp_mass = 28.0,
        mass_ratio = 0.8,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    params32 = (
        mass_1 = 36.0f0,
        mass_2 = 29.0f0,
        luminosity_distance = 500.0f0,
        theta_jn = 0.4f0,
        phase = 1.3f0,
    )
    for generator in (TaylorF2(), IMRPhenomD(), IMRPhenomXAS(), IMRPhenomXAS_NRTidalv3())
        @test (@inferred hphc(f, params, generator)) isa FrequencySeries
        @test (@inferred hphc(f32, params32, generator)) isa FrequencySeries{ComplexF32}
        @test (@inferred hphc(f32, params, generator)) isa FrequencySeries{ComplexF64}
    end
end
