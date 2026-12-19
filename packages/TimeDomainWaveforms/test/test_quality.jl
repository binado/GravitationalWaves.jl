using TestItems

@testitem "Aqua" setup = [Common, Setup_quality] begin
    Aqua.test_all(TimeDomainWaveforms)
end

@testitem "JET" setup = [Common, Setup_quality] begin
    if JET.JET_AVAILABLE
        @testset "JET" begin
            JET.test_package(TimeDomainWaveforms; target_modules = (TimeDomainWaveforms,))
        end

        # The waveform kernels must be free of runtime dispatch for the AD backends.
        @testset "JET optimisation" begin
            grid = range(-0.15; step = 1 / 4096, length = 100)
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
            generator = IMRPhenomT()
            JET.@test_opt target_modules = (TimeDomainWaveforms, AbstractWaveforms) hphc(
                grid,
                params,
                generator,
            )
            JET.@test_opt target_modules = (
                TimeDomainWaveforms,
                AbstractWaveforms,
            ) spherical_modes(grid, params, generator)
        end
    end
end

@testitem "type stability" setup = [Common, Setup_quality] begin
    grid = range(-0.15; step = 1 / 4096, length = 100)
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
    for generator in (IMRPhenomT(), IMRPhenomTHM())
        @test (@inferred hphc(grid, params, generator)) isa TimeSeries{Float64}
        @test (@inferred spherical_modes(grid, params, generator)) isa NamedTuple
    end
end
