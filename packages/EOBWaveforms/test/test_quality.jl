using TestItems

@testitem "Aqua" setup = [Common] begin
    using Aqua
    Aqua.test_all(EOBWaveforms)
end

@testitem "JET" setup = [Common] begin
    using JET
    if JET.JET_AVAILABLE
        JET.test_package(EOBWaveforms; target_modules = (EOBWaveforms,))
        # The evolution runs through NonlinearSolve and OrdinaryDiffEq; only evaluation is checked.
        prepared = EOBWaveforms.waveform_parameters(GENERATOR, PARAMS)
        JET.@test_opt target_modules = (EOBWaveforms,) EOBWaveforms.sample_modes(
            GRID,
            prepared,
        )
    end
end

@testitem "Type stability" setup = [Common] begin
    @test (@inferred EOBWaveforms.waveform_parameters(GENERATOR, PARAMS)) isa Any
    @test (@inferred hphc(GRID, PARAMS, GENERATOR)) isa Matrix{Float64}
    @test (@inferred spherical_modes(GRID, PARAMS, GENERATOR)) isa NamedTuple
end
