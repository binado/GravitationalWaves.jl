using TestItems

@testsnippet Setup_interface begin
    using AbstractWaveformsTests

    # Both backends are loaded unqualified: the interface names are shared, not ambiguous.
    using LALWaveforms

    # The numeric cross-check needs the LAL shared libraries (`LALWAVEFORMS_LIBDIR`); the rest of the
    # interface checks do not. The full LAL comparison is `just test-reference-waveforms`.
    include("lal_availability.jl")
end

@testitem "LAL availability distinguishes failures" setup = [Common, Setup_interface] begin
    missing() = throw(LALWaveforms.LALError(:libdir, 0, "missing libraries"))
    broken() = throw(LALWaveforms.LALError(:XLALSimInspiralFD, 1, "evaluation failed"))
    binding() = error("symbol lookup failed")
    @test !lal_available(missing)
    @test_throws LALWaveforms.LALError lal_available(broken)
    @test_throws ErrorException lal_available(binding)
end

@testitem "common interface" setup = [Common, Setup_interface] begin
    params = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        a_1 = 0.3,
        a_2 = 0.1,
        tilt_1 = 0.0,
        tilt_2 = 0.0,
    )
    f = range(0, 512; step = 0.25)
    # Code written against the interface only.
    strain_norm(g) = sqrt(sum(abs2, hphc(f, params, g)[:, 1]))

    @test AbstractWaveformGenerator === LALWaveforms.AbstractWaveformGenerator
    @test FrequencyDomainWaveforms.hphc === LALWaveforms.hphc
    @test FrequencyDomainWaveforms.waveform_parameters === LALWaveforms.waveform_parameters
    if lal_available()
        native, lal = IMRPhenomD(), LALWaveformGenerator("IMRPhenomD")
        @test approximant(native) == approximant(lal)
        @test native isa AbstractWaveformGenerator && lal isa AbstractWaveformGenerator
        @test strain_norm(native) ≈ strain_norm(lal) rtol = 1.0e-10
        @test is_differentiable(native) && !is_differentiable(lal)
    end
end
