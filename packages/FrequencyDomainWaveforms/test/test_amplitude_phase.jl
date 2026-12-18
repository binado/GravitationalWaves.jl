using TestItems

@testsnippet Setup_amplitude_phase begin
    using AbstractWaveformsTests
end

@testitem "analytic amplitude and phase" setup = [Common, Setup_amplitude_phase] begin
    f = range(0, 512; step = 0.5)
    params = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 0.2,
        a_1 = 0.5,
        a_2 = 0.3,
    )
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3)
        @testset "$G" begin
            @test G <: AlignedSpinQuadrupolarWaveformGenerator
            g = G(; minimum_frequency = 20.1, maximum_frequency = 400.3)
            @test supports_frequency_domain(g) && supports_amplitude_phase(g)
            @test !supports_time_domain(g)
            @test supports_tides(g) == (G === IMRPhenomXAS_NRTidalv3)
            test_amplitude_phase_fd_contract(g; params, f)
            a = @inferred amplitude_phase_fd(f, params, g)
            @test eltype(a.amplitude) === eltype(a.phase) === Float64
            amplitude = fill(NaN, length(f))
            phase = fill(NaN, length(f))
            @test (@inferred amplitude_phase_fd!(amplitude, phase, f, params, g)) ===
                (; amplitude, phase)
            @test (; amplitude, phase) == a
            h = fill(ComplexF64(NaN, NaN), length(f), 2)
            @test (@inferred hphc!(h, f, params, g)) === h
            @test h == (@inferred hphc(f, params, g))
            @test_throws DimensionMismatch amplitude_phase_fd!(
                zeros(length(f) - 1),
                phase,
                f,
                params,
                g,
            )
            @test_throws DimensionMismatch amplitude_phase_fd!(
                amplitude,
                zeros(length(f) - 1),
                f,
                params,
                g,
            )
            @test_throws DimensionMismatch hphc!(
                zeros(ComplexF64, length(f) - 1, 2),
                f,
                params,
                g,
            )
            @test_throws DimensionMismatch hphc!(
                zeros(ComplexF64, length(f), 1),
                f,
                params,
                g,
            )
            @test_throws ArgumentError amplitude_phase_fd!(
                amplitude,
                amplitude,
                f,
                params,
                g,
            )
            buf = fill(NaN, length(f) + 1)
            @test_throws ArgumentError amplitude_phase_fd!(
                view(buf, 1:length(f)),
                view(buf, 2:(length(f) + 1)),
                f,
                params,
                g,
            )
            cols = fill(NaN, length(f), 2)
            @test amplitude_phase_fd!(view(cols, :, 1), view(cols, :, 2), f, params, g) == a
            active = a.amplitude .> 0
            @test any(abs.(a.phase[active]) .> 2π)
            shifted = amplitude_phase_fd(f, merge(params, (; phase = 0.4)), g)
            @test shifted.amplitude == a.amplitude
            @test all(
                isapprox.(shifted.phase[active] .- a.phase[active], 0.4; atol = 1.0e-10),
            )
            distant = amplitude_phase_fd(
                f,
                merge(params, (; luminosity_distance = 1000.0)),
                g,
            )
            @test distant.amplitude == a.amplitude ./ 2
            @test distant.phase == a.phase
            empty = G(; minimum_frequency = 600.0, maximum_frequency = 700.0)
            @test all(iszero, amplitude_phase_fd(f, params, empty).amplitude)
            amplitude_phase_fd!(amplitude, phase, f, params, empty)
            @test all(iszero, amplitude) && all(iszero, phase)
            @test all(iszero, hphc!(h, f, params, empty))
            @test_throws ArgumentError validate_parameters(
                f,
                params,
                G(; maximum_frequency = 0.0),
            )
        end
    end
end

@testitem "Phenom frequency ranges starting above zero" setup = [
    Common,
    Setup_amplitude_phase,
] begin
    params = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 0.2,
        a_1 = 0.5,
        a_2 = 0.3,
    )
    for G in (TaylorF2, IMRPhenomD, IMRPhenomXAS)
        g = G(; minimum_frequency = 20.1, maximum_frequency = 400.3)
        full = 0.0:0.125:512.0
        cropped = full[164:end]
        @test validate_parameters(cropped, params, g) === nothing
        a = amplitude_phase_fd(full, params, g)
        b = @inferred amplitude_phase_fd(cropped, params, g)
        @test b.amplitude == a.amplitude[164:end]
        @test b.phase == a.phase[164:end]
        h = hphc(full, params, g)
        cropped_h = hphc(cropped, params, g)
        @test cropped_h[:, 1] == h[:, 1][164:end]
        @test cropped_h[:, 2] == h[:, 2][164:end]

        # Offset by a fraction of the spacing: these frequencies are not integer bins of Δf.
        # TaylorF2's phase carries LAL's `-1/Δf` time shift, so it needs the same step as `fine`.
        offset = G === TaylorF2 ? (20.0625:0.0625:399.9375) : (20.0625:0.125:399.9375)
        fine = 0.0:0.0625:512.0
        expected = amplitude_phase_fd(fine, params, g)
        actual = amplitude_phase_fd(offset, params, g)
        indices = [searchsortedfirst(fine, fi) for fi in offset]
        @test actual.amplitude ≈ expected.amplitude[indices] rtol = 1.0e-12
        @test actual.phase ≈ expected.phase[indices] rtol = 1.0e-12
        for bad in (
                range(-1, 512; step = 0.25),
                100.0:-1.0:20.0,
                range(20.0; step = 1.0, length = 1),
            )
            @test_throws ArgumentError validate_parameters(bad, params, g)
        end
    end
end
