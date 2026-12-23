using TestItems

@testsnippet ModelFixture begin
    const READY = python_ready()
    if !READY
        msg = "PyCall cannot import gwsurrogate (see the package README); skipping SurrogatePyCallWaveforms tests"
        get(ENV, "CI", "") == "true" ? error(msg) : @warn msg
    else
        data_path(model) = SurrogateWaveforms.data_path(model)
        cartesian = (
            total_mass = 65.0,
            luminosity_distance = 500.0,
            mass_ratio = 1.24,
            spin_1 = (0.3, 0.2, 0.4),
            spin_2 = (-0.1, 0.5, -0.3),
            inclination = 0.4,
            phi_ref = 1.3,
        )
        params = bilby_parameters(cartesian, 25.0)
        times = range(-0.1, 0.01; step = 1 / 2048)
        g = PyCallGenerator(
            "NRSur7dq4";
            path = data_path(:NRSur7dq4),
            ell_max = 4,
            reference_frequency = 25.0,
        )
    end
end

@testitem "accessors" tags = [:python] setup = [
    Common,
    CartesianReference,
    ModelFixture,
] begin
    if READY
        @test AbstractWaveforms.approximant(g) == "NRSur7dq4"
        @test AbstractWaveforms.reference_frequency(g) == 25.0
        @test AbstractWaveforms.spin_support(g) === :precessing
        @test !AbstractWaveforms.is_differentiable(g)
        @test AbstractWaveforms.domain(g) == AbstractWaveforms.TimeDomain
        @test !AbstractWaveforms.supports_tides(g)
    else
        @test_skip READY
    end
end

@testitem "time-domain mode contract" tags = [:python] setup = [
    Common,
    CartesianReference,
    ModelFixture,
] begin
    if READY
        other = PyCallGenerator(
            "NRSur7dq4";
            path = data_path(:NRSur7dq4),
            ell_max = 4,
            reference_frequency = 30.0,
        )
        aligned = bilby_parameters(
            merge(cartesian, (; spin_1 = (0.0, 0.0, 0.4), spin_2 = (0.0, 0.0, -0.3))),
            25.0,
        )
        for p in (params, aligned)
            source = CBCParameters(p)
            test_modes_td_contract(g; params = p, source, other, times)
            test_modes_td_contract(g; params = p, source, other, dt = 1 / 2048)
        end
    else
        @test_skip READY
    end
end

@testitem "units" tags = [:python] setup = [Common, CartesianReference, ModelFixture] begin
    if READY
        base = spherical_modes(times, params, g)
        # Time scales with the total mass; the strain amplitude with mass over distance.
        # The reference frequency is in Hz, so halve it to keep the same dimensionless initial condition.
        heavier = merge(params, (; mass_1 = 2params.mass_1, mass_2 = 2params.mass_2))
        g_half = PyCallGenerator(
            "NRSur7dq4";
            path = data_path(:NRSur7dq4),
            ell_max = 4,
            reference_frequency = 12.5,
        )
        scaled = spherical_modes(2 .* times, heavier, g_half)
        @test scaled.t ≈ 2 .* base.t
        @test scaled.modes ≈ 2 .* base.modes rtol = 1.0e-10
        farther = spherical_modes(
            times,
            merge(params, (; luminosity_distance = 2params.luminosity_distance)),
            g,
        )
        @test farther.modes ≈ base.modes ./ 2 rtol = 1.0e-12
        @test base.mode_indices == Tuple((l, m) for l in 2:4 for m in (-l):l)
    else
        @test_skip READY
    end
end

@testitem "argument validation" tags = [:python] setup = [
    Common,
    CartesianReference,
    ModelFixture,
] begin
    if READY
        @test_throws MethodError spherical_modes(times, params, g; dt = 1 / 2048)
        @test_throws ArgumentError PyCallGenerator(
            "nonsense";
            path = data_path(:NRSur7dq4),
            reference_frequency = 25.0,
        )
        @test_throws ArgumentError PyCallGenerator(
            "NRSur7dq4";
            path = data_path(:NRSur7dq4),
            ell_max = 9,
            reference_frequency = 25.0,
        )
        @test_throws ArgumentError PyCallGenerator(
            "NRSur7dq4";
            path = data_path(:NRSur7dq4),
            reference_frequency = 10.0,
            minimum_frequency = 20.0,
        )
    else
        @test_skip READY
    end
end
