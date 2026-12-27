# The solver and the splines take more than ten seconds to compile, so compile them once at installation.
# The model data may not be available then: use a small artificial model with the types of the real
# ones. Its waveforms have no physical meaning.

# One fit per value, independent of the binary.
constant_fits(values) = FitSet(
    NRSUR7DQ4_FIT_SETTINGS,
    [zeros(Int, 7, 1) for _ in values],
    [[value] for value in values],
)

function artificial_surrogate(params)
    settings = NRSUR7DQ4_FIT_SETTINGS
    # An orbital frequency that increases through the reference one, with no precession.
    t = collect(range(-4300.0, 100.0; length = 23))
    rates = [k == 3 ? omega : 0.0 for k in 1:9, omega in range(0.014, 0.3; length = 23)]
    dynamics = DynamicsSurrogate(params, settings, t, constant_fits(vec(rates)), 0.201)
    # The modes of ell = 2: two parts for m = 0 and four for m = 1, 2.
    basis = reshape(@.(exp(-(t / 100)^2)), :, 1)
    component = CoorbitalComponent([1], constant_fits([1.0]), basis)
    coorbital = CoorbitalSurrogate(
        params,
        settings,
        t,
        ones(length(t), 1),
        2,
        fill(component, 10),
        [1 3 7],
    )
    return PrecessingSurrogate(dynamics, coorbital)
end

@compile_workload begin
    let masses = (; mass_1 = 40.0, mass_2 = 20.0),
        orientation = (; luminosity_distance = 500.0, theta_jn = 0.6, phase = 0.4),
        aligned = (; chi_1 = 0.4, chi_2 = -0.3),
        precessing = (;
            a_1 = 0.6,
            a_2 = 0.5,
            tilt_1 = 0.9,
            tilt_2 = 2.0,
            phi_12 = 0.7,
            phi_jl = 1.1,
        ),
        times = range(-0.1; step = 1 / 2048, length = 32)
        for params in (NRSur7dq4Params(), NRSur7dq4v2Params())
            generator = PrecessingGenerator(artificial_surrogate(params); fref = 25.0)
            for spins in (aligned, precessing)
                binary = (; masses..., spins..., orientation...)
                hphc(times, binary, generator)
                hphc(binary, generator; dt = 1 / 2048)
            end
        end
    end
end
