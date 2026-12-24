# Run with --project=packages/SurrogateWaveforms. Model data is needed only for generation timings.
using SurrogateWaveforms
using AbstractWaveforms: hphc, mode_sum, spherical_modes, waveform_parameters
using GWSourceParameters: CBCParameters, spins_to_lal_frame

function previous_sum(modes, ell_max, theta, phi_ref)
    phi = π / 2 - phi_ref
    h = zeros(ComplexF64, size(modes, 1))
    for l in 2:ell_max, m in (-l):l
        d = real(SurrogateWaveforms.wigner_D_element(
            l,
            m,
            2,
            complex(cos(theta / 2)),
            complex(sin(theta / 2)),
        ))
        y = sqrt((2l + 1) / (4π)) * d * cis(m * phi)
        for k in eachindex(h)
            h[k] += y * modes[k, SurrogateWaveforms.mode_column(l, m)]
        end
    end
    return h
end

function measure(f; repeats = 20)
    f()
    times = [@elapsed f() for _ in 1:repeats]
    return (; seconds = sort(times)[cld(repeats, 2)], bytes = @allocated(f()))
end

# Inputs of the dimensionless kernels: q = mass_1 / mass_2 ≥ 1 and Cartesian spins at the reference
# frequency.
function cartesian_parameters(g, θ)
    source = CBCParameters(θ)
    frame = spins_to_lal_frame(NamedTuple(source), g.reference_frequency)
    return (;
        total_mass = source.mass_1 + source.mass_2,
        source.luminosity_distance,
        mass_ratio = source.mass_1 / source.mass_2,
        spin_1 = (frame.s1x, frame.s1y, frame.s1z),
        spin_2 = (frame.s2x, frame.s2y, frame.s2z),
        inclination = frame.iota,
        phi_ref = source.phase,
    )
end

function previous_strain(g, params; dt)
    t_scale = SurrogateWaveforms.MSUN_IN_SECONDS * params.total_mass
    amp_scale = params.total_mass *
        SurrogateWaveforms.MSUN_IN_SECONDS *
        SurrogateWaveforms.SPEED_OF_LIGHT /
        (1.0e6 * params.luminosity_distance * SurrogateWaveforms.PARSEC)
    r = SurrogateWaveforms.inertial_modes(
        g.surrogate,
        params.mass_ratio,
        params.spin_1,
        params.spin_2;
        ell_max = g.ell_max,
        f_ref = g.reference_frequency * t_scale,
        f_low = g.minimum_frequency * t_scale,
        dt = dt / t_scale,
    )
    h = previous_sum(r.modes, g.ell_max, params.inclination, params.phi_ref)
    return (;
        t = r.t .* t_scale,
        hplus = real.(h) .* amp_scale,
        hcross = -imag.(h) .* amp_scale,
    )
end

println("Julia ", VERSION, "; CPU ", Sys.CPU_NAME)
for ell_max in (4, 5), n in (1, 2000, 20000)
    labels = Tuple((l, m) for l in 2:ell_max for m in (-l):l)
    modes = [complex(sin(k + j), cos(k - j)) for k in 1:n, j in eachindex(labels)]
    old = () -> previous_sum(modes, ell_max, 0.9, 0.4)
    shared = () -> mode_sum(modes, labels, 0.9, π / 2 - 0.4)
    @assert old() ≈ shared()
    println((; ell_max, n, previous = measure(old), shared = measure(shared)))
end
for model in (:NRSur7dq4, :NRSur7dq4v2)
    surrogate = SurrogateWaveforms.PrecessingSurrogate(model; download = false)
    g = SurrogateWaveforms.PrecessingGenerator(surrogate; reference_frequency = 25.0)
    θ = (;
        total_mass = 60.0,
        mass_ratio = 1 / 2.2,
        a_1 = 0.54,
        a_2 = 0.59,
        tilt_1 = 0.73,
        tilt_2 = 2.1,
        phi_12 = 1.2,
        phi_jl = 0.9,
        luminosity_distance = 400.0,
        theta_jn = 0.7,
        phase = 0.3,
    )
    cartesian = cartesian_parameters(g, θ)
    # The previous path takes converted inputs, so compare it with prepared parameters.
    p = waveform_parameters(g, θ)
    old = () -> previous_strain(g, cartesian; dt = 1 / 4096)
    shared = () -> hphc(p, g; dt = 1 / 4096)
    # Columns of the plus/cross TimeSeries.
    @assert old().hplus ≈ parent(shared())[:, 1]
    @assert old().hcross ≈ parent(shared())[:, 2]
    println((;
        model,
        previous = measure(old),
        preparation = measure(() -> waveform_parameters(g, θ)),
        modes = measure(() -> spherical_modes(p, g; dt = 1 / 4096)),
        strain = measure(shared),
    ))
end
