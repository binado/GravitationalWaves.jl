function spherical_modes(t::AbstractVector{<:Real}, params, g::PhenomTGenerator)
    return sample_modes(t, waveform_parameters(g, params), g)
end

function spherical_modes(params, g::PhenomTGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    p = waveform_parameters(g, params)
    m = p.model
    n = floor(Int, (500 - m.start) * m.seconds / dt)
    return sample_modes(range(m.start * m.seconds; step = dt, length = n), p, g)
end

function sample_modes(times, p, g)
    m = p.model
    labels = mode_labels(g)
    modes = zeros(
        Complex{promote_type(typeof(m.scale), typeof(m.offset))},
        length(times),
        length(labels),
    )
    for i in eachindex(times)
        t = times[i] / m.seconds
        if m.start * m.seconds <= times[i] && t <= 500
            # The phase and frequency of the (2,2) mode set those of the others.
            phase = phenomt_phase(t, m.ph)
            x = t < AMPLITUDE_CUT ? orbital_x(t, m.ph) : zero(phase)
            h = m.scale * abs(mode_amplitude(t, m.amp, x)) * cis(-(phase - m.offset))
            modes[i, 1] = h
            modes[i, 2] = conj(h)
            fill_harmonics!(modes, i, t, x, phase, m, p.harmonics)
        end
    end
    return (; t = times, mode_indices = labels, modes)
end
