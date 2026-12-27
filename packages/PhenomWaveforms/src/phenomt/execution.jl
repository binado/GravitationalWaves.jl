function spherical_modes(t::AbstractVector{<:Real}, params, g::PhenomTGenerator)
    return sample_modes(t, waveform_parameters(g, params))
end

function spherical_modes(params, g::PhenomTGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    p = waveform_parameters(g, params)
    m = p.model
    n = floor(Int, (500 - m.start) * m.seconds / dt)
    return sample_modes(range(m.start * m.seconds; step = dt, length = n), p)
end

function sample_modes(times, p)
    m = p.model
    labels = mode_labels(p.generator)
    modes = zeros(
        Complex{promote_type(typeof(m.scale), typeof(m.offset))},
        length(times),
        length(labels),
    )
    for i in eachindex(times)
        t = times[i] / m.seconds
        if m.start * m.seconds <= times[i] && t <= 500
            h = m.scale *
                phenomt_amplitude(t, m.amp, m.ph) *
                cis(-(phenomt_phase(t, m.ph) - m.offset))
            modes[i, 1] = h
            modes[i, 2] = conj(h)
        end
    end
    fill_harmonics!(modes, times, m, p.harmonics)
    return (; t = times, mode_indices = labels, modes)
end
