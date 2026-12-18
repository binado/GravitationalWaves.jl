module FDReactantExt

import FrequencyDomainWaveforms as F
using Reactant: @allowscalar, TracedRArray, TracedRNumber

include("phenomd.jl")
include("phenomxas.jl")
include("nrtidalv3.jl")

# Reactant broadcasts scalar results. Pack the two real channels without wrapping
# the phase or evaluating the kernel twice.
function sample(k, frequency)
    amplitude, phase = k(frequency)
    return complex(amplitude, phase)
end

samples(k, frequencies, bins) = sample.(Ref(k), frequencies)
samples(k::F.NRTidalv3Kernel, frequencies, bins) = tidal_sample.(
    Ref(k.coefficients),
    frequencies,
    k.nr_phase[bins],
)

function evaluate(f, p, g)
    f_min, f_max = F.frequency_bounds(g, f)
    f_start = F.start_frequency(g, f_min)
    lo, hi = F.frequency_slice(f, f_start, f_min, f_max)
    bins = lo:hi
    isempty(bins) && return bins, nothing
    # Only coefficient preparation indexes scalar tables (PhenomD QNM splines).
    k = @allowscalar F.build_kernel(f, p, g, f_start, f_max)
    frequencies = collect(f[bins]) .+ zero(p.mass_1)
    return bins, samples(k, frequencies, bins)
end

function F.write_amplitude_phase!(amplitude::TracedRArray, phase, f, p, g)
    bins, values = evaluate(f, p, g)
    if !isempty(bins)
        amplitude[bins] = real.(values)
        phase[bins] = imag.(values)
    end
    return (; amplitude, phase)
end

function F.write_polarizations!(h::TracedRArray, f, p, g)
    bins, values = evaluate(f, p, g)
    isempty(bins) && return h
    c = cos(p.inclination)
    phase = imag.(values)
    strain = real.(values) .* complex.(cos.(phase), sin.(phase))
    h[bins, 1] = strain .* ((1 + c * c) / 2)
    h[bins, 2] = strain .* complex(zero(c), -c)
    return h
end

end
