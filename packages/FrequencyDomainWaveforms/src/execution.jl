# Shared fused frequency-loop drivers.

const AlignedBBHGenerator = Union{TaylorF2, IMRPhenomD, IMRPhenomXAS}

prepare_parameters(params, ::AlignedBBHGenerator) = promote_parameters(aligned_parameters(params))
function prepare_parameters(params, ::IMRPhenomXAS_NRTidalv3)
    base = aligned_parameters(params)
    return promote_parameters(merge(base, tidal_lambdas(params, base)))
end

function _amplitude_phase_fd(f::AbstractRange{Float64}, params, g)
    T, p = prepare_parameters(params, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    amplitude = zeros(T, length(f))
    phase = zeros(T, length(f))
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return (; amplitude, phase)
    kernel = build_kernel(f, p, g, f_start, f_max)
    for i in lo:hi
        amplitude[i], phase[i] = kernel(f, i)
    end
    return (; amplitude, phase)
end

function _hphc_fd(f::AbstractRange{Float64}, params, g)
    T, p = prepare_parameters(params, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    h = zeros(Complex{T}, length(f), 2)
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return h
    cfac = cos(p.inclination)
    pfac = oftype(cfac, 0.5) * (one(cfac) + cfac * cfac)
    kernel = build_kernel(f, p, g, f_start, f_max)
    for i in lo:hi
        amp, phi = kernel(f, i)
        s, c = sincos(phi)
        re = amp * c
        im_part = amp * s
        h[i, 1] = complex(pfac * re, pfac * im_part)
        h[i, 2] = complex(cfac * im_part, -(cfac * re))
    end
    return h
end

function amplitude_phase_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedBBHParameters},
        g::AlignedBBHGenerator,
    )
    return _amplitude_phase_fd(f, params, g)
end

function amplitude_phase_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedTidalParameters},
        g::IMRPhenomXAS_NRTidalv3,
    )
    return _amplitude_phase_fd(f, params, g)
end

function hphc_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedBBHParameters},
        g::AlignedBBHGenerator,
    )
    return _hphc_fd(f, params, g)
end

function hphc_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedTidalParameters},
        g::IMRPhenomXAS_NRTidalv3,
    )
    return _hphc_fd(f, params, g)
end
