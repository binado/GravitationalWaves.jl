# Shared fused frequency-loop drivers.

const AlignedBBHGenerator = Union{TaylorF2, IMRPhenomD, IMRPhenomXAS}

function prepare_parameters(params, ::AlignedBBHGenerator)
    T, p = promote_parameters(aligned_parameters(params))
    return T, promote_kernel_parameters(p)
end
function prepare_parameters(params, ::IMRPhenomXAS_NRTidalv3)
    base = aligned_parameters(params)
    T, p = promote_parameters(merge(base, tidal_lambdas(params, base)))
    return T, promote_kernel_parameters(p)
end

output_eltype(::Type{T}, f::AbstractRange{<:Real}) where {T} = typeof(
    zero(T) + zero(eltype(f)),
)

function _amplitude_phase(f::AbstractRange{<:Real}, params, g)
    T, p = prepare_parameters(params, g)
    S = output_eltype(T, f)
    amplitude = zeros(S, length(f))
    phase = zeros(S, length(f))
    return write_amplitude_phase!(amplitude, phase, f, p, g)
end

function _amplitude_phase!(amplitude, phase, f, params, g)
    Base.require_one_based_indexing(amplitude, phase)
    length(amplitude) == length(phase) == length(f) ||
        throw(DimensionMismatch("amplitude and phase must each have length(f) entries"))
    # fatou-ignore non-public-access: Base.mightalias is the only aliasing check; it has no public equivalent
    Base.mightalias(amplitude, phase) &&
        throw(ArgumentError("amplitude and phase buffers must not alias"))
    _, p = prepare_parameters(params, g)
    fill!(amplitude, zero(eltype(amplitude)))
    fill!(phase, zero(eltype(phase)))
    return write_amplitude_phase!(amplitude, phase, f, p, g)
end

# Output is zero on entry. Evaluate the model once per active frequency bin.
function write_amplitude_phase!(amplitude, phase, f, p, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return (; amplitude, phase)
    kernel = build_kernel(f, p, g, f_start, f_max)
    for i in lo:hi
        amplitude[i], phase[i] = kernel(f, i)
    end
    return (; amplitude, phase)
end

function _hphc_kernel(f::AbstractRange{<:Real}, params, g)
    T, p = prepare_parameters(params, g)
    S = output_eltype(T, f)
    # `complex(zero(S))`, not `Complex{S}`: `S` may be a traced number type.
    h = zeros(typeof(complex(zero(S))), length(f), 2)
    return write_polarizations!(h, f, p, g)
end

function _hphc_kernel!(h, f, params, g)
    Base.require_one_based_indexing(h)
    size(h) == (length(f), 2) ||
        throw(DimensionMismatch("polarization output must have size (length(f), 2)"))
    _, p = prepare_parameters(params, g)
    fill!(h, zero(eltype(h)))
    return write_polarizations!(h, f, p, g)
end

function write_polarizations!(h, f, p, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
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

function amplitude_phase(
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedBBHParameters},
    g::AlignedBBHGenerator,
)
    return _amplitude_phase(f, params, g)
end

function amplitude_phase(
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedTidalParameters},
    g::IMRPhenomXAS_NRTidalv3,
)
    return _amplitude_phase(f, params, g)
end

function hphc(
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedBBHParameters},
    g::AlignedBBHGenerator,
)
    return _hphc_kernel(f, params, g)
end

function hphc(
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedTidalParameters},
    g::IMRPhenomXAS_NRTidalv3,
)
    return _hphc_kernel(f, params, g)
end

function amplitude_phase!(
    amplitude::AbstractVector,
    phase::AbstractVector,
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedBBHParameters},
    g::AlignedBBHGenerator,
)
    return _amplitude_phase!(amplitude, phase, f, params, g)
end

function amplitude_phase!(
    amplitude::AbstractVector,
    phase::AbstractVector,
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedTidalParameters},
    g::IMRPhenomXAS_NRTidalv3,
)
    return _amplitude_phase!(amplitude, phase, f, params, g)
end

function hphc!(
    h::AbstractMatrix,
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedBBHParameters},
    g::AlignedBBHGenerator,
)
    return _hphc_kernel!(h, f, params, g)
end

function hphc!(
    h::AbstractMatrix,
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, AlignedTidalParameters},
    g::IMRPhenomXAS_NRTidalv3,
)
    return _hphc_kernel!(h, f, params, g)
end
