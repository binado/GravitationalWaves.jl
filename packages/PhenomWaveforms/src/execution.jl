# Shared fused frequency-loop drivers.

output_eltype(::PreparedParameters{T}, f::AbstractRange{<:Real}) where {T} = typeof(
    zero(T) + zero(eltype(f)),
)

# Everything that depends on the grid, checked before any sample is written.
function check_evaluation(f, p, g)
    Base.require_one_based_indexing(f)
    check_frequency_grid(f; require_dc = false)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    require(last(f) > f_start, _empty_band, "grid end", last(f), f_start)
    require(f_max > 0, MAX_FREQUENCY_ISCO_MESSAGE)
    require(f_max > f_start, _empty_band, "maximum frequency", f_max, f_start)
    check_cutoff(p, g, f_start)
    return nothing
end

# Every model with an intrinsic cutoff stops at a frequency set by the total mass.
function check_cutoff(p, g::TaylorF2, f_start)
    g.cutoff === nothing && return nothing
    return require(
        p.model.f_cut > f_start,
        _empty_band,
        "model cutoff",
        p.model.f_cut,
        f_start,
    )
end
function check_cutoff(p, g, f_start)
    return require(
        p.model.f_cut > f_start,
        _empty_band,
        "model cutoff",
        p.model.f_cut,
        f_start,
    )
end

function _empty_band(name, value, f_start)
    return ArgumentError("$name $value Hz must exceed the starting frequency $f_start Hz")
end

function _amplitude_phase(f::AbstractRange{<:Real}, params, g)
    p = waveform_parameters(g, params)
    check_evaluation(f, p, g)
    S = output_eltype(p, f)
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
    p = waveform_parameters(g, params)
    check_evaluation(f, p, g)
    fill!(amplitude, zero(eltype(amplitude)))
    fill!(phase, zero(eltype(phase)))
    return write_amplitude_phase!(amplitude, phase, f, p, g)
end

# Output is zero on entry. Evaluate the model once per active frequency bin.
function write_amplitude_phase!(amplitude, phase, f, p, g)
    f_min, f_max = frequency_bounds(g, f)
    lo, hi = frequency_slice(f, start_frequency(g, f_min), f_min, f_max)
    lo > hi && return (; amplitude, phase)
    kernel = build_kernel(f, p, g, f_max)
    for i in lo:hi
        amplitude[i], phase[i] = kernel(f, i)
    end
    return (; amplitude, phase)
end

function _hphc_kernel(f::AbstractRange{<:Real}, params, g)
    p = waveform_parameters(g, params)
    check_evaluation(f, p, g)
    S = output_eltype(p, f)
    # `complex(zero(S))`, not `Complex{S}`: `S` may be a traced number type.
    h = zeros(typeof(complex(zero(S))), length(f), 2)
    return write_polarizations!(h, f, p, g)
end

function _hphc_kernel!(h, f, params, g)
    Base.require_one_based_indexing(h)
    size(h) == (length(f), 2) ||
        throw(DimensionMismatch("polarization output must have size (length(f), 2)"))
    p = waveform_parameters(g, params)
    check_evaluation(f, p, g)
    fill!(h, zero(eltype(h)))
    return write_polarizations!(h, f, p, g)
end

function write_polarizations!(h, f, p, g)
    f_min, f_max = frequency_bounds(g, f)
    lo, hi = frequency_slice(f, start_frequency(g, f_min), f_min, f_max)
    lo > hi && return h
    cfac = cos(p.values.theta_jn)
    pfac = oftype(cfac, 0.5) * (one(cfac) + cfac * cfac)
    kernel = build_kernel(f, p, g, f_max)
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

function amplitude_phase(f::AbstractRange{<:Real}, params, g::AlignedGenerator)
    return _amplitude_phase(f, params, g)
end

function raw_polarizations(f::AbstractRange{<:Real}, params, g::AlignedGenerator)
    return _hphc_kernel(f, params, g)
end

function amplitude_phase!(
    amplitude::AbstractVector,
    phase::AbstractVector,
    f::AbstractRange{<:Real},
    params,
    g::AlignedGenerator,
)
    return _amplitude_phase!(amplitude, phase, f, params, g)
end

function raw_polarizations!(
    h::AbstractMatrix,
    f::AbstractRange{<:Real},
    params,
    g::AlignedGenerator,
)
    return _hphc_kernel!(h, f, params, g)
end
