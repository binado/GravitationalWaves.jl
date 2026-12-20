"""
    AbstractWaveforms.polarizations(f::AbstractRange{<:Real}, params, generator::LALWaveformGenerator) -> Matrix

Frequency-domain plus and cross polarisations on the uniform grid `f` (Hz), following
bilby's `lal_binary_black_hole`. `params` is a `NamedTuple` with bilby's names and
units: required `mass_1`, `mass_2` (detector-frame solar masses),
`luminosity_distance` (Mpc), `theta_jn`, `phase`; optional (default 0) `a_1`, `a_2`,
`tilt_1`, `tilt_2`, `phi_12`, `phi_jl`, `eccentricity`. `CBCParameters` without tides are also
accepted (see [`bilby_parameters`](@ref)).

`f` may select a contiguous band of LAL’s zero-origin grid. The output is zero
outside `minimum_frequency ≤ f ≤ maximum_frequency`.

Throws [`LALError`](@ref) when LAL rejects the input, and `ArgumentError` for
malformed `params` or `f`; mass parameters other than `mass_1`, `mass_2` are converted
with `GWParameterConversion.convert_parameters`.
"""
# LAL evaluates in double precision. Keep Float64 ranges verbatim for exact bin arithmetic.
function lal_frequencies(f::AbstractRange{<:Real})
    return eltype(f) === Float64 ?
        f :
        range(Float64(first(f)); step = Float64(step(f)), length = length(f))
end

function polarizations(
    f::AbstractRange{<:Real},
    params,
    g::LALWaveformGenerator{FrequencyDomain},
)
    p = bilby_parameters(params)
    offset = lal_bin_offset(f)
    f64 = lal_frequencies(f)
    df = step(f64)

    fns = lal()
    silent_errors!(fns)

    f_min, f_max = frequency_bounds(g, f64)
    f_ref = g.reference_frequency
    approx = g.code

    start_frequency = if g.pn_amplitude_order != 0
        ccall(
            fns.XLALSimInspiralfLow2fStart,
            Float64,
            (Float64, Int32, Int32),
            f_min,
            g.pn_amplitude_order,
            approx,
        )
    else
        f_min
    end

    spins = bilby_to_lalsimulation_spins(p, f_ref)

    fn = g.native_domain ? fns.XLALSimInspiralChooseFDWaveform : fns.XLALSimInspiralFD
    hp = Ref{Ptr{COMPLEX16FrequencySeries}}(C_NULL)
    hc = Ref{Ptr{COMPLEX16FrequencySeries}}(C_NULL)
    dict_copy = tidal_dict(fns, g, p)
    dict_ptr = dict_copy == C_NULL ? g.dict.ptr : dict_copy
    try
        clear_errno!(fns)
        rc = GC.@preserve g ccall(
            fn,
            Cint,
            (
                Ptr{Ptr{COMPLEX16FrequencySeries}},
                Ptr{Ptr{COMPLEX16FrequencySeries}},
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Float64,
                Ptr{Cvoid},
                Cint,
            ),
            hp,
            hc,
            p.mass_1 * MSUN_SI,
            p.mass_2 * MSUN_SI,
            spins.s1x,
            spins.s1y,
            spins.s1z,
            spins.s2x,
            spins.s2y,
            spins.s2z,
            p.luminosity_distance * 1.0e6 * PC_SI,
            spins.iota,
            p.phase,
            0.0,
            p.eccentricity,
            0.0,
            df,
            start_frequency,
            f_max,
            f_ref,
            dict_ptr,
            approx,
        )
        call_name = g.native_domain ? :XLALSimInspiralChooseFDWaveform : :XLALSimInspiralFD
        check(rc, call_name, fns)
        (hp[] == C_NULL || hc[] == C_NULL) &&
            throw(LALError(call_name, 0, "LAL returned a NULL frequency series"))

        plus = copy_masked(hp[], f64, f_min, f_max, offset)
        cross = copy_masked(hc[], f64, f_min, f_max, offset)
        if !g.native_domain
            # SimInspiralFD returns a series whose time origin is shifted; undo it as bilby does.
            # fatou-ignore discouraged-function: series stays alive until destroyed in finally
            ts = unsafe_load(hp[])
            dt = 1 / ts.deltaF + (ts.epoch.gpsSeconds + ts.epoch.gpsNanoSeconds * 1.0e-9)
            time_shift!(plus, f64, f_min, f_max, dt)
            time_shift!(cross, f64, f_min, f_max, dt)
        end
        return hcat(plus, cross)
    finally
        for h in (hp, hc)
            h[] == C_NULL ||
                ccall(
                    fns.XLALDestroyCOMPLEX16FrequencySeries,
                    Cvoid,
                    (Ptr{COMPLEX16FrequencySeries},),
                    h[],
                )
        end
        dict_copy == C_NULL || ccall(fns.XLALDestroyDict, Cvoid, (Ptr{Cvoid},), dict_copy)
    end
end

# LAL generates from DC. Only bands on that same grid can be copied directly.
function lal_bin_offset(f)
    check_frequency_grid(f; require_dc = false)
    offset = round(Int, first(f) / step(f))
    abs(first(f) - offset * step(f)) <= 4 * eps(float(first(f))) ||
        throw(ArgumentError("LAL requires a starting frequency aligned with DC"))
    return offset
end

# LAL may return fewer samples than the grid (zero-pad) or more, when padded to a
# power of two (truncate). Samples outside [f_min, f_max] are zeroed.
# fatou-ignore discouraged-function: series is LAL-owned for the duration of this copy
function copy_masked(series::Ptr{COMPLEX16FrequencySeries}, f, f_min, f_max, offset)
    series == C_NULL &&
        throw(LALError(:copy_masked, 0, "LAL returned a NULL frequency series"))
    ts = unsafe_load(series)
    ts.data == C_NULL &&
        throw(LALError(:copy_masked, 0, "LAL returned a NULL frequency sequence"))
    seq = unsafe_load(ts.data)
    out = zeros(ComplexF64, length(f))
    n = min(length(out), Int(seq.length) - offset)
    if seq.length > 0
        seq.data == C_NULL &&
            throw(LALError(:copy_masked, 0, "LAL returned a NULL frequency data buffer"))
        src = unsafe_wrap(Array, seq.data, Int(seq.length))
        for i in Base.OneTo(n)
            fi = f[i]
            if f_min <= fi <= f_max
                out[i] = src[offset + i]
            end
        end
    end
    return out
end

function time_shift!(h, f, f_min, f_max, dt)
    # Same operation order as bilby: ((2π) * dt) * f.
    @inbounds for i in eachindex(h)
        fi = f[i]
        if f_min <= fi <= f_max
            h[i] *= cis(-(((2π) * dt) * fi))
        end
    end
    return h
end

"""
    validate_parameters(f::AbstractRange{<:Real}, params::Union{NamedTuple, CBCParameters}, generator::LALWaveformGenerator) -> nothing

Check the grid and the parameter names and redundant mass parameters, as [`hphc`](@ref) does
before calling LAL (which itself rejects unphysical values with a [`LALError`](@ref)). Provided
so generic code can validate with any backend.
"""
function validate_parameters(
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, CBCParameters},
    ::LALWaveformGenerator{FrequencyDomain},
)
    lal_bin_offset(f)
    bilby_parameters(params)
    return nothing
end
