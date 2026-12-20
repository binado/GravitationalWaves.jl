function validate_td_dt(dt)
    dt64 = Float64(dt)
    isfinite(dt64) && dt64 > 0 ||
        throw(ArgumentError("dt must be finite and positive as Float64"))
    return dt64
end

function validate_parameters(
    params::Union{NamedTuple, CBCParameters},
    ::LALWaveformGenerator{TimeDomain};
    dt::Real,
)
    validate_td_dt(dt)
    p = bilby_parameters(params)
    isfinite(p.mass_1) && p.mass_1 > 0 && isfinite(p.mass_2) && p.mass_2 > 0 ||
        throw(ArgumentError("component masses must be finite and positive"))
    return nothing
end

function polarizations(
    ::AbstractVector{<:Real},
    params,
    ::LALWaveformGenerator{TimeDomain};
    kwargs...,
)
    throw(ArgumentError(
        "LALWaveforms time-domain generators evaluate on LAL's own time span; call hphc(params, generator; dt)",
    ))
end

function hphc(
    params::Union{NamedTuple, CBCParameters},
    g::LALWaveformGenerator{TimeDomain};
    dt::Real,
)
    dt64 = validate_td_dt(dt)
    p = bilby_parameters(params)
    fns = lal()
    silent_errors!(fns)
    start_frequency = if g.pn_amplitude_order != 0
        ccall(
            fns.XLALSimInspiralfLow2fStart,
            Float64,
            (Float64, Int32, Int32),
            g.minimum_frequency,
            g.pn_amplitude_order,
            g.code,
        )
    else
        g.minimum_frequency
    end
    spins = bilby_to_lalsimulation_spins(p, g.reference_frequency)
    fn = g.native_domain ? fns.XLALSimInspiralChooseTDWaveform : fns.XLALSimInspiralTD
    hp = Ref{Ptr{REAL8TimeSeries}}(C_NULL)
    hc = Ref{Ptr{REAL8TimeSeries}}(C_NULL)
    dict_copy = tidal_dict(fns, g, p)
    dict_ptr = dict_copy == C_NULL ? g.dict.ptr : dict_copy
    try
        clear_errno!(fns)
        rc = GC.@preserve g ccall(
            fn,
            Cint,
            (
                Ptr{Ptr{REAL8TimeSeries}},
                Ptr{Ptr{REAL8TimeSeries}},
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
            dt64,
            start_frequency,
            g.reference_frequency,
            dict_ptr,
            g.code,
        )
        call_name = g.native_domain ? :XLALSimInspiralChooseTDWaveform : :XLALSimInspiralTD
        check(rc, call_name, fns)
        (hp[] == C_NULL || hc[] == C_NULL) &&
            throw(LALError(call_name, 0, "LAL returned a NULL time series"))
        return copy_td_series(hp[], hc[])
    finally
        for h in (hp, hc)
            h[] == C_NULL ||
                ccall(fns.XLALDestroyREAL8TimeSeries, Cvoid, (Ptr{REAL8TimeSeries},), h[])
        end
        dict_copy == C_NULL || ccall(fns.XLALDestroyDict, Cvoid, (Ptr{Cvoid},), dict_copy)
    end
end

# fatou-ignore discouraged-function: both series remain LAL-owned until copying completes
function copy_td_series(hp::Ptr{REAL8TimeSeries}, hc::Ptr{REAL8TimeSeries})
    (hp == C_NULL || hc == C_NULL) &&
        throw(LALError(:copy_td_series, 0, "LAL returned a NULL time series"))
    plus = unsafe_load(hp)
    cross = unsafe_load(hc)
    (plus.data == C_NULL || cross.data == C_NULL) &&
        throw(LALError(:copy_td_series, 0, "LAL returned a NULL time sequence"))
    pseq = unsafe_load(plus.data)
    cseq = unsafe_load(cross.data)
    n = Int(pseq.length)
    n == Int(cseq.length) || error("LAL returned unequal polarization lengths")
    data = if n == 0
        Matrix{Float64}(undef, 0, 2)
    else
        (pseq.data == C_NULL || cseq.data == C_NULL) &&
            throw(LALError(:copy_td_series, 0, "LAL returned a NULL time data buffer"))
        hcat(copy(unsafe_wrap(Array, pseq.data, n)), copy(unsafe_wrap(Array, cseq.data, n)))
    end
    epoch = plus.epoch.gpsSeconds + plus.epoch.gpsNanoSeconds * 1.0e-9
    return TimeSeries(
        data;
        start_time = epoch,
        sampling_interval = plus.deltaT,
        channels = (:plus, :cross),
    )
end
