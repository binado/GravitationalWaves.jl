# Owning wrapper for a `LALDict*`. The finalizer frees it once no generator
# refers to it any more.
mutable struct LALDictHandle
    ptr::Ptr{Cvoid}
    function LALDictHandle(ptr::Ptr{Cvoid})
        h = new(ptr)
        finalizer(h) do h
            if h.ptr != C_NULL
                ccall(lal().XLALDestroyDict, Cvoid, (Ptr{Cvoid},), h.ptr)
                h.ptr = C_NULL
            end
        end
        return h
    end
end

"""
    LALWaveformGenerator(approximant; kwargs...)
    LALWaveformGenerator(; approximant, kwargs...)
    LALWaveformGenerator{D}(approximant; kwargs...) where {D <: AbstractDomain}
    LALWaveformGenerator{D}(; approximant, kwargs...) where {D <: AbstractDomain}

Everything about a waveform call that does not vary between parameter draws: the LAL
approximant, domain (`FrequencyDomain` or `TimeDomain`), frequency bounds and the LAL
waveform dictionary (post-Newtonian orders, mode array, and optional raw `lal_dict`
overrides). Build it once and reuse it; it is immutable and its dictionary is only read
after construction (nonzero per-call tidal parameters duplicate the dictionary for that
call). `approximant` is any name LAL knows (a `Symbol` also works); unknown names throw
[`LALError`](@ref).

The 1-argument constructor selects LAL's native domain (`FrequencyDomain` preferred when
both are implemented, else `TimeDomain`) and throws `ArgumentError` if neither is
supported. The explicit `{D}` constructor allows calling `XLALSimInspiralFD` for a
TD-native approximant or `XLALSimInspiralTD` for an FD-native approximant, and throws
`ArgumentError` for unsupported domains.

Defaults are those of bilby's `lal_binary_black_hole`.

# Keywords
- `fref = 50.0`, `fmin = 20.0` (Hz)
- `fmax = nothing`: positive upper frequency bound (Hz), or `nothing` for the last
  frequency of the grid (rejected with `ArgumentError` for `TimeDomain` generators)
- `cutoff = nothing`: pass `:default` to send `f_max = 0` to
  `XLALSimInspiralChooseFDWaveform` so LAL applies the approximant's intrinsic ending
  frequency (such as Schwarzschild ISCO or tidal contact frequency for `TaylorF2`), while
  still masking to `fmin ≤ f ≤ fmax`. Only supported for native `FrequencyDomain`
  approximants.
- `pn_spin_order = -1`, `pn_tidal_order = -1`, `pn_phase_order = -1`,
  `pn_amplitude_order = 0`
- `mode_array = nothing`: vector of `(l, m)` tuples restricting the modes used
- `lal_dict = nothing`: optional `AbstractDict`, `NamedTuple`, or iterable of `Pair`s
  inserted after the standard defaults (`String`/`Symbol` keys; `AbstractFloat`, non-`Bool`
  `Int32`-representable `Integer`, or `AbstractString` values)
"""
struct LALWaveformGenerator{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
    name::String
    code::Cint
    native_domain::Bool
    spin_support::Symbol
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    cutoff::Union{Nothing, Symbol}
    pn_amplitude_order::Int
    dict::LALDictHandle
end

function approximant_code(fns, name)
    clear_errno!(fns)
    code = ccall(fns.XLALSimInspiralGetApproximantFromString, Cint, (Cstring,), name)
    check(code < 0 ? -1 : 0, :XLALSimInspiralGetApproximantFromString, fns)
    return code
end

function LALWaveformGenerator(approximant::Union{Symbol, AbstractString}; kwargs...)
    fns = lal()
    silent_errors!(fns)
    name = String(approximant)
    code = approximant_code(fns, name)
    if ccall(fns.XLALSimInspiralImplementedFDApproximants, Cint, (Cint,), code) != 0
        return LALWaveformGenerator{FrequencyDomain}(name; kwargs...)
    elseif ccall(fns.XLALSimInspiralImplementedTDApproximants, Cint, (Cint,), code) != 0
        return LALWaveformGenerator{TimeDomain}(name; kwargs...)
    end
    throw(ArgumentError(
        "approximant \"$name\" is neither an FD nor a TD LALSimulation approximant",
    ))
end

function LALWaveformGenerator{D}(
    approximant::Union{Symbol, AbstractString};
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    cutoff::Union{Nothing, Symbol} = nothing,
    pn_spin_order::Integer = -1,
    pn_tidal_order::Integer = -1,
    pn_phase_order::Integer = -1,
    pn_amplitude_order::Integer = 0,
    mode_array = nothing,
    lal_dict = nothing,
) where {D <: AbstractDomain}
    D in (FrequencyDomain, TimeDomain) || throw(ArgumentError("unsupported domain $D"))
    D === TimeDomain &&
        fmax !== nothing &&
        throw(ArgumentError("fmax is not supported for time-domain LALWaveformGenerator"))
    D === TimeDomain &&
        cutoff !== nothing &&
        throw(ArgumentError("cutoff is not supported for time-domain LALWaveformGenerator"))
    (cutoff === nothing || cutoff === :default) ||
        throw(ArgumentError("invalid cutoff $(repr(cutoff)): expected :default or nothing"))
    if fmax !== nothing
        fmax_val = Float64(fmax)
        isfinite(fmax_val) && fmax_val > 0 || throw(
            ArgumentError(
                "fmax must be finite and positive; " *
                "pass cutoff = :default to use LAL's f_max = 0 cutoff",
            ),
        )
    end
    fns = lal()
    silent_errors!(fns)
    name = String(approximant)

    code = approximant_code(fns, name)
    fn = D === FrequencyDomain ?
        fns.XLALSimInspiralImplementedFDApproximants :
        fns.XLALSimInspiralImplementedTDApproximants
    native = ccall(fn, Cint, (Cint,), code) != 0
    cutoff === :default &&
        !native &&
        throw(
            ArgumentError(
                "cutoff = :default is only supported for " *
                "native frequency-domain LAL approximants",
            ),
        )
    spin = ccall(fns.XLALSimInspiralGetSpinSupportFromApproximant, Cint, (Cint,), code)

    dict = new_dict(
        fns;
        pn_spin_order,
        pn_tidal_order,
        pn_phase_order,
        pn_amplitude_order,
        mode_array,
        lal_dict,
    )
    clear_errno!(fns)
    amplitude_order = GC.@preserve dict ccall(
        fns.XLALDictLookupINT4Value,
        Int32,
        (Ptr{Cvoid}, Cstring),
        dict.ptr,
        "ampO",
    )
    check(0, :XLALDictLookupINT4Value, fns)
    return LALWaveformGenerator{D}(
        name,
        code,
        native,
        spin_support_symbol(spin),
        fref,
        fmin,
        fmax === nothing ? nothing : Float64(fmax),
        cutoff,
        amplitude_order,
        dict,
    )
end

LALWaveformGenerator(; approximant, kwargs...) = LALWaveformGenerator(
    approximant;
    kwargs...,
)
LALWaveformGenerator{D}(; approximant, kwargs...) where {D <:
    AbstractDomain} = LALWaveformGenerator{D}(approximant; kwargs...)

# `SimInspiralSpinSupport` in LALSimInspiral.h: SPINLESS, SINGLESPIN, ALIGNEDSPIN,
# PRECESSINGSPIN, CASEBYCASE_SPINSUPPORT. Single-spin and case-by-case models are not
# restricted to aligned spins, so they count as precessing.
function spin_support_symbol(code::Integer)
    return code == 0 ? :none : code == 2 ? :aligned : :precessing
end

approximant(g::LALWaveformGenerator) = g.name
fref(g::LALWaveformGenerator) = g.fref
fmin(g::LALWaveformGenerator) = g.fmin
fmax(g::LALWaveformGenerator) = g.fmax
spin_support(g::LALWaveformGenerator) = g.spin_support
isdifferentiable(::LALWaveformGenerator) = false
supports_tides(::LALWaveformGenerator) = true

# Mirrors bilby's `set_waveform_dictionary` for the options we support: the four PN
# orders, zero tidal deformabilities, and an optional mode array.
function new_dict(
    fns::LALFunctions;
    pn_spin_order,
    pn_tidal_order,
    pn_phase_order,
    pn_amplitude_order,
    mode_array,
    lal_dict,
)
    ptr = ccall(fns.XLALCreateDict, Ptr{Cvoid}, ())
    ptr == C_NULL && throw(LALError(:XLALCreateDict, 0, "could not allocate LALDict"))
    handle = LALDictHandle(ptr)
    # Keep `handle` alive while mutating `ptr` so its finalizer cannot free it early.
    GC.@preserve handle begin
        for (sym, value) in (
                (fns.XLALSimInspiralWaveformParamsInsertPNSpinOrder, pn_spin_order),
                (fns.XLALSimInspiralWaveformParamsInsertPNTidalOrder, pn_tidal_order),
                (fns.XLALSimInspiralWaveformParamsInsertPNPhaseOrder, pn_phase_order),
                (
                    fns.XLALSimInspiralWaveformParamsInsertPNAmplitudeOrder,
                    pn_amplitude_order,
                ),
            )
            clear_errno!(fns)
            rc = ccall(sym, Cint, (Ptr{Cvoid}, Int32), ptr, value)
            check(rc, :XLALSimInspiralWaveformParamsInsertPNOrder, fns)
        end
        for sym in (
                fns.XLALSimInspiralWaveformParamsInsertTidalLambda1,
                fns.XLALSimInspiralWaveformParamsInsertTidalLambda2,
            )
            clear_errno!(fns)
            rc = ccall(sym, Cint, (Ptr{Cvoid}, Float64), ptr, 0.0)
            check(rc, :XLALSimInspiralWaveformParamsInsertTidalLambda, fns)
        end

        if mode_array !== nothing
            modes = ccall(fns.XLALSimInspiralCreateModeArray, Ptr{Cvoid}, ())
            modes == C_NULL &&
                throw(LALError(:XLALSimInspiralCreateModeArray, 0, "allocation failed"))
            try
                for (l, m) in mode_array
                    clear_errno!(fns)
                    r = ccall(
                        fns.XLALSimInspiralModeArrayActivateMode,
                        Ptr{Cvoid},
                        (Ptr{Cvoid}, Cuint, Cint),
                        modes,
                        l,
                        m,
                    )
                    check(r == C_NULL ? -1 : 0, :XLALSimInspiralModeArrayActivateMode, fns)
                end
                clear_errno!(fns)
                rc = ccall(
                    fns.XLALSimInspiralWaveformParamsInsertModeArray,
                    Cint,
                    (Ptr{Cvoid}, Ptr{Cvoid}),
                    ptr,
                    modes,
                )
                check(rc, :XLALSimInspiralWaveformParamsInsertModeArray, fns)
            finally
                # The dictionary stores its own copy of the value.
                ccall(fns.XLALDestroyValue, Cvoid, (Ptr{Cvoid},), modes)
            end
        end
        if lal_dict !== nothing
            entries = lal_dict isa NamedTuple ? pairs(lal_dict) : lal_dict
            for entry in entries
                entry isa Pair || throw(ArgumentError("lal_dict entries must be pairs"))
                key, value = entry
                key isa Union{Symbol, AbstractString} ||
                    throw(ArgumentError("invalid lal_dict key"))
                insert_dict!(fns, ptr, String(key), value)
            end
        end
    end
    return handle
end

function insert_dict!(fns, ptr, key, value)
    clear_errno!(fns)
    if value isa AbstractFloat
        rc = ccall(
            fns.XLALDictInsertREAL8Value,
            Cint,
            (Ptr{Cvoid}, Cstring, Float64),
            ptr,
            key,
            value,
        )
        name = :XLALDictInsertREAL8Value
    elseif value isa Integer && !(value isa Bool)
        typemin(Int32) <= value <= typemax(Int32) ||
            throw(ArgumentError("lal_dict integer out of Int32 range"))
        rc = ccall(
            fns.XLALDictInsertINT4Value,
            Cint,
            (Ptr{Cvoid}, Cstring, Int32),
            ptr,
            key,
            value,
        )
        name = :XLALDictInsertINT4Value
    elseif value isa AbstractString
        rc = ccall(
            fns.XLALDictInsertStringValue,
            Cint,
            (Ptr{Cvoid}, Cstring, Cstring),
            ptr,
            key,
            value,
        )
        name = :XLALDictInsertStringValue
    else
        throw(ArgumentError("unsupported lal_dict value"))
    end
    check(rc, name, fns)
    return nothing
end

function tidal_dict(fns, g, p)
    iszero(p.lambda_1) && iszero(p.lambda_2) && return C_NULL
    clear_errno!(fns)
    ptr = GC.@preserve g ccall(fns.XLALDictDuplicate, Ptr{Cvoid}, (Ptr{Cvoid},), g.dict.ptr)
    check(ptr == C_NULL ? -1 : 0, :XLALDictDuplicate, fns)
    try
        for (fn, value, name) in (
                (
                    fns.XLALSimInspiralWaveformParamsInsertTidalLambda1,
                    p.lambda_1,
                    :XLALSimInspiralWaveformParamsInsertTidalLambda1,
                ),
                (
                    fns.XLALSimInspiralWaveformParamsInsertTidalLambda2,
                    p.lambda_2,
                    :XLALSimInspiralWaveformParamsInsertTidalLambda2,
                ),
            )
            clear_errno!(fns)
            rc = ccall(fn, Cint, (Ptr{Cvoid}, Float64), ptr, value)
            check(rc, name, fns)
        end
        return ptr
    catch
        ccall(fns.XLALDestroyDict, Cvoid, (Ptr{Cvoid},), ptr)
        rethrow()
    end
end
