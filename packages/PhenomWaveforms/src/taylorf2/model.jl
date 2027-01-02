# TaylorF2: stationary-phase post-Newtonian inspiral for aligned spins.
#
# The phase and the amplitude come from the energy, the flux and the amplitude of the (2,2) mode through
# gen/generate.jl. The rest is a port of
# `XLALSimInspiralTaylorF2Core` / `XLALSimInspiralTaylorF2` (LALSimInspiralTaylorF2.c) from
# LALSimulation (lalsuite 7.26), GPL-2.0-or-later, without tides.

# Coefficients of the SPA phase Ψ = v⁻⁵ Σₖ (aₖ + bₖ log v + cₖ log²v) vᵏ in v = (π M f)^(1/3), without
# time and phase shifts. A term v⁵ is a phase and a term v⁸ a time shift, so neither appears.
function taylorf2_phase_series(source, phase_order, spin_order)
    (; ν, δ, S, Σ) = source
    s = pn_series(
        (taylorf2_phase_terms(ν), taylorf2_phase_spin_terms(ν, δ, S, Σ)),
        (taylorf2_phase_log_terms(ν), taylorf2_phase_spin_log_terms(ν, δ, S, Σ)),
        taylorf2_phase_log2_term(ν),
        phase_order,
        spin_order,
    )
    scale = 3 / (128 * ν)
    return (; a = s.a .* scale, b = s.b .* scale, c = s.c * scale)
end

taylorf2_phase(v, s) = pn_sum(v, s) / v^5

# The amplitude ∝ x |H₂₂| / √(dx/dt) of the (2,2) mode in the SPA, relative to its leading order v^(-7/2),
# as the series Σₖ (aₖ + bₖ log v) vᵏ.
function taylorf2_amplitude_series((; ν, δ, S, Σ), order, spin_order)
    return (;
        a = pn_truncate(
            taylorf2_amplitude_terms(ν),
            taylorf2_amplitude_spin_terms(ν, δ, S, Σ),
            order,
            spin_order,
        ),
        b = taylorf2_amplitude_log_terms(ν) .* (PN_ORDERS .<= order),
    )
end

taylorf2_relative_amplitude(v, (; a, b)) = evalpoly(v, a) + log(v) * evalpoly(v, b)

# LAL starts at a lower frequency when the amplitude has corrections, for the sake of higher harmonics.
# There are none here.
start_frequency(::TaylorF2, f_min) = f_min

# --- driver ------------------------------------------------------------------------------

# LAL stores the coalescence time shift -1/delta_f in a `LIGOTimeGPS`, whole seconds plus
# nanoseconds rounded to the nearest integer, and builds the phase shift from that.
function gps_time_shift(delta_f)
    t = -1 / Float64(delta_f)
    ns = round(Int64, rem(t, 1.0) * 1.0e9)
    total = Int64(trunc(t)) * 1_000_000_000 + ns
    seconds = fld(total, 1_000_000_000)
    nanoseconds = mod(total, 1_000_000_000)
    return 2 * Float64(π) * (seconds + 1.0e-9 * nanoseconds)
end

struct TaylorF2Kernel{P, A, T}
    pi_m::T
    pn::P
    correction::A
    amp0::T
    shft::Float64
    phase::T
    ref_phasing::T
    cutoff::T
end

(k::TaylorF2Kernel)(f, i) = k(f[i])
(k::TaylorF2Kernel)(frequency) = taylorf2_amplitude_phase(frequency, k)

# Scalar evaluation at a positive frequency in Hz, using coefficients prepared once per
# waveform; the caller handles the lower bounds and explicit `fmax`.
function taylorf2_amplitude_phase(frequency, k::TaylorF2Kernel)
    frequency <= k.cutoff || return (zero(k.amp0), zero(k.amp0))
    return taylorf2_sample(frequency, k)
end

function taylorf2_sample(frequency, k::TaylorF2Kernel)
    v = cbrt(k.pi_m * frequency)
    phasing = taylorf2_phase(v, k.pn)
    amp = k.amp0 * taylorf2_relative_amplitude(v, k.correction) / (v^3 * sqrt(v))
    x = (phasing + ((k.shft * frequency - 2.0 * k.phase) - k.ref_phasing)) - PI_4
    return canonical_amplitude_phase(amp, -x)
end

# Schwarzschild ISCO frequency `1 / (6^(3/2) π M)`, matching LAL's `XLALSimInspiralTaylorF2`
# default (`fEnd = 0`).
taylorf2_isco(pi_m) = inv(6.0 * sqrt(6.0) * pi_m)

# Grid-independent coefficients of TaylorF2 (`XLALSimInspiralTaylorF2`), with its inclusive
# Schwarzschild ISCO cutoff when `g.cutoff === :isco` (`Inf` when `g.cutoff === nothing`).
function prepare_model(p, g::TaylorF2)
    m1 = p.mass_1
    m2 = p.mass_2
    r = p.luminosity_distance * 1.0e6 * PC_SI
    f_ref = g.fref

    m = m1 + m2
    m_sec = m * MTSUN_SI
    eta = m1 * m2 / (m * m)
    pi_m = Float64(π) * m_sec

    source = pn_variables(m1, m2, p.chi_1, p.chi_2)
    phase_order, spin_order = pn_orders(g)
    pn = taylorf2_phase_series(source, phase_order, spin_order)
    correction = taylorf2_amplitude_series(source, pn_amplitude_order(g), spin_order)
    amp0 = -4.0 *
        m1 *
        m2 /
        r *
        MRSUN_SI *
        MTSUN_SI *
        sqrt(Float64(π) / 12.0) *
        sqrt(5 / (32 * eta))
    ref_phasing = if f_ref != 0
        v_ref = cbrt(pi_m * f_ref)
        taylorf2_phase(v_ref, pn)
    else
        zero(amp0)
    end
    f_cut = g.cutoff === :isco ? taylorf2_isco(pi_m) : oftype(pi_m, Inf)
    return (; pi_m, pn, correction, amp0, ref_phasing, f_cut)
end

# Grids may start above zero; the kernel never evaluates the model at `f = 0`. The coalescence
# time shift is the only part that depends on the grid.
function build_kernel(f::AbstractRange{<:Real}, p, ::TaylorF2, f_max)
    (; pi_m, pn, correction, amp0, ref_phasing, f_cut) = p.model
    shft = gps_time_shift(step(f))
    return TaylorF2Kernel(
        pi_m,
        pn,
        correction,
        amp0,
        shft,
        p.values.phase,
        ref_phasing,
        f_cut,
    )
end
