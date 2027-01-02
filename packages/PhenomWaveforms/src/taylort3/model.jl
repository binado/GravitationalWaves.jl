# TaylorT3: post-Newtonian inspiral for aligned spins, explicit in time.
#
# Blanchet, Faye, Henry, Larrouturou & Trestini, PRL 131, 121402 (2023), arXiv:2304.11185, give
# x(τ) without spins to 4.5PN order in Eq. (6), for
#
#     τ = ν (t₀ - t) / (5M),    x = (π M f)^(2/3),
#
# and ψ(x), half the phase of the (2,2) mode, in Eq. (8). TaylorT3 needs ψ as a series in time
# instead. In θ = τ^(-1/8), x^(3/2) = M dψ/dt gives
#
#     M dψ/dt = θ³/8 G(θ),    dψ/dθ = (5/ν) θ⁻⁶ G(θ),    G = Σₖ (aₖ + bₖ log θ + cₖ log²θ) θᵏ,
#
# with G the expansion of (4x/θ²)^(3/2) to θ⁹. Its coefficients are generated in pn_coefficients.jl,
# and the phase integrates it term by term. Frequency and phase are therefore exactly consistent at
# every order. The origin t₀ is the paper's, which has no term θ⁸ without a logarithm in x(τ).

# Coefficients `a`, `b` and the only nonzero `c`, at θ⁸.
function taylort3_frequency_coefficients(source, phase_order, spin_order)
    (; ν, δ, S, Σ) = source
    return pn_series(
        (taylort3_frequency_terms(ν), taylort3_frequency_spin_terms(ν, δ, S, Σ)),
        (taylort3_frequency_log_terms(ν), taylort3_frequency_spin_log_terms(ν, δ, S, Σ)),
        taylort3_frequency_log2_term(ν),
        phase_order,
        spin_order,
    )
end

# ψ = 5/ν (Σₖ (Aₖ + Bₖ log θ) θᵏ⁻⁵ + C θ³ log²θ), by parts from the coefficients above. The term of
# order 5 integrates to a logarithm and has no constant here.
function taylort3_phase_coefficients((; a, b, c))
    q = PN_ORDERS .- 5
    c8 = (PN_ORDERS .== 8) .* c
    return (;
        a = taylort3_phase_constant.(q, a, b, c8),
        b = taylort3_phase_log.(q, a, b, c8),
        c = c / 3,
    )
end

taylort3_phase_constant(q, a, b, c) = q == 0 ? zero(a) : a / q - b / q^2 + 2c / q^3
taylort3_phase_log(q, a, b, c) = q == 0 ? a : b / q - 2c / q^2

# Coefficients of one binary, for dimensionless times t / M before the coalescence at 0.
function taylort3_series(source, phase_order, spin_order)
    frequency = taylort3_frequency_coefficients(source, phase_order, spin_order)
    return (; source.ν, frequency, phase = taylort3_phase_coefficients(frequency))
end

taylort3_theta(t, ν) = inv(sqrt(sqrt(sqrt(-ν * t / 5))))
taylort3_time(θ, ν) = -5 / (ν * θ^8)

# G, the frequency relative to its leading order.
taylort3_relative_frequency(θ, s) = pn_sum(θ, s.frequency)

# Orbital angular frequency M dψ/dt.
taylort3_frequency(θ, s) = θ^3 / 8 * taylort3_relative_frequency(θ, s)

# Derivative of `taylort3_frequency` with respect to θ.
function taylort3_slope(θ, s)
    (; a, b, c) = s.frequency
    l = log(θ)
    k = PN_ORDERS .+ 3
    return θ^2 /
        8 *
        (evalpoly(θ, k .* a .+ b) + l * (evalpoly(θ, k .* b) + (2 + 11 * l) * c * θ^8))
end

# Orbital phase ψ, up to a constant.
taylort3_phase(θ, s) = 5 / (s.ν * θ^5) * pn_sum(θ, s.phase)

const ISCO_ORBITAL_FREQUENCY = 1 / (6 * sqrt(6.0))

taylort3_valid(θ, s) = (taylort3_slope(θ, s) > 0) &
    (taylort3_frequency(θ, s) < ISCO_ORBITAL_FREQUENCY)

# End of the valid span: the frequency rises from θ = 0 up to here. Both conditions may hold again
# beyond it, so search from below.
function taylort3_limit(s)
    step = 1 / 64
    θ = step
    while θ < 2 && taylort3_valid(θ + step, s)
        θ += step
    end
    lo, hi = θ, θ + step
    for _ in 1:46
        mid = (lo + hi) / 2
        if taylort3_valid(mid, s)
            lo = mid
        else
            hi = mid
        end
    end
    return lo
end

# θ at a frequency below the limit. The Newton step after the bisection carries the derivatives with
# respect to the source, which the bisection does not see.
function taylort3_theta_at_frequency(target, limit, s)
    lo, hi = zero(limit), limit
    for _ in 1:46
        mid = (lo + hi) / 2
        if taylort3_frequency(mid, s) < target
            lo = mid
        else
            hi = mid
        end
    end
    θ = (lo + hi) / 2
    return θ + (target - taylort3_frequency(θ, s)) / taylort3_slope(θ, s)
end

"""
    waveform_parameters(generator::TaylorT3, params)

Check `params` and compute every value that does not depend on the time grid. `params` is a
`NamedTuple` with bilby's names and units, or a `CBCParameters`.

Throws `ArgumentError` for misaligned spins, tides or eccentricity, and when the generator's minimum
or reference frequency is not below the validity limit of the model for this binary.
"""
function waveform_parameters(g::TaylorT3, params::NamedTuple)
    return waveform_parameters(g, CBCParameters(Bilby(), params))
end

function waveform_parameters(g::TaylorT3, source::CBCParameters)
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    spins = AlignedSpins(source.spins)

    m1, m2 = source.mass_1, source.mass_2
    mass = m1 + m2
    seconds = mass * MTSUN_SI
    variables = pn_variables(m1, m2, spins.chi_1, spins.chi_2)
    phase_order, spin_order = pn_orders(g)
    s = taylort3_series(variables, phase_order, spin_order)
    amplitude_order = g.pn_amplitude_order == -1 ?
        MAX_TAYLORT3_AMPLITUDE_ORDER :
        g.pn_amplitude_order
    ν = s.ν
    limit = taylort3_limit(s)
    # Orbital angular frequency in units of the total mass, per Hz of the (2,2) mode.
    unit = Float64(π) * seconds
    top = taylort3_frequency(limit, s)
    require(unit * g.fmin < top, _above_limit, "minimum", g.fmin, top / unit)
    require(unit * g.fref < top, _above_limit, "reference", g.fref, top / unit)

    start = taylort3_theta_at_frequency(unit * g.fmin, limit, s)
    ref = taylort3_theta_at_frequency(unit * g.fref, limit, s)
    stop = if isnothing(g.fmax) || unit * g.fmax >= top
        limit
    else
        taylort3_theta_at_frequency(unit * g.fmax, limit, s)
    end
    distance = source.luminosity_distance * 1.0e6 * PC_SI
    return (;
        series = s,
        relative_amplitude = taylort3_amplitude_series(
            variables,
            amplitude_order,
            spin_order,
        ),
        seconds,
        amplitude = 2ν * sqrt(16 * Float64(π) / 5) * mass * MRSUN_SI / distance,
        start = taylort3_time(start, ν) * seconds,
        stop = taylort3_time(stop, ν) * seconds,
        offset = taylort3_phase(ref, s),
    )
end

function _above_limit(name, value, limit)
    return ArgumentError(
        "$name frequency $value Hz must be below the validity limit of TaylorT3, $limit Hz",
    )
end

function spherical_modes(t::AbstractVector{<:Real}, params, g::TaylorT3)
    return taylort3_modes(t, waveform_parameters(g, params))
end

function spherical_modes(params, g::TaylorT3; dt)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    p = waveform_parameters(g, params)
    n = floor(Int, (p.stop - p.start) / dt) + 1
    return taylort3_modes(range(p.start; step = dt, length = n), p)
end

function taylort3_modes(times, p)
    h = taylort3_mode.(times, Ref(p))
    return (; t = times, mode_indices = ((2, 2), (2, -2)), modes = hcat(h, conj.(h)))
end

# The (2,2) mode at `time` in seconds.
function taylort3_mode(time, p)
    z = zero(p.amplitude) * zero(p.offset) * zero(time)
    p.start <= time <= p.stop || return complex(z)
    s = p.series
    θ = taylort3_theta(time / p.seconds, s.ν)
    v = θ / 2 * cbrt(taylort3_relative_frequency(θ, s))
    return p.amplitude *
        v^2 *
        taylort3_relative_amplitude(v, p.relative_amplitude) *
        cis(-2 * (taylort3_phase(θ, s) - p.offset))
end
