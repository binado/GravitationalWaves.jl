"""
    SEOBNRv5HM(; fmin = 20.0, fref = fmin, reltol = 1e-10, abstol = 1e-11)

Aligned-spin, quasi-circular effective-one-body waveform of binary black holes. All multipoles up to
ℓ = 8 enter the energy flux, but only the (2, ±2) modes are returned.

`fmin` is the (2,2) frequency in Hz where the waveform starts, and `fref` the one where the orbital
phase is defined. Binaries that would start inside `r = 10 M` start there instead, at a lower
frequency. `reltol` and `abstol` are the tolerances of the orbital evolution. The defaults are tighter than the
waveform needs, for the sake of its derivatives.

Evaluate it with `hphc(t, params, g)` at increasing times `t` in seconds from the amplitude peak, or
with `hphc(params, g; dt)` over the whole waveform. The orbit is integrated once by
`waveform_parameters`, so prepare the parameters to evaluate one binary on several grids. Wrap the
generator in `FourierTransformed` for frequency-domain polarizations.
"""
struct SEOBNRv5HM <: HigherModesWaveformGenerator{TimeDomain}
    fmin::Float64
    fref::Float64
    reltol::Float64
    abstol::Float64

    function SEOBNRv5HM(; fmin = 20.0, fref = fmin, reltol = 1.0e-10, abstol = 1.0e-11)
        0 < fmin <= fref || throw(ArgumentError("expected 0 < fmin ≤ fref"))
        reltol > 0 && abstol > 0 || throw(ArgumentError("tolerances must be positive"))
        return new(fmin, fref, reltol, abstol)
    end
end

approximant(::SEOBNRv5HM) = "SEOBNRv5HM"
fmin(g::SEOBNRv5HM) = g.fmin
fmax(::SEOBNRv5HM) = nothing
fref(g::SEOBNRv5HM) = g.fref
spin_support(::SEOBNRv5HM) = :aligned
isdifferentiable(::SEOBNRv5HM) = true
mode_angles(p, ::SEOBNRv5HM) = (p.theta_jn, π / 2 - p.phase)

"""
    mode_table(m1, m2, chi1, chi2, g) -> (t, y)

The (2,2) mode of a binary in units of its total mass, as plain arrays. `t` holds the times of the
solver steps, each divided into `REFINEMENT` intervals. `y` holds the log amplitude and the phase
there, the attachment time and the fields of the [`Ringdown`](@ref).

Automatic differentiation goes through [`mode_table_jacobian`](@ref), so everything that needs the
orbital evolution belongs here.
"""
function mode_table(m1::Real, m2::Real, chi1::Real, chi2::Real, g::SEOBNRv5HM)
    return mode_table(promote(float(m1), float(m2), float(chi1), float(chi2)), g)
end

mode_table(x::NTuple{4, AbstractFloat}, g::SEOBNRv5HM) = integrate_modes(x, g)

function mode_table(x::NTuple{4, D}, g::SEOBNRv5HM) where {Tag, V <: AbstractFloat, D <:
    ForwardDiff.Dual{Tag, V}}
    t, y, jacobian = mode_table_jacobian(ForwardDiff.value.(x), g)
    dx = ForwardDiff.partials.(x)
    return t, [D(v, sum(row .* dx)) for (v, row) in zip(y, eachrow(jacobian))]
end

"""
    mode_table_jacobian(x, g) -> (t, y, jacobian)

[`mode_table`](@ref) at `x = (m1, m2, chi1, chi2)` with the derivatives of `y`. The evolution depends
on these four numbers only, so one forward pass serves every AD backend, and the solver is compiled
for a single dual type whatever the number of differentiated parameters. Only first derivatives are
available: the roots inside the evolution carry no higher ones.
"""
function mode_table_jacobian(x::NTuple{4, V}, g::SEOBNRv5HM) where {V <: AbstractFloat}
    t, y = integrate_modes(seed(PARAMETERS, SVector(x)), g)
    return t, ForwardDiff.value.(y), [partial(PARAMETERS, v, j) for v in y, j in 1:4]
end

function integrate_modes((m1, m2, chi1, chi2)::NTuple{4, T}, g) where {T <: Real}
    e = evolve(m1, m2, chi1, chi2, g)
    nqc = nonquasicircular_corrections(e)
    t = refine(vcat(e.solution.t[begin:(end - 1)], primal(e.t_end)), REFINEMENT)
    h = [corrected_mode(e, nqc, s) for s in t]
    # The phase in the corotating frame is slow, so its increments never wrap.
    orbital = [e.solution(s)[2] for s in t]
    corotating = h .* cis.(2 .* orbital)
    increments = angle.(corotating[(begin + 1):end] .* conj.(corotating[begin:(end - 1)]))
    phases = angle(first(corotating)) .+ cumsum(vcat(zero(eltype(increments)), increments))
    # Whole turns do not matter, so the ringdown takes its phase from the mode itself.
    ringdown = Ringdown(e.H, angle(corrected_mode(e, nqc, e.t_attach)))
    y = vcat(
        log.(abs.(h)),
        phases .- 2 .* orbital,
        e.t_attach,
        [getfield(ringdown, i) for i in 1:fieldcount(Ringdown)],
    )
    # The type of the solution is not inferred.
    return t::Vector{Float64}, y::Vector{T}
end

const REFINEMENT = 4
refine(t, n) = vcat(
    [
        t[i] + (t[i + 1] - t[i]) * j / n
        for j in 0:(n - 1), i in eachindex(t)[begin:(end - 1)]
    ][:],
    last(t),
)

# Everything an evaluation takes from the source. Times are in seconds and `scale` includes the sign
# between upstream's modes and the LAL convention.
struct PreparedParameters{T <: Real, A, P, R <: Ringdown}
    generator::SEOBNRv5HM
    theta_jn::T
    phase::T
    seconds::T
    scale::T
    t_attach::T
    log_amplitude::A
    mode_phase::P
    ringdown::R
end

"""
    waveform_parameters(generator::SEOBNRv5HM, params)

Check `params` and integrate the orbit. `params` is a `NamedTuple` with bilby's names and units, from
which `GWSourceParameters.source_parameters` selects the source keys, or a `CBCParameters`.

Throws `ArgumentError` for in-plane spins, nonzero tides or eccentricity, mass ratios above 100, and a
reference frequency above the frequency at merger. A prepared value is returned unchanged by the
generator that made it and is an `ArgumentError` for any other.
"""
function waveform_parameters(g::SEOBNRv5HM, params::NamedTuple)
    return waveform_parameters(g, source_parameters(params))
end

function waveform_parameters(g::SEOBNRv5HM, p::PreparedParameters)
    require(
        p.generator === g,
        "parameters were prepared for another generator; prepare them again from the source",
    )
    return p
end

function waveform_parameters(g::SEOBNRv5HM, source::CBCParameters)
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    spins = AlignedSpins(source.spins)
    m1, m2 = source.mass_1, source.mass_2
    require(m1 <= 100 * m2, "the mass ratio `mass_1 / mass_2` must be at most 100")
    t, y = mode_table(m1, m2, spins.chi_1, spins.chi_2, g)
    n = length(t)
    mass = m1 + m2
    theta_jn, phase, seconds, scale, t_attach = promote(
        source.theta_jn,
        source.phase,
        mass * MTSUN_SI,
        -mass * MRSUN_SI / (source.luminosity_distance * 1.0e6 * PC_SI),
        y[2 * n + 1],
    )
    extrapolation = ExtrapolationType.Extension
    return PreparedParameters(
        g,
        theta_jn,
        phase,
        seconds,
        scale,
        t_attach,
        CubicSpline(y[1:n], t; extrapolation),
        CubicSpline(y[(n + 1):(2 * n)], t; extrapolation),
        Ringdown(y[(2 * n + 2):(2 * n + 1 + fieldcount(Ringdown))]...),
    )
end

# End of the ringdown in units of the total mass: 30 damping times, truncated as upstream.
ringdown_end(p::PreparedParameters) = floor(30 / primal(p.ringdown.decay))

"""
    spherical_modes(t, params, g::SEOBNRv5HM)
    spherical_modes(params, g::SEOBNRv5HM; dt)

The (2, ±2) modes at the times `t`, in seconds from the amplitude peak, or on a grid of spacing `dt`
over the whole waveform. Modes are zero outside the waveform.
"""
function spherical_modes(t::AbstractVector{<:Real}, params, g::SEOBNRv5HM)
    return sample_modes(t, waveform_parameters(g, params))
end

function spherical_modes(params, g::SEOBNRv5HM; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    p = waveform_parameters(g, params)
    n = 1 + floor(Int, primal((p.t_attach + ringdown_end(p)) * p.seconds) / dt)
    return sample_modes(range(-p.t_attach * p.seconds; step = dt, length = n), p)
end

function sample_modes(t, p::PreparedParameters)
    h = [mode_22(s, p) for s in t]
    return (; t, mode_indices = ((2, 2), (2, -2)), modes = hcat(h, conj.(h)))
end

function mode_22(t, p::PreparedParameters)
    s = t / p.seconds
    (-p.t_attach * p.seconds <= t && s <= ringdown_end(p)) || return zero(complex(
        p.scale * s,
    ))
    if s <= 0
        amplitude, phase_ = p.log_amplitude(s + p.t_attach), p.mode_phase(s + p.t_attach)
    else
        amplitude, phase_ = log_amplitude(p.ringdown, s), phase(p.ringdown, s)
    end
    return p.scale * exp(amplitude) * cis(phase_)
end
