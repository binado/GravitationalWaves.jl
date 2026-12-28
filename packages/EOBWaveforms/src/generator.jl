"""
    SEOBNRv5HM(; fmin = 20.0, fref = fmin, modes = DEFAULT_MODES, reltol = 1e-10, abstol = 1e-11,
        refinement = 2, postadiabatic = true)

Aligned-spin, quasi-circular effective-one-body waveform of binary black holes. All multipoles up to
ℓ = 8 enter the energy flux, whatever the returned modes.

`modes` selects the modes to return by their labels (ℓ, m) with positive m; each brings the one with
negative m. The default is (2, 2), (2, 1), (3, 3), (3, 2), (4, 4) and (4, 3), as in pySEOBNR; (5, 5) is
also available. Fewer modes are cheaper: `modes = ((2, 2),)` returns the dominant one only.

`fmin` is the (2,2) frequency in Hz where the waveform starts, and `fref` the one where the orbital
phase is defined. Binaries that would start inside `r = 10 M` start there instead, at a lower
frequency. `reltol` and `abstol` are the tolerances of the orbital evolution. The defaults are tighter
than the waveform needs, for the sake of its derivatives.

The modes are interpolated between nodes that divide each step of the orbital evolution into
`refinement` intervals. More intervals make each mode more expensive, and mostly improve the
derivatives with respect to the source.

By default the early inspiral, outside `r = 10 M`, comes from the postadiabatic approximation, which is
cheaper than integrating the orbit. `postadiabatic = false` integrates it from the start.

Evaluate it with `hphc(t, params, g)` at increasing times `t` in seconds from the amplitude peak, or
with `hphc(params, g; dt)` over the whole waveform. Each call computes the orbit once. Wrap the
generator in `FourierTransformed` for frequency-domain polarizations.
"""
struct SEOBNRv5HM{N} <: HigherModesWaveformGenerator{TimeDomain}
    fmin::Float64
    fref::Float64
    modes::NTuple{N, Tuple{Int, Int}}
    reltol::Float64
    abstol::Float64
    refinement::Int
    postadiabatic::Bool

    function SEOBNRv5HM(;
        fmin = 20.0,
        fref = fmin,
        modes = DEFAULT_MODES,
        reltol = 1.0e-10,
        abstol = 1.0e-11,
        refinement = 2,
        postadiabatic = true,
    )
        0 < fmin <= fref || throw(ArgumentError("expected 0 < fmin ≤ fref"))
        reltol > 0 && abstol > 0 || throw(ArgumentError("tolerances must be positive"))
        refinement >= 1 || throw(ArgumentError("expected refinement ≥ 1"))
        labels = map(Tuple{Int, Int}, Tuple(modes))
        isempty(labels) && throw(ArgumentError("select at least one mode"))
        allunique(labels) || throw(ArgumentError("repeated modes in $labels"))
        issubset(labels, AVAILABLE_MODES) ||
            throw(ArgumentError("available modes are $AVAILABLE_MODES, got $labels"))
        return new{length(labels)}(
            fmin,
            fref,
            labels,
            reltol,
            abstol,
            refinement,
            postadiabatic,
        )
    end
end

const DEFAULT_MODES = ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3))
const AVAILABLE_MODES = (DEFAULT_MODES..., (5, 5))

approximant(::SEOBNRv5HM) = "SEOBNRv5HM"
fmin(g::SEOBNRv5HM) = g.fmin
fmax(::SEOBNRv5HM) = nothing
fref(g::SEOBNRv5HM) = g.fref
spin_support(::SEOBNRv5HM) = :aligned
isdifferentiable(::SEOBNRv5HM) = true
mode_angles(p, ::SEOBNRv5HM) = (p.theta_jn, π / 2 - p.phase)

"""
    mode_table(m1, m2, chi1, chi2, g) -> (t, y)

The modes of a binary in units of its total mass, as plain arrays. `t` holds the times of the solver
steps, each divided into `g.refinement` intervals, after those that sample the postadiabatic inspiral.
`y` holds the attachment time and the orbital phase ϕ and frequency at the times `t`, followed for each
mode by the real and imaginary parts of h exp(imϕ) at these times, those of the slopes of its cubic
spline, and the fields of the two [`Ringdown`](@ref)s that it is the sum of.
[`waveform_parameters`](@ref) reads it.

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
    t, y = integrate_modes(seed(SVector(x)), g)
    return t, ForwardDiff.value.(y), [partial(v, j) for v in y, j in 1:4]
end

function integrate_modes((m1, m2, chi1, chi2)::NTuple{4, T}, g) where {T <: Real}
    e = evolve(m1, m2, chi1, chi2, g)
    t, states = orbit_nodes(e.inspiral, e.solution, primal(e.binary.nu), g.refinement)
    remnant = final_mass(e.binary), final_spin(e.binary)
    y = vcat(
        e.t_attach,
        [u[2] - e.phi_ref for u in states],
        [orbital_frequency(e.H, u[1], u[3], u[4]) for u in states],
        [mode_column(e, t, states, mode, remnant...) for mode in g.modes]...,
    )
    # The type of the solution is not inferred.
    return t::Vector{Float64}, y::Vector{T}
end

# Times and states between which the modes are interpolated.
function orbit_nodes(::Nothing, solution, nu, refinement)
    steps = primal.(solution.t)
    fractions = range(1, length(steps); length = refinement * (length(steps) - 1) + 1)
    t = linear_interp(eachindex(steps), steps, fractions)
    return t, solution.(t)
end

function orbit_nodes(inspiral, solution, nu, refinement)
    points = inspiral_points(inspiral, nu, refinement)
    # The last point is the first time of the solution.
    early = fixed_time_state.(Ref(inspiral), points[begin:(end - 1)])
    t, states = orbit_nodes(nothing, solution, nu, refinement)
    return vcat(first.(early), t), vcat(last.(early), states)
end

function mode_column(e, t, states, mode, final_mass, final_spin)
    t_mode = e.t_attach - attachment_lead(mode)
    c = calibrated_multipole(e, mode, t_mode)
    nqc = nonquasicircular_corrections(e, c, t_mode)
    h = [mode_envelope(e, nqc, u, c) for u in states]
    slopes = cubic_interp(t, h, t; bc = ZeroCurvBC(), deriv = DerivOp(1))
    ringdowns = ringdown_terms(e, mode, nqc.start, final_mass, final_spin)
    fields = [getfield(r, i) for r in ringdowns for i in 1:fieldcount(Ringdown)]
    return vcat(real.(h), imag.(h), real.(slopes), imag.(slopes), fields)
end

# The merger-ringdown of the mode (ℓ, m) of a binary in units of its total mass.
struct Mode{R <: Ringdown}
    m::Int
    lead::Float64 # from its attachment to that of (2,2), in units of the total mass
    ringdowns::NTuple{2, R} # the second one is zero without mixing
end

# `fields` are those of the two ringdowns.
function Mode(label::Tuple{Int, Int}, fields::AbstractVector)
    first_term, second_term = eachcol(reshape(fields, :, 2))
    ringdowns = Ringdown(first_term...), Ringdown(second_term...)
    return Mode(last(label), attachment_lead(label), ringdowns)
end

# Everything the modes take from the source. Times are in seconds and `scale` includes the sign
# between upstream's modes and the LAL convention.
struct PreparedParameters{T <: Real, P, I, M <: Tuple}
    seconds::T
    scale::T
    t_attach::T
    ringdown_end::Float64 # in units of the total mass
    phase::P # of the orbit
    envelopes::I # h exp(imϕ) of all modes before their attachment, as a static vector
    modes::M
end

"""
    waveform_parameters(generator::SEOBNRv5HM, params)

Check `params` and integrate the orbit. `params` is a `NamedTuple` with bilby's names and units, from
which `CBCParameters(Bilby(), params)` selects the source keys, or a `CBCParameters`.

Throws `ArgumentError` for in-plane spins, nonzero tides or eccentricity, mass ratios above 100, and a
reference frequency above the frequency at merger.
"""
function waveform_parameters(g::SEOBNRv5HM, params::NamedTuple)
    return waveform_parameters(g, CBCParameters(Bilby(), params))
end

function waveform_parameters(g::SEOBNRv5HM{N}, source::CBCParameters) where {N}
    # These constructors throw unless the components they drop are zero.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    spins = AlignedSpins(source.spins)
    m1, m2 = source.mass_1, source.mass_2
    require(m1 <= 100 * m2, "the mass ratio `mass_1 / mass_2` must be at most 100")
    t, y = mode_table(m1, m2, spins.chi_1, spins.chi_2, g)
    mass = m1 + m2
    seconds, scale, t_attach = promote(
        mass * MTSUN_SI,
        -mass * MRSUN_SI / (source.luminosity_distance * 1.0e6 * PC_SI),
        first(y),
    )
    n = length(t)
    phase, frequency = eachcol(reshape(y[2:(2 * n + 1)], n, 2))
    columns = reshape(y[(2 * n + 2):end], :, N)
    values = reshape(columns[1:(4 * n), :], n, 4, N)
    # One interpolant for all modes, so that each sample looks up its interval once.
    envelopes = hermite_interp(
        t,
        [SVector{N}(complex.(values[i, 1, :], values[i, 2, :])) for i in eachindex(t)],
        [SVector{N}(complex.(values[i, 3, :], values[i, 4, :])) for i in eachindex(t)];
        extrap = ExtendExtrap(),
    )
    phase = hermite_interp(t, collect(phase), collect(frequency); extrap = ExtendExtrap())
    modes = map(Mode, g.modes, Tuple(SVector{N}(eachcol(columns[(4 * n + 1):end, :]))))
    binary = AlignedBinary(primal.((m1, m2, spins.chi_1, spins.chi_2))...)
    return PreparedParameters(
        seconds,
        scale,
        t_attach,
        ringdown_end(binary),
        phase,
        envelopes,
        modes,
    )
end

# Every mode ends 30 damping times of (2,2) after the attachment, truncated as upstream.
function ringdown_end(b::AlignedBinary)
    decay = -imag(qnm_frequency(final_spin(b), Val((2, 2)))) / final_mass(b)
    return floor(30 / decay)
end

"""
    spherical_modes(t, params, g::SEOBNRv5HM)
    spherical_modes(params, g::SEOBNRv5HM; dt)

The selected modes at the times `t`, in seconds from the amplitude peak of (2,2), or on a grid of
spacing `dt` over the whole waveform. Each mode is followed by the one with negative m. Modes are zero
outside the waveform.
"""
function spherical_modes(t::AbstractVector{<:Real}, params, g::SEOBNRv5HM)
    return mirrored_modes(t, waveform_parameters(g, params), g)
end

function spherical_modes(params, g::SEOBNRv5HM; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    p = waveform_parameters(g, params)
    n = 1 + floor(Int, primal((p.t_attach + p.ringdown_end) * p.seconds) / dt)
    return mirrored_modes(range(-p.t_attach * p.seconds; step = dt, length = n), p, g)
end

# Aligned spins leave the orbital plane a plane of symmetry: h_ℓ,-m = (-1)^ℓ conj(h_ℓm).
function mirrored_modes(t, p::PreparedParameters, g::SEOBNRv5HM{N}) where {N}
    h = sample_modes(t, p)
    modes = similar(h, length(t), 2 * N)
    for (j, (l, _)) in pairs(g.modes)
        modes[:, 2 * j - 1] .= @view h[:, j]
        modes[:, 2 * j] .= (-1)^l .* conj.(@view h[:, j])
    end
    return (; t, mode_indices = signed_labels(g.modes), modes)
end

signed_labels(::Tuple{}) = ()
signed_labels(((l, m), rest...)::Tuple) = ((l, m), (l, -m), signed_labels(rest)...)

# One column for every selected mode.
sample_modes(t, p::PreparedParameters) = stack(sample.(t, Ref(p)); dims = 1)

# The solver takes other steps with derivatives or at other tolerances, which moves the start by a few
# 1e-6 total masses at most. Without this margin, that would drop the first sample of a grid that begins
# at the start of the waveform.
const START_MARGIN = 1.0e-5

attached(mode::Mode, s) = s > -mode.lead
# `s` is the time from the attachment of (2,2).
function ringdown(mode::Mode, s)
    return first(mode.ringdowns)(s + mode.lead) + last(mode.ringdowns)(s + mode.lead)
end

# All modes at the time `t`.
function sample(t, p::PreparedParameters)
    s = t / p.seconds
    inside = -p.t_attach - START_MARGIN <= s <= p.ringdown_end
    inside || return zero(p.scale * s) * zero(SVector{length(p.modes), ComplexF64})
    all(attached.(p.modes, s)) && return p.scale * SVector(ringdown.(p.modes, s))
    envelopes = p.envelopes(s + p.t_attach)
    rotation = cis(-p.phase(s + p.t_attach))
    return p.scale * SVector(sample_mode.(p.modes, s, Tuple(envelopes), rotation))
end

function sample_mode(mode::Mode, s, envelope, rotation)
    return attached(mode, s) ? ringdown(mode, s) : envelope * rotation^mode.m
end
