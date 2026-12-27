"""
    IMRPhenomT(; fmin=20.0, fref=fmin)

Aligned-spin, quasi-circular black-hole waveform with the (2, ±2) modes.
Frequencies are in Hz. Evaluate with `hphc(t, params, g)` on increasing,
peak-relative times `t` in seconds, or `hphc(params, g; dt)` for the model's own duration.
The reference frequency fixes the orbital phase and must be at or below peak.
"""
struct IMRPhenomT <: HigherModesWaveformGenerator{TimeDomain}
    fmin::Float64
    fref::Float64
end

function IMRPhenomT(; fmin = 20.0, fref = fmin)
    0 < fmin <= fref || throw(ArgumentError("expected 0 < fmin ≤ fref"))
    return IMRPhenomT(fmin, fref)
end

"""
    IMRPhenomTHM(; fmin=20.0, fref=fmin)

IMRPhenomT with the additional (2, ±1), (3, ±3), (4, ±4) and (5, ±5)
harmonics. The frequency settings and time origin refer to the (2,2) mode.
"""
struct IMRPhenomTHM <: HigherModesWaveformGenerator{TimeDomain}
    fmin::Float64
    fref::Float64
end

function IMRPhenomTHM(; kwargs...)
    g = IMRPhenomT(; kwargs...)
    return IMRPhenomTHM(g.fmin, g.fref)
end

const PhenomTGenerator = Union{IMRPhenomT, IMRPhenomTHM}
approximant(::IMRPhenomTHM) = "IMRPhenomTHM"
approximant(::IMRPhenomT) = "IMRPhenomT"
fmin(g::PhenomTGenerator) = g.fmin
fmax(::PhenomTGenerator) = nothing
fref(g::PhenomTGenerator) = g.fref
spin_support(::PhenomTGenerator) = :aligned
isdifferentiable(::PhenomTGenerator) = true
mode_angles(p, ::PhenomTGenerator) = (p.theta_jn, pi / 2 - p.phase)

mode_labels(::IMRPhenomT) = ((2, 2), (2, -2))
mode_labels(::IMRPhenomTHM) = (
    (2, 2),
    (2, -2),
    (2, 1),
    (2, -1),
    (3, 3),
    (3, -3),
    (4, 4),
    (4, -4),
    (5, 5),
    (5, -5),
)
