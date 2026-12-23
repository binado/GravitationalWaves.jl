# Shared Earth-fixed sky geometry: `direction` points from the geocenter toward
# the source, and `e1`/`e2` are the orthonormal transverse basis at `ψ = 0`.
function _sky_basis(ra, dec, gmst)
    sg, cg = sincos(gmst - ra)
    sd, cd = sincos(dec)
    direction = SVector(cd * cg, -cd * sg, sd)
    e1 = SVector(-sg, -cg, zero(cg))
    e2 = SVector(-cg * sd, sg * sd, cd)
    return (; direction, e1, e2)
end

# Scalar contraction for SVector pairs. Avoids LinearAlgebra.dot, whose Reactant
# overlay rejects traced scalar elements.
@inline _contract(a, b) = sum(a .* b)

function _antenna(ra, dec, ψ, gmst, D)
    basis = _sky_basis(ra, dec, gmst)
    sp, cp = sincos(ψ)
    # Rotate the transverse basis by ψ into the wave-frame polarization vectors.
    p = cp * basis.e1 + sp * basis.e2
    q = cp * basis.e2 - sp * basis.e1
    plus = _contract(p, D * p) - _contract(q, D * q)
    cross = 2 * _contract(p, D * q)
    return (; plus, cross)
end

"""
    antenna_pattern(params::NamedTuple, detector)
    antenna_pattern(ra::Number, dec::Number, ψ::Number, gmst::Number, detector)

Return `(; plus, cross)` using a fixed, long-wavelength detector response.
`ra` is right ascension (radians, conventionally in `[0, 2π)`), `dec` is
declination (radians, in `[-π/2, π/2]`), and `ψ` is the polarization angle
(radians, periodic modulo `π`). `gmst` is the Greenwich mean sidereal angle in
radians and may be unwrapped. The `params` named tuple supplies `ra`, `dec`,
`psi`, and `geocent_time` in GPS seconds, including fractions; its epoch follows
the conventions of [`greenwich_mean_sidereal_time`](@ref). Extra keys are
ignored. Inputs are assumed finite and real; argument values are not validated.
"""
function antenna_pattern(ra::Number, dec::Number, ψ::Number, gmst::Number, d::Detector)
    return _antenna(ra, dec, ψ, gmst, detector_tensor(d))
end

function antenna_pattern(params::NamedTuple, d::Detector)
    gmst = greenwich_mean_sidereal_time(params.geocent_time)
    return antenna_pattern(params.ra, params.dec, params.psi, gmst, d)
end

function _delay(ra, dec, gmst, vertex)
    direction = _sky_basis(ra, dec, gmst).direction
    # Reactant's dot overlay does not accept SVector{<:TracedRNumber}.
    return -sum(vertex .* direction) / C_SI
end

"""
    time_delay_from_geocenter(params::NamedTuple, detector)
    time_delay_from_geocenter(ra::Number, dec::Number, gmst::Number, detector)

Arrival time at the detector minus arrival time at Earth's center, in seconds:
`-dot(vertex, direction_to_source)/c`. `ra` is right ascension in radians
(conventionally `[0, 2π)`), `dec` is declination in radians (`[-π/2, π/2]`), and
`gmst` is the Greenwich mean sidereal angle in radians, optionally unwrapped.
`params` supplies `ra`, `dec`, and `geocent_time` in GPS seconds, including fractions;
its epoch follows [`greenwich_mean_sidereal_time`](@ref). Inputs are assumed finite
and real; argument values are not validated.
"""
function time_delay_from_geocenter(ra::Number, dec::Number, gmst::Number, d::Detector)
    return _delay(ra, dec, gmst, d.vertex)
end

function time_delay_from_geocenter(params::NamedTuple, d::Detector)
    gmst = greenwich_mean_sidereal_time(params.geocent_time)
    return time_delay_from_geocenter(params.ra, params.dec, gmst, d)
end

"""
    time_delay(params::NamedTuple, detector1, detector2)

Arrival time at detector 1 minus arrival time at detector 2, in seconds.
`params` supplies right ascension `ra` (radians, conventionally `[0, 2π)`), declination
`dec` (radians, `[-π/2, π/2]`), and `geocent_time` (GPS seconds, including fractions,
following [`greenwich_mean_sidereal_time`](@ref)). Inputs are assumed finite and
real; argument values are not validated.
"""
function time_delay(params::NamedTuple, d1::Detector, d2::Detector)
    gmst = greenwich_mean_sidereal_time(params.geocent_time)
    baseline = d1.vertex .- d2.vertex
    return _delay(params.ra, params.dec, gmst, baseline)
end

"""
    light_travel_time(detector1, detector2)

Euclidean baseline length divided by the speed of light, in seconds.
"""
function light_travel_time(d1::Detector, d2::Detector)
    baseline = d1.vertex .- d2.vertex
    return sqrt(sum(baseline .* baseline)) / C_SI
end

"""
    project_fd(polarizations::FrequencySeries, sky, detector; start_time, reference_time=0.0, channel=:strain, gmst_time=sky.geocent_time)
    project_fd(polarizations, sky, detector; frequencies, start_time, reference_time=0.0, gmst_time=sky.geocent_time)

Project a `FrequencySeries` with `(:plus, :cross)` channels into one detector channel.
The destination start is explicit: its absolute GPS time is `reference_time + start_time`,
as for a GWSeries grid, and the output series carries both. Source waveform times are
peak-relative. `gmst_time` is the GPS time that sets the antenna factors.
The phase subtracts the large destination epochs
(`sky.geocent_time - reference_time - start_time`) before adding the small
arrival delay and source epoch, retaining precision at GPS-scale times.
Raw inputs are a two-column matrix `(plus, cross)` or a `NamedTuple` of vectors
`(; plus, cross)`. Supply `frequencies` as a range for raw inputs. Both return
a vector and assume a peak-relative source epoch of zero. Extra sky keys are
ignored.
"""
function project_fd(
    polarizations::NamedTuple,
    sky,
    d::Detector;
    frequencies::AbstractRange,
    start_time::Real,
    reference_time::Real = 0.0,
    gmst_time = sky.geocent_time,
)
    return _project_fd(
        first(frequencies),
        step(frequencies),
        length(frequencies),
        start_time,
        reference_time,
        polarizations,
        sky,
        d,
        gmst_time,
    )
end

function polarization_columns(p::AbstractMatrix)
    Base.require_one_based_indexing(p)
    size(p, 2) == 2 || throw(DimensionMismatch("expected plus and cross columns"))
    return (; plus = view(p, :, 1), cross = view(p, :, 2))
end

function project_fd(p::AbstractMatrix, sky, d::Detector; kwargs...)
    return project_fd(polarization_columns(p), sky, d; kwargs...)
end

"""
    project_fd!(out, polarizations, sky, detector; start_time, reference_time=0.0, gmst_time=sky.geocent_time, ...)

Write the detector strain directly into a preallocated vector and return it.
As for [`project_fd`](@ref), supply `frequencies` for a raw matrix or named tuple.
A FrequencySeries supplies its own frequencies and source epoch.
"""
function project_fd!(
    out::AbstractVector,
    p::NamedTuple,
    sky,
    d::Detector;
    frequencies::AbstractRange,
    start_time::Real,
    reference_time::Real = 0.0,
    gmst_time = sky.geocent_time,
)
    return _project_fd!(
        out,
        first(frequencies),
        step(frequencies),
        length(frequencies),
        start_time,
        reference_time,
        p,
        sky,
        d,
        gmst_time,
    )
end

function project_fd!(out::AbstractVector, p::AbstractMatrix, sky, d::Detector; kwargs...)
    return project_fd!(out, polarization_columns(p), sky, d; kwargs...)
end

function project_fd!(
    out::AbstractVector,
    p::FrequencySeries,
    sky,
    d::Detector;
    start_time::Real,
    reference_time::Real = 0.0,
    gmst_time = sky.geocent_time,
)
    return project_series!(out, p, sky, d, start_time, reference_time, gmst_time)
end

function project_fd(
    polarizations::FrequencySeries,
    sky,
    d::Detector;
    start_time::Real,
    reference_time::Real = 0.0,
    channel = :strain,
    gmst_time = sky.geocent_time,
)
    a = project_series(polarizations, sky, d, start_time, reference_time, gmst_time)
    return FrequencySeries(
        a;
        grid_metadata(polarizations)...,
        start_time,
        reference_time,
        channels = (channel,),
    )
end

function series_columns(polarizations::FrequencySeries)
    channels(polarizations) == (:plus, :cross) ||
        throw(ArgumentError("polarizations must have channels (:plus, :cross)"))
    return polarization_columns(parent(polarizations))
end

# The source FFT is relative to its first sample, which may precede the peak. The source epoch is
# added after subtracting the GPS epochs to retain timing precision.
function project_series(polarizations, sky, d, start_time, reference_time, gmst_time)
    f = frequencies(polarizations)
    return _project_fd(
        first(f),
        step(f),
        length(f),
        start_time,
        reference_time,
        series_columns(polarizations),
        sky,
        d,
        gmst_time,
        GWSeries.epoch(polarizations),
    )
end

function project_series!(out, polarizations, sky, d, start_time, reference_time, gmst_time)
    f = frequencies(polarizations)
    return _project_fd!(
        out,
        first(f),
        step(f),
        length(f),
        start_time,
        reference_time,
        series_columns(polarizations),
        sky,
        d,
        gmst_time,
        GWSeries.epoch(polarizations),
    )
end

function check_polarization_axes(polarizations, indices)
    axes(polarizations.plus) == (indices,) && axes(polarizations.cross) == (indices,) ||
        throw(DimensionMismatch("polarization axes must match frequency grid"))
    return nothing
end

# Antenna factors and the phase per hertz shared by all bins.
function projection_factors(start_time, reference_time, sky, d, gmst_time, source_epoch)
    gmst = greenwich_mean_sidereal_time(gmst_time)
    factors = antenna_pattern(sky.ra, sky.dec, sky.psi, gmst, d)
    delay = time_delay_from_geocenter(sky, d)
    # Subtract the large destination epochs before adding the small offsets.
    dt = ((sky.geocent_time - reference_time) - start_time) + (delay + source_epoch)
    phase_scale = ((-2 * Float64(π)) * dt) * im
    return (; factors.plus, factors.cross, phase_scale)
end

# One scalar broadcast function prevents Base's range arithmetic shortcuts
# from constructing a floating-point range inside differentiated code.
function _project_fd(
    f0,
    df,
    n,
    start_time,
    reference_time,
    polarizations,
    sky,
    d,
    gmst_time,
    source_epoch = 0.0,
)
    indices = Base.OneTo(n)
    check_polarization_axes(polarizations, indices)
    (; plus, cross, phase_scale) = projection_factors(
        start_time,
        reference_time,
        sky,
        d,
        gmst_time,
        source_epoch,
    )
    hp, hc = polarizations.plus, polarizations.cross
    return project_bin.(hp, hc, indices, plus, cross, phase_scale, f0, df)
end

function _project_fd!(
    out,
    f0,
    df,
    n,
    start_time,
    reference_time,
    polarizations,
    sky,
    d,
    gmst_time,
    source_epoch = 0.0,
)
    indices = Base.OneTo(n)
    check_polarization_axes(polarizations, indices)
    axes(out) == (indices,) ||
        throw(DimensionMismatch("output axes must match frequency grid"))
    (; plus, cross, phase_scale) = projection_factors(
        start_time,
        reference_time,
        sky,
        d,
        gmst_time,
        source_epoch,
    )
    hp, hc = polarizations.plus, polarizations.cross
    out .= project_bin.(hp, hc, indices, plus, cross, phase_scale, f0, df)
    return out
end

@inline project_bin(hp, hc, i, fp, fc, phase_scale, f0, df) = (fp * hp + fc * hc) *
    exp(phase_scale * (f0 + df * (i - 1)))
