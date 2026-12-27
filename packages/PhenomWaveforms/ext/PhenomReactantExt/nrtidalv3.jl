# Mirrors `tidal_quadrupole_octupole` in src/nrtidalv3.jl; negative lambda gives NaN.
function F.tidal_quadrupole_octupole(lambda::TracedRNumber)
    low = lambda < 1
    # Bound both arguments before selection. A discarded log(0) can poison the adjoint.
    quad = F.tidal_low_quad(min(lambda, one(lambda)))
    log_quad = ifelse(low, log(quad), F.tidal_log_quad(max(lambda, oftype(lambda, 0.5))))
    return ifelse(low, quad, exp(log_quad)), F.tidal_octupole(log_quad)
end

# Mirrors `planck_taper` and `planck_taper_derivative` in src/nrtidalv3.jl.
# Substitute an interior point before evaluating the singular taper endpoints.
function traced_taper(x, a, b)
    inside = (x > a) & (x < b)
    u = ifelse(inside, x, (a + b) / 2)
    z = (b - a) / (u - a) + (b - a) / (u - b)
    e = exp(ifelse(z >= 0, -z, z))
    val = ifelse(z >= 0, e, one(e)) / (1 + e)
    dz = -(b - a) / (u - a)^2 - (b - a) / (u - b)^2
    return ifelse(inside, val, ifelse(x <= a, zero(x), one(x))),
        ifelse(inside, -e / (1 + e)^2 * dz, zero(x))
end
F.planck_taper(x::TracedRNumber, a, b) = first(traced_taper(x, a, b))
F.planck_taper_derivative(x::TracedRNumber, a, b) = last(traced_taper(x, a, b))

F.nrtidalv3_alignment_frequency(f::AbstractRange{<:Real}, merger::TracedRNumber) = min(
    last(f) + step(f),
    merger,
)
F.nrtidalv3_blend(k, Mf::TracedRNumber, v, nr) = F.nrtidalv3_blend_pn(k, Mf, v, nr)

# Mirrors `nrtidalv3_grid_phase` and `nrtidalv3_freeze_minimum!`: the first rise
# at or above 0.9 merger frequencies freezes all later bins at the previous sample.
function F.nrtidalv3_grid_phase(
    f,
    M_sec::TracedRNumber,
    tidal,
    cutoff,
    amplitude_end,
    merger,
)
    fr = collect(f) .+ zero(M_sec)
    mf = M_sec .* fr
    active = (fr .> 0) .& (fr .<= cutoff) .& (mf .< amplitude_end)
    safe = ifelse.(active, mf, amplitude_end)
    raw = ifelse.(active, F.nrtidalv3_nr_phase.(safe, Ref(tidal)), zero(M_sec))
    length(f) == 1 && return raw

    # First rise after the threshold freezes all subsequent bins at the
    # previous sample. A last-bin anchor leaves a decreasing curve intact.
    rise = (fr[2:end] .>= 0.9 * merger) .& (raw[2:end] .>= raw[1:(end - 1)])
    anchor = minimum(ifelse.(rise, fr[1:(end - 1)], last(f) + zero(M_sec)))
    frozen = sum(ifelse.(fr .== anchor, raw, zero(M_sec)))
    return ifelse.(fr .>= anchor, frozen, raw)
end

function tidal_sample(k, frequency, nr)
    Mf = k.M_sec * frequency
    active = (frequency <= k.cutoff) & (Mf < k.amplitude_end)
    amp, phase = F.nrtidalv3_sample(k, ifelse(active, Mf, k.Mfref), nr)
    return ifelse(active, complex(amp, phase), complex(zero(amp), zero(phase)))
end
