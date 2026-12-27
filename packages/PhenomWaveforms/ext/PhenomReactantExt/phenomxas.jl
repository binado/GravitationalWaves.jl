# Mirrors `xas_solve` in src/phenomxas/model.jl; keep in sync.
# StaticArrays LU cannot be traced, and the XLA triangular solve had no reverse
# rule with Reactant 0.2.313. Eliminate the augmented rows with partial pivoting
# (N = 3, 4 or 5). A zero pivot gives Inf/NaN instead of a `SingularException`.
# `rows` and `b` must both be traced.
function F.xas_solve(rows::NTuple{N, Any}, b::NTuple{N, T}) where {N, T <: TracedRNumber}
    a = ntuple(i -> (rows[i]..., b[i]), N)
    for k in 1:N
        for i in (k + 1):N
            swap = abs(a[i][k]) > abs(a[k][k])
            u, v = a[k], a[i]
            a = Base.setindex(a, ifelse.(swap, v, u), k)
            a = Base.setindex(a, ifelse.(swap, u, v), i)
        end
        for i in (k + 1):N
            scale = a[i][k] / a[k][k]
            a = Base.setindex(a, a[i] .- scale .* a[k], i)
        end
    end
    x = b
    for i in N:-1:1
        t = a[i][end]
        for j in (i + 1):N
            t -= a[i][j] * x[j]
        end
        x = Base.setindex(x, t / a[i][i], i)
    end
    return x
end

# Both arms of a traced select execute. Keep the unused square roots and
# their derivatives regular without changing the physical branch.
# Mirrors `xas_isco` in src/phenomxas/model.jl.
function F.xas_isco(a::TracedRNumber)
    small = abs(a) < 1.0e-4
    regular = F.xas_regular_isco_radius(ifelse(small, a, zero(a)))
    other = F.xas_isco_radius(ifelse(small, oftype(a, 0.5), a))
    r = ifelse(small, regular, other)
    return inv((sqrt(r)^3 + a) * Float64(π))
end

# Mirrors `xas_peak_shift`; gamma2 outside the physical range gives NaN.
function F.xas_peak_shift(gamma2::TracedRNumber)
    root = sqrt(ifelse(gamma2 <= 1, 1 - gamma2^2, one(gamma2)))
    return ifelse(gamma2 <= 1, (root - 1) / gamma2, -inv(gamma2))
end

function F.phenomxas_phase(c::NamedTuple, f::TracedRNumber, f13 = cbrt(f))
    ins = F.xas_inspiral_phase(c.ins, f, f13)
    rd = F.xas_rd_phase(c.rd, f, f13) + c.beta0 + c.beta1 * f
    int = F.xas_int_phase(c.int, f) + c.alpha0 + c.alpha1 * f
    return ifelse(f < c.f1, ins, ifelse(f > c.f2, rd, int)) / c.eta
end

function F.xas_dphase(c::NamedTuple, f::TracedRNumber)
    ins = F.xas_dinspiral_phase(c.ins, f)
    rd = F.xas_drd_phase(c.rd, f) + c.beta1
    int = F.xas_dint_phase(c.int, f) + c.alpha1
    return ifelse(f < c.f1, ins, ifelse(f > c.f2, rd, int)) / c.eta
end

function F.phenomxas_amplitude(a, f::TracedRNumber, f13 = cbrt(f))
    t = clamp((f - a.f1) / a.width, 0, 1)
    ins = F.xas_inspiral_amp(a.ins, f, f13) / (f * sqrt(f13))
    rd = F.xas_rd_amp(a.rd, f) / (f * sqrt(f13))
    return ifelse(f < a.f1, ins, ifelse(f > a.f4, rd, inv(evalpoly(t, a.delta))))
end

function F.phenomxas_amplitude_phase(frequency, model, norm::TracedRNumber, cutoff)
    active = frequency <= cutoff
    amp, phase = F.phenomxas_sample(min(frequency, cutoff), model, norm)
    return ifelse(active, amp, zero(amp)), ifelse(active, phase, zero(phase))
end
