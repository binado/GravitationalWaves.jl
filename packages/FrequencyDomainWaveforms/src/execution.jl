# Execution backends and shared fused frequency-loop drivers.
# SerialExecution keeps Mooncake reverse-mode AD free of threading IR; ThreadedExecution
# partitions active bins across Base.Threads tasks without closures.

struct SerialExecution end
struct ThreadedExecution end

struct RangeWorkTask{W}
    work::W
    lo::Int
    hi::Int
end

(t::RangeWorkTask)() = t.work(t.lo, t.hi)

@inline function run_range!(::SerialExecution, work, lo::Int, hi::Int)
    work(lo, hi)
    return nothing
end

@noinline _spawn_chunk(fn::F) where {F} = Base.Threads.@spawn fn()

@noinline function run_range!(::ThreadedExecution, work::W, lo::Int, hi::Int) where {W}
    n = hi - lo + 1
    n <= 0 && return nothing
    nt = min(Base.Threads.nthreads(:default), n)
    if nt <= 1
        work(lo, hi)
        return nothing
    end
    base, rem = divrem(n, nt)
    tasks = Vector{Task}(undef, nt - 1)
    first_size = base + (rem >= 1 ? 1 : 0)
    first_hi = lo + first_size - 1
    c_lo = first_hi + 1
    for t in 2:nt
        c_size = base + (t <= rem ? 1 : 0)
        c_hi = c_lo + c_size - 1
        tasks[t - 1] = _spawn_chunk(RangeWorkTask(work, c_lo, c_hi))
        c_lo = c_hi + 1
    end
    work(lo, first_hi)
    for task in tasks
        wait(task)
    end
    return nothing
end

struct AmplitudePhaseFill{A, P, F, K}
    amplitude::A
    phase::P
    f::F
    kernel::K
end

function (w::AmplitudePhaseFill)(lo::Int, hi::Int)
    for i in lo:hi
        w.amplitude[i], w.phase[i] = w.kernel(w.f, i)
    end
    return nothing
end

struct HphcFill{H, F, K, T}
    h::H
    f::F
    kernel::K
    pfac::T
    cfac::T
end

function (w::HphcFill)(lo::Int, hi::Int)
    pfac = w.pfac
    cfac = w.cfac
    for i in lo:hi
        amp, phi = w.kernel(w.f, i)
        s, c = sincos(phi)
        re = amp * c
        im_part = amp * s
        w.h[i, 1] = complex(pfac * re, pfac * im_part)
        w.h[i, 2] = complex(cfac * im_part, -(cfac * re))
    end
    return nothing
end

const AlignedBBHGenerator = Union{TaylorF2, IMRPhenomD, IMRPhenomXAS}

prepare_parameters(params, ::AlignedBBHGenerator) = promote_parameters(aligned_parameters(params))
function prepare_parameters(params, ::IMRPhenomXAS_NRTidalv3)
    base = aligned_parameters(params)
    return promote_parameters(merge(base, tidal_lambdas(params, base)))
end

function _amplitude_phase_fd(exec, f::AbstractRange{Float64}, params, g)
    T, p = prepare_parameters(params, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    amplitude = zeros(T, length(f))
    phase = zeros(T, length(f))
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return (; amplitude, phase)
    kernel = build_kernel(exec, f, p, g, f_start, f_max)
    run_range!(exec, AmplitudePhaseFill(amplitude, phase, f, kernel), lo, hi)
    return (; amplitude, phase)
end

function _hphc_fd(exec, f::AbstractRange{Float64}, params, g)
    T, p = prepare_parameters(params, g)
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    h = zeros(Complex{T}, length(f), 2)
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return h
    cfac = cos(p.inclination)
    pfac = oftype(cfac, 0.5) * (one(cfac) + cfac * cfac)
    kernel = build_kernel(exec, f, p, g, f_start, f_max)
    run_range!(exec, HphcFill(h, f, kernel, pfac, cfac), lo, hi)
    return h
end

Base.@constprop :aggressive function amplitude_phase_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedBBHParameters},
        g::AlignedBBHGenerator; threaded::Bool = false,
    )
    return threaded ?
        _amplitude_phase_fd(ThreadedExecution(), f, params, g) :
        _amplitude_phase_fd(SerialExecution(), f, params, g)
end

Base.@constprop :aggressive function amplitude_phase_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedTidalParameters},
        g::IMRPhenomXAS_NRTidalv3; threaded::Bool = false,
    )
    return threaded ?
        _amplitude_phase_fd(ThreadedExecution(), f, params, g) :
        _amplitude_phase_fd(SerialExecution(), f, params, g)
end

Base.@constprop :aggressive function hphc_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedBBHParameters},
        g::AlignedBBHGenerator; threaded::Bool = false,
    )
    return threaded ?
        _hphc_fd(ThreadedExecution(), f, params, g) :
        _hphc_fd(SerialExecution(), f, params, g)
end

Base.@constprop :aggressive function hphc_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedTidalParameters},
        g::IMRPhenomXAS_NRTidalv3; threaded::Bool = false,
    )
    return threaded ?
        _hphc_fd(ThreadedExecution(), f, params, g) :
        _hphc_fd(SerialExecution(), f, params, g)
end
