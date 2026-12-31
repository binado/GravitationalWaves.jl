"""
    AbstractWindow

Weight of a time series before its Fourier transform, as a function of the elapsed fraction
`x` of its duration. Call `window(x)` for one weight and broadcast it to sample `n` points:

```julia
weights = HannWindow().((0:(n - 1)) ./ n)
```

The weight is zero outside `0 <= x < 1`, so contiguous segments never share an instant.
Weights are not normalized: divide a power spectrum by the mean of `abs2.(weights)`.

Windows are [`TophatWindow`](@ref), [`HannWindow`](@ref), [`SineWindow`](@ref) and
[`PlanckWindow`](@ref). A new window defines `AbstractWaveforms.window_weight(window, x)` for
`0 <= x < 1`.
"""
abstract type AbstractWindow end

"""
    TophatWindow()

Rectangular [`AbstractWindow`](@ref), equal to one over the segment.
"""
struct TophatWindow <: AbstractWindow end

"""
    HannWindow()

Hann [`AbstractWindow`](@ref), `sin(πx)^2`. Copies that overlap by half add up to one, but
their squares ripple between 1/2 and 1.
"""
struct HannWindow <: AbstractWindow end

"""
    SineWindow()

Sine [`AbstractWindow`](@ref), `sin(πx)`, the square root of [`HannWindow`](@ref). The squares
of copies that overlap by half add up to one, so their average power weights time evenly.
"""
struct SineWindow <: AbstractWindow end

"""
    PlanckWindow(start_width, end_width)

Planck-taper [`AbstractWindow`](@ref), equal to one between two smooth transitions. The widths
are fractions of the duration and add up to at most one; zero disables an edge.
"""
struct PlanckWindow{T <: AbstractFloat} <: AbstractWindow
    start_width::T
    end_width::T

    function PlanckWindow(start_width::Real, end_width::Real)
        a, b = float.(promote(start_width, end_width))
        isfinite(a) && isfinite(b) && a >= 0 && b >= 0 ||
            throw(ArgumentError("window widths must be finite and nonnegative"))
        a + b <= 1 || throw(ArgumentError("window widths must add up to at most one"))
        return new{typeof(a)}(a, b)
    end
end

"""
    window_weight(window::AbstractWindow, x)

Weight of `window` at a floating-point `x` in `0 <= x < 1`. Define it for a new window; call
`window(x)` to evaluate one.
"""
window_weight(::TophatWindow, x) = one(x)
window_weight(::HannWindow, x) = sinpi(x)^2
window_weight(::SineWindow, x) = sinpi(x)
window_weight(w::PlanckWindow, x) = planck_edge(x, w.start_width) *
    planck_edge(1 - x, w.end_width)

# Weight at a distance `x` from an edge whose transition has the given width.
planck_edge(x, width) = iszero(width) ? one(x / one(width)) : planck_transition(x / width)

# Rising Planck transition, with endpoint guards and an overflow-safe logistic.
function planck_transition(x)
    x <= 0 && return zero(x)
    x >= 1 && return one(x)
    z = inv(x) - inv(one(x) - x)
    if z > 0
        e = exp(-z)
        return e / (one(e) + e)
    end
    return inv(one(z) + exp(z))
end

function (window::AbstractWindow)(x::Real)
    x = float(x)
    inside = 0 <= x < 1
    weight = window_weight(window, inside ? x : zero(x))
    return inside ? weight : zero(weight)
end

Base.broadcastable(window::AbstractWindow) = Ref(window)
