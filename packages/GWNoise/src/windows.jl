"""
    AbstractWindow

Weight of a data segment before its Fourier transform, as a function of the elapsed fraction
of the segment. Call `window(x)` for one weight and broadcast it to sample a segment of `n`
points:

```julia
weights = HannWindow().((0:(n - 1)) ./ n)
```

The weight is zero outside `0 <= x < 1`, so contiguous segments never share an instant.
Weights are not normalized: divide a power spectrum by the mean of `abs2.(weights)`.

Windows are [`TophatWindow`](@ref), [`HannWindow`](@ref) and [`SineWindow`](@ref). A new
window defines `GWNoise.window_weight(window, x)` for `0 <= x < 1`.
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
    window_weight(window::AbstractWindow, x)

Weight of `window` at a floating-point `x` in `0 <= x < 1`. Define it for a new window; call
`window(x)` to evaluate one.
"""
window_weight(::TophatWindow, x) = one(x)
window_weight(::HannWindow, x) = sinpi(x)^2
window_weight(::SineWindow, x) = sinpi(x)

function (window::AbstractWindow)(x::Real)
    x = float(x)
    return 0 <= x < 1 ? window_weight(window, x) : zero(x)
end

Base.broadcastable(window::AbstractWindow) = Ref(window)
