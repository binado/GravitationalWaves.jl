module AbstractWaveformsMooncakeExt

using AbstractWaveforms, AbstractFFTs, ChainRulesCore
using Mooncake: @is_primitive, CoDual, MinimalCtx, Mooncake, NoRData, primal, tangent

@is_primitive MinimalCtx Tuple{
    typeof(AbstractWaveforms.scaled_rfft),
    Array{P},
    P,
} where {P <: Union{Float32, Float64}}

function Mooncake.rrule!!(
    ::CoDual{typeof(AbstractWaveforms.scaled_rfft)},
    x::CoDual{<:Array{P}},
    dt::CoDual{P},
) where {P <: Union{Float32, Float64}}
    a, scale = primal(x), primal(dt)
    raw, fft_pullback = ChainRulesCore.rrule(AbstractFFTs.rfft, a, 1)
    y = raw .* scale
    dy = zero(y)
    dx = tangent(x)
    function pullback(::NoRData)
        # Reuse AbstractFFTs' rule, including odd/even real-FFT endpoint weights.
        _, da, _ = fft_pullback(dy .* scale)
        dx .+= ChainRulesCore.unthunk(da)
        dscale = sum(real, conj.(dy) .* raw)
        return NoRData(), NoRData(), dscale
    end
    return CoDual(y, dy), pullback
end

@is_primitive MinimalCtx Tuple{
    typeof(AbstractWaveforms.scaled_irfft),
    Array{Complex{P}},
    Int,
    P,
} where {P <: Union{Float32, Float64}}

function Mooncake.rrule!!(
    ::CoDual{typeof(AbstractWaveforms.scaled_irfft)},
    x::CoDual{<:Array{Complex{P}}},
    n::CoDual{Int},
    s::CoDual{P},
) where {P <: Union{Float32, Float64}}
    a, len, scale = primal(x), primal(n), primal(s)
    raw, ifft_pullback = ChainRulesCore.rrule(AbstractFFTs.irfft, a, len, 1)
    y = raw .* scale
    dy = zero(y)
    dx = tangent(x)
    function pullback(::NoRData)
        # Reuse AbstractFFTs' rule, including the doubled interior bins of the one-sided spectrum.
        _, da, _, _ = ifft_pullback(dy .* scale)
        dx .+= ChainRulesCore.unthunk(da)
        dscale = sum(dy .* raw)
        return NoRData(), NoRData(), NoRData(), dscale
    end
    return CoDual(y, dy), pullback
end

end
