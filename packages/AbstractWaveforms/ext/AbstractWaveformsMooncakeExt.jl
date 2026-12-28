module AbstractWaveformsMooncakeExt

using AbstractWaveforms, AbstractFFTs, ChainRulesCore
using Mooncake: @is_primitive, CoDual, MinimalCtx, Mooncake, NoRData, primal, tangent

@is_primitive MinimalCtx Tuple{typeof(AbstractWaveforms.column_rfft), Array{P}} where {P <:
    Union{Float32, Float64}}

function Mooncake.rrule!!(
    ::CoDual{typeof(AbstractWaveforms.column_rfft)},
    x::CoDual{<:Array{P}},
) where {P <: Union{Float32, Float64}}
    y, fft_pullback = ChainRulesCore.rrule(AbstractFFTs.rfft, primal(x), 1)
    dy = zero(y)
    dx = tangent(x)
    function pullback(::NoRData)
        # Reuse AbstractFFTs' rule, including odd/even real-FFT endpoint weights.
        _, da, _ = fft_pullback(dy)
        dx .+= ChainRulesCore.unthunk(da)
        return NoRData(), NoRData()
    end
    return CoDual(y, dy), pullback
end

@is_primitive MinimalCtx Tuple{
    typeof(AbstractWaveforms.column_irfft),
    Array{Complex{P}},
    Int,
} where {P <: Union{Float32, Float64}}

function Mooncake.rrule!!(
    ::CoDual{typeof(AbstractWaveforms.column_irfft)},
    x::CoDual{<:Array{Complex{P}}},
    n::CoDual{Int},
) where {P <: Union{Float32, Float64}}
    y, ifft_pullback = ChainRulesCore.rrule(AbstractFFTs.irfft, primal(x), primal(n), 1)
    dy = zero(y)
    dx = tangent(x)
    function pullback(::NoRData)
        # Reuse AbstractFFTs' rule, including the doubled interior bins of the one-sided spectrum.
        _, da, _, _ = ifft_pullback(dy)
        dx .+= ChainRulesCore.unthunk(da)
        return NoRData(), NoRData(), NoRData()
    end
    return CoDual(y, dy), pullback
end

end
