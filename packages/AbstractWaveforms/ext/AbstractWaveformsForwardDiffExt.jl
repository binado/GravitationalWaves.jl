module AbstractWaveformsForwardDiffExt

using AbstractWaveforms, ForwardDiff

function AbstractWaveforms.column_rfft(
    a::AbstractMatrix{ForwardDiff.Dual{Tag, V, N}},
) where {Tag, V, N}
    values = AbstractWaveforms.column_rfft(ForwardDiff.value.(a))
    partials = ntuple(N) do k
        AbstractWaveforms.column_rfft(map(x -> ForwardDiff.partials(x)[k], a))
    end
    output = map(eachindex(values)) do i
        re = ForwardDiff.Dual{Tag}(real(values[i]), ntuple(k -> real(partials[k][i]), N))
        im = ForwardDiff.Dual{Tag}(imag(values[i]), ntuple(k -> imag(partials[k][i]), N))
        complex(re, im)
    end
    return reshape(output, size(values))
end

# The inverse is linear in the spectrum: transform the primal and each partial direction alike.
function AbstractWaveforms.column_irfft(
    a::AbstractMatrix{Complex{ForwardDiff.Dual{Tag, V, N}}},
    n::Integer,
) where {Tag, V, N}
    values = AbstractWaveforms.column_irfft(
        complex.(ForwardDiff.value.(real.(a)), ForwardDiff.value.(imag.(a))),
        n,
    )
    partials = ntuple(N) do k
        AbstractWaveforms.column_irfft(
            complex.(
                ForwardDiff.partials.(real.(a), k),
                ForwardDiff.partials.(imag.(a), k),
            ),
            n,
        )
    end
    output = map(eachindex(values)) do i
        ForwardDiff.Dual{Tag}(values[i], ntuple(k -> partials[k][i], N))
    end
    return reshape(output, size(values))
end

end
