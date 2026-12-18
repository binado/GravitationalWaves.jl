module GWSeriesForwardDiffExt

using GWSeries, ForwardDiff

function GWSeries.physical_rfft(
    a::AbstractVecOrMat{ForwardDiff.Dual{Tag, V, N}},
    dt::Real,
) where {Tag, V, N}
    values = GWSeries.physical_rfft(ForwardDiff.value.(a), dt)
    partials = ntuple(N) do k
        GWSeries.physical_rfft(map(x -> ForwardDiff.partials(x)[k], a), dt)
    end
    output = map(eachindex(values)) do i
        re = ForwardDiff.Dual{Tag}(real(values[i]), ntuple(k -> real(partials[k][i]), N))
        im = ForwardDiff.Dual{Tag}(imag(values[i]), ntuple(k -> imag(partials[k][i]), N))
        complex(re, im)
    end
    return reshape(output, size(values))
end

# The inverse is linear in the spectrum: transform the primal and each partial direction alike.
function GWSeries.physical_irfft(
    a::AbstractVecOrMat{Complex{ForwardDiff.Dual{Tag, V, N}}},
    n::Integer,
    scale::Real,
) where {Tag, V, N}
    values = GWSeries.physical_irfft(
        complex.(ForwardDiff.value.(real.(a)), ForwardDiff.value.(imag.(a))),
        n,
        scale,
    )
    partials = ntuple(N) do k
        GWSeries.physical_irfft(
            complex.(
                ForwardDiff.partials.(real.(a), k),
                ForwardDiff.partials.(imag.(a), k),
            ),
            n,
            scale,
        )
    end
    output = map(eachindex(values)) do i
        ForwardDiff.Dual{Tag}(values[i], ntuple(k -> partials[k][i], N))
    end
    return reshape(output, size(values))
end

end
