module GWDistributionsQuasiMonteCarloExt

using Distributions
using GWDistributions
using GWDistributions: OrderedGaussianMassPair, OrderedUniformSourceMassPair, Population
import QuasiMonteCarlo

include("transforms.jl")

_check_count(::QuasiMonteCarlo.SamplingAlgorithm, n::Integer) = n > 0 ||
    throw(ArgumentError("n must be positive, got $n"))
_check_count(::QuasiMonteCarlo.SobolSample, n::Integer) = n > 0 && ispow2(n) ||
    throw(ArgumentError("n must be a positive power of two for SobolSample, got $n"))

function _transform_block(law::Distribution, U::AbstractMatrix{<:Real})
    block = GWDistributions.unit_transform(law, U)
    size(block) == size(U) ||
        throw(DimensionMismatch(
            "unit_transform for $(typeof(law)) returned size $(size(block)), expected $(size(U))",
        ))
    # Match the sample storage used by Distributions.rand even when the cube is Float64.
    T = law isa ContinuousDistribution ? float(eltype(law)) : eltype(law)
    return convert(Matrix{T}, block)
end

"""
    QuasiMonteCarlo.sample(n::Integer, pop::Population, alg::SamplingAlgorithm) -> StructVector

Draw `n` events from `pop` with the quasi-Monte Carlo algorithm `alg`. The result has the
same type and fields as `rand(pop, n)`.

One set of points in the unit hypercube is generated per call. Entries take consecutive
coordinates in order, `length(law)` each, and map them with
[`unit_transform`](@ref GWDistributions.unit_transform).

An `ArgumentError` is thrown unless `n` is positive and, for `SobolSample`, a power of two. A
joint law without a `unit_transform` method throws a `MethodError`, and a transform that
returns the wrong size throws a `DimensionMismatch`.
"""
function QuasiMonteCarlo.sample(
    n::Integer,
    pop::Population,
    alg::QuasiMonteCarlo.SamplingAlgorithm,
)
    _check_count(alg, n)
    laws = GWDistributions._laws(pop)
    U = QuasiMonteCarlo.sample(Int(n), length(pop), alg)
    dims = length.(laws)
    stops = cumsum(dims)
    rows = range.(stops .- dims .+ 1, stops)
    blocks = _transform_block.(laws, view.(Ref(U), rows, :))
    return GWDistributions._batch(pop, map(_columns, laws, blocks))
end

_columns(d::Distribution, x) = GWDistributions._matrix_columns(
    GWDistributions.colnames(d),
    x,
)
_columns(::UnivariateDistribution, x) = (vec(x),)
end # module
