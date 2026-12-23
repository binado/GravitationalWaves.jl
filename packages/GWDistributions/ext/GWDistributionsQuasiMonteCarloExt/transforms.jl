# Keep coordinates strictly inside (0, 1), so that unbounded laws stay finite when a net
# contains 0 or 1.
_interior(u::Real) = clamp(u, eps(Float64), 1 - eps(Float64))

GWDistributions.unit_transform(
    law::UnivariateDistribution,
    U::AbstractMatrix{<:Real},
) = quantile.(Ref(law), _interior.(U))

function GWDistributions.unit_transform(
    law::Distributions.AbstractMvNormal,
    U::AbstractMatrix{<:Real},
)
    z = quantile.(Normal(), _interior.(U))
    return Distributions.unwhiten(cov(law), z) .+ mean(law)
end

GWDistributions.unit_transform(law::MvLogNormal, U::AbstractMatrix{<:Real}) = exp.(
    GWDistributions.unit_transform(law.normal, U),
)

_transform_components(laws, U::AbstractMatrix{<:Real}) = reduce(
    vcat,
    [GWDistributions.unit_transform(law, U[j:j, :]) for (j, law) in enumerate(laws)],
)

GWDistributions.unit_transform(
    law::Product,
    U::AbstractMatrix{<:Real},
) = _transform_components(law.v, U)
# `product_distribution` returns this type or `Product`, depending on how it is called.
GWDistributions.unit_transform(
    law::Distributions.VectorOfUnivariateDistribution,
    U::AbstractMatrix{<:Real},
) = _transform_components(law.dists, U)

# The ordered pairs draw the larger mass from its marginal, then the smaller one from its
# conditional law given the larger.
function GWDistributions.unit_transform(
    law::OrderedUniformSourceMassPair,
    U::AbstractMatrix{<:Real},
)
    primary = MaxOfTwoUniforms(law.low, law.high - law.low)
    m1 = quantile.(Ref(primary), U[1, :])
    m2 = @. law.low + (m1 - law.low) * U[2, :]
    return stack((m1, m2); dims = 1)
end

function GWDistributions.unit_transform(
    law::OrderedGaussianMassPair,
    U::AbstractMatrix{<:Real},
)
    component = Normal(law.μ, law.σ)
    # CDF values of the larger and the smaller mass.
    s1 = sqrt.(_interior.(U[1, :]))
    s2 = _interior.(U[2, :]) .* s1
    m1 = quantile.(Ref(component), s1)
    # `quantile` can lose monotonicity to rounding when `s2` is within a few ulps of `s1`.
    m2 = min.(m1, quantile.(Ref(component), s2))
    return stack((m1, m2); dims = 1)
end
