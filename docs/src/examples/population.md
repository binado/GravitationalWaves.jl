# Populations

This example builds a binary black hole population using `GWDistributions`, draws a synthetic
catalogue of events, and compares the empirical sample distributions against their analytic
densities.

## Building and sampling the population

We combine a broken-power-law plus two-Gaussian-peaks mass model (`DefaultBBHMassPair`),
isotropic aligned spins (`AlignedSpinChiSimple`), isotropic inclination (`UniformCosine`),
and a `MadauDickinson` redshift distribution merged with `extrinsic(z_dist)`.

```@example population
using CairoMakie
using Distributions
using GWDistributions
using Hubble: FlatLCDM
using LaTeXStrings
using Random
using Statistics

CairoMakie.activate!(type = "png") # hide

masses = DefaultBBHMassPair(;
    α₁ = 1.5,
    α₂ = 4.0,
    m_break = 35.0,
    μ₁ = 10.0,
    σ₁ = 2.0,
    μ₂ = 35.0,
    σ₂ = 6.0,
    m₁_low = 5.0,
    δm₁ = 4.0,
    λ₀ = 0.55,
    λ₁ = 0.25,
    βq = 1.2,
    m₂_low = 4.0,
    δm₂ = 3.0,
    m_high = 100.0,
)
spin = AlignedSpinChiSimple(; a_max = 0.8)
rate = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
z_dist = RedshiftDistribution(rate, FlatLCDM(67.66, 0.30966); maximum_redshift = 10.0)

intrinsic = Population(masses; chi_1 = spin, chi_2 = spin, theta_jn = UniformCosine())
pop = merge(intrinsic, extrinsic(z_dist))

events = rand(Xoshiro(42), pop, 20_000)

(;
    n_events = length(events),
    columns = colnames(pop),
    mergers_per_year = round(observer_merger_rate(z_dist) * JULIAN_YEAR_SEC; digits = 1),
    mean_m1 = round(mean(events.source_frame_mass_1); digits = 2),
    median_z = round(median(events.redshift); digits = 2),
)
```

## Comparing draws to analytic densities

Each marginal histogram matches its analytic probability density. In the mass-pair panel,
the samples respect the ordering constraint $m_2 \le m_1$ and the secondary mass taper above
$m_{2,\mathrm{low}} = 4\,M_\odot$. Because `AlignedSpinChiSimple` has an integrable
logarithmic singularity at $\chi_1 = 0$, we evaluate its analytic curve away from exact zero.

```@example population
m1_grid = range(5.0, 80.0; length = 400)
z_grid = range(0.0, 10.0; length = 400)
χ_neg = range(-0.8, -0.01; length = 150)
χ_pos = range(0.01, 0.8; length = 150)

fig = Figure(size = (920, 720))

ax_m1 = Axis(
    fig[1, 1];
    xlabel = L"m_1\;(M_\odot)",
    ylabel = L"p(m_1)",
    title = "Primary source-frame mass",
)
hist!(ax_m1, events.source_frame_mass_1; bins = 50, normalization = :pdf, color = (:steelblue, 0.6))
lines!(ax_m1, m1_grid, pdf.(Ref(masses.primary), m1_grid); color = :black, linewidth = 2)
xlims!(ax_m1, 5.0, 80.0)

ax_pair = Axis(
    fig[1, 2];
    xlabel = L"m_1\;(M_\odot)",
    ylabel = L"m_2\;(M_\odot)",
    title = "Joint mass draws (first 3,000 events)",
)
scatter!(
    ax_pair,
    events.source_frame_mass_1[1:3000],
    events.source_frame_mass_2[1:3000];
    markersize = 3,
    color = (:steelblue, 0.25),
)
lines!(ax_pair, [4.0, 80.0], [4.0, 80.0]; color = :black, linestyle = :dash)
xlims!(ax_pair, 4.0, 80.0)
ylims!(ax_pair, 4.0, 80.0)

ax_z = Axis(
    fig[2, 1];
    xlabel = L"z",
    ylabel = L"p(z)",
    title = "Redshift distribution (Madau–Dickinson)",
)
hist!(ax_z, events.redshift; bins = 50, normalization = :pdf, color = (:darkorange, 0.6))
lines!(ax_z, z_grid, pdf.(Ref(z_dist), z_grid); color = :black, linewidth = 2)

ax_chi = Axis(
    fig[2, 2];
    xlabel = L"\chi_1",
    ylabel = L"p(\chi_1)",
    title = "Aligned spin component",
)
hist!(ax_chi, events.chi_1; bins = 50, normalization = :pdf, color = (:seagreen, 0.6))
lines!(ax_chi, χ_neg, pdf.(Ref(spin), χ_neg); color = :black, linewidth = 2)
lines!(ax_chi, χ_pos, pdf.(Ref(spin), χ_pos); color = :black, linewidth = 2)
ylims!(ax_chi, 0.0, 3.5)

fig
```
