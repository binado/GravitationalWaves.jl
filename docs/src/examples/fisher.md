# Fisher matrix

This example computes the expected Fisher information matrix for a GW150914-like binary black
hole observed by the LIGO Hanford (`H1`) and Livingston (`L1`) detectors using `GWInference`
and `ForwardDiff`, then visualizes the parameter correlations and marginalized confidence
ellipses.

## Signal model and Fisher matrix

We evaluate `IMRPhenomXAS` on a 4-second frequency grid from 20 to 512 Hz, weight each
detector by its bundled sensitivity curve, and compute the Fisher matrix for the intrinsic
parameters and coalescence time: $(\mathcal{M}, q, \chi_1, d_L, t_c)$.

```@example fisher
using CairoMakie
using FrequencyDomainWaveforms
using GWDetectors
using GWInference
using GWMatchedFiltering
using GWNoise
using GWSeries
using LaTeXStrings
using LinearAlgebra

CairoMakie.activate!(type = "png") # hide

θ = (;
    chirp_mass = 28.1,
    mass_ratio = 29.0 / 36.0,
    chi_1 = 0.0,
    chi_2 = 0.0,
    luminosity_distance = 410.0,
    theta_jn = 2.6,
    phase = 1.3,
    ra = 1.95,
    dec = -1.27,
    psi = 0.82,
    geocent_time = 1126259462.4,
)

params = (:chirp_mass, :mass_ratio, :chi_1, :luminosity_distance, :geocent_time)
f = 20.0:0.25:512.0
start_time = 1126259460.0
g = IMRPhenomXAS(; fmin = 20.0, fmax = 512.0)

network = (; detectors.H1, detectors.L1)
psds = (; H1 = InterpolatedPSD(sensitivities.H1), L1 = InterpolatedPSD(sensitivities.L1))
metric = NoiseMetric(psds, f)

# A small callable struct avoids capturing non-const globals in scripts and notebooks.
struct SignalModel{G, N, F, T}
    generator::G
    network::N
    frequencies::F
    start_time::T
end
function (m::SignalModel)(θ)
    return project(hphc(m.frequencies, θ, m.generator), θ, m.network; m.start_time)
end

model = SignalModel(g, network, f, start_time)
h = model(θ)

snr_h1 = optimal_snr(h[Var = At(:H1)], metric[:H1])
snr_l1 = optimal_snr(h[Var = At(:L1)], metric[:L1])
snr_net = optimal_snr(h, metric)

Γ = fisher(model, θ, metric; parameters = params)
Σ = inv(Matrix(parent(Γ)))
σ = sqrt.(diag(Σ))
R = Σ ./ (σ * σ')

# Also compare against H1 alone when it is positive definite.
model_h1 = SignalModel(g, (; detectors.H1), f, start_time)
Γ_h1 = Matrix(parent(fisher(model_h1, θ, metric[(:H1,)]; parameters = params)))
Σ_h1 = isposdef(Symmetric(Γ_h1)) ? inv(Γ_h1) : nothing

(;
    snr_h1 = round(snr_h1; digits = 1),
    snr_l1 = round(snr_l1; digits = 1),
    snr_net = round(snr_net; digits = 1),
    sigma = NamedTuple{params}(Tuple(round.(σ; sigdigits = 3))),
    has_h1_cov = !isnothing(Σ_h1),
)
```

## Correlation matrix

Chirp mass $\mathcal{M}$, mass ratio $q$, and aligned spin $\chi_1$ are strongly correlated
because all three shape the inspiral phase evolution.

```@example fisher
labels = [L"\mathcal{M}", L"q", L"\chi_1", L"d_L", L"\Delta t_c"]
n = length(params)

fig_corr = Figure(size = (560, 480))
ax_corr = Axis(
    fig_corr[1, 1];
    xticks = (1:n, labels),
    yticks = (1:n, labels),
    yreversed = true,
    aspect = DataAspect(),
    title = "Fisher correlation matrix (H1 + L1)",
)
hm = heatmap!(ax_corr, 1:n, 1:n, R; colorrange = (-1, 1), colormap = :RdBu)
for i in 1:n, j in 1:n
    val = R[i, j]
    text!(
        ax_corr,
        j,
        i;
        text = string(round(val; digits = 2)),
        align = (:center, :center),
        color = abs(val) > 0.65 ? :white : :black,
        fontsize = 13,
    )
end
Colorbar(fig_corr[1, 2], hm; label = "Correlation")
fig_corr
```

## Marginalized confidence ellipses

The corner plot shows 1D Gaussian marginals along the diagonal and 68% ($\Delta\chi^2 = 2.30$)
and 95% ($\Delta\chi^2 = 6.18$) confidence ellipses in the lower triangle. Coalescence time is
shown as an offset $\Delta t_c$ in milliseconds.

```@example fisher
# Display Δt_c in milliseconds relative to the fiducial geocent_time.
scales = [1.0, 1.0, 1.0, 1.0, 1.0e3]
centers = [θ.chirp_mass, θ.mass_ratio, θ.chi_1, θ.luminosity_distance, 0.0]
axis_labels = [
    L"\mathcal{M}\;(M_\odot)",
    L"q",
    L"\chi_1",
    L"d_L\;\mathrm{(Mpc)}",
    L"\Delta t_c\;\mathrm{(ms)}",
]

D = Diagonal(scales)
Σ_plot = D * Σ * D
σ_plot = sqrt.(diag(Σ_plot))
Σ_h1_plot = isnothing(Σ_h1) ? nothing : D * Σ_h1 * D

function ellipse_points(μ, C, level; npts = 120)
    eig = eigen(Symmetric(C))
    angles = range(0, 2π; length = npts)
    unit = vcat(cos.(angles)', sin.(angles)')
    radii = sqrt(level) .* sqrt.(max.(eig.values, 0.0))
    pts = μ .+ eig.vectors * (Diagonal(radii) * unit)
    return pts[1, :], pts[2, :]
end

fig_corner = Figure(size = (900, 840))
for i in 1:n, j in 1:i
    ax = Axis(
        fig_corner[i, j];
        xticks = LinearTicks(3),
        yticks = LinearTicks(3),
        xlabel = i == n ? axis_labels[j] : "",
        ylabel = (j == 1 && i > 1) ? axis_labels[i] : "",
        xticklabelsvisible = i == n,
        yticklabelsvisible = j == 1 && i > 1,
    )
    if i == j
        xs = range(centers[i] - 3.5 * σ_plot[i], centers[i] + 3.5 * σ_plot[i]; length = 150)
        ys = exp.(-0.5 .* ((xs .- centers[i]) ./ σ_plot[i]) .^ 2) ./ (sqrt(2π) * σ_plot[i])
        if !isnothing(Σ_h1_plot)
            σ1 = sqrt(Σ_h1_plot[i, i])
            y1 = exp.(-0.5 .* ((xs .- centers[i]) ./ σ1) .^ 2) ./ (sqrt(2π) * σ1)
            lines!(ax, xs, y1; color = :gray45, linestyle = :dash, linewidth = 1.5)
        end
        band!(ax, xs, zero.(ys), ys; color = (:steelblue, 0.25))
        lines!(ax, xs, ys; color = :steelblue, linewidth = 2)
        vlines!(ax, [centers[i]]; color = :black, linestyle = :dot)
        hideydecorations!(ax)
    else
        μ2 = [centers[j], centers[i]]
        C2 = Σ_plot[[j, i], [j, i]]
        if !isnothing(Σ_h1_plot)
            x1, y1 = ellipse_points(μ2, Σ_h1_plot[[j, i], [j, i]], 2.30)
            lines!(ax, x1, y1; color = :gray45, linestyle = :dash, linewidth = 1.2)
        end
        x95, y95 = ellipse_points(μ2, C2, 6.18)
        x68, y68 = ellipse_points(μ2, C2, 2.30)
        poly!(ax, Point2f.(x95, y95); color = (:steelblue, 0.18), strokecolor = :steelblue, strokewidth = 1.0)
        poly!(ax, Point2f.(x68, y68); color = (:steelblue, 0.38), strokecolor = :steelblue, strokewidth = 1.5)
        scatter!(ax, [centers[j]], [centers[i]]; color = :black, markersize = 5)
    end
end

Legend(
    fig_corner[1, 3:n],
    [
        PolyElement(; color = (:steelblue, 0.38), strokecolor = :steelblue, strokewidth = 1.5),
        PolyElement(; color = (:steelblue, 0.18), strokecolor = :steelblue, strokewidth = 1.0),
        LineElement(; color = :gray45, linestyle = :dash, linewidth = 1.5),
    ],
    ["H1 + L1 (68%)", "H1 + L1 (95%)", "H1 only (68%)"];
    framevisible = false,
)

fig_corner
```
