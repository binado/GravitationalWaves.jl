# Time-domain waveforms

This example evaluates the aligned-spin higher-mode model `IMRPhenomTHM` on a peak-relative
time grid for an inclined, asymmetric binary black hole and plots the plus and cross
polarizations through inspiral, merger, and ringdown.

## Generating the polarizations

`IMRPhenomTHM` includes the $(2, \pm 2)$, $(2, \pm 1)$, $(3, \pm 3)$, $(4, \pm 4)$, and
$(5, \pm 5)$ harmonics. Evaluating `polarizations(t, params, generator)` returns a
matrix with the plus and cross polarizations as columns, at times relative to the peak at $t = 0$.

```@example td_waveforms
using AbstractWaveforms: approximant
using CairoMakie
using LaTeXStrings
using PhenomWaveforms

CairoMakie.activate!(type = "png") # hide

params = (;
    mass_1 = 36.0,
    mass_2 = 24.0,
    chi_1 = 0.2,
    chi_2 = -0.1,
    luminosity_distance = 410.0,
    theta_jn = π / 3,
    phase = 0.4,
)

generator = IMRPhenomTHM(; fmin = 20.0, fref = 20.0)
t = -0.6:(1 / 4096):0.04
H = polarizations(t, params, generator)

(;
    approximant = approximant(generator),
    n_samples = size(H, 1),
    peak_strain = maximum(abs, H),
)
```

## Plotting inspiral, merger, and ringdown

The merger peak is at $t = 0$. The asymmetry and inclination excite odd-$m$ modes, gently modulating the waveform envelope ahead
of the merger.

```@example td_waveforms
hp, hc = eachcol(H)

full_mask = -0.5 .<= t .<= 0.03
zoom_mask = -0.08 .<= t .<= 0.025

fig = Figure(size = (920, 380))

ax1 = Axis(
    fig[1, 1];
    xlabel = L"t - t_c\;\mathrm{(s)}",
    ylabel = L"h(t)",
    title = "IMRPhenomTHM full signal",
)
lines!(ax1, t[full_mask], hp[full_mask]; label = L"h_+")
lines!(ax1, t[full_mask], hc[full_mask]; linestyle = :dash, label = L"h_\times")

ax2 = Axis(
    fig[1, 2];
    xlabel = L"t - t_c\;\mathrm{(s)}",
    ylabel = L"h(t)",
    title = "Merger and ringdown",
)
vlines!(ax2, [0.0]; color = :gray, linestyle = :dot)
lines!(ax2, t[zoom_mask], hp[zoom_mask]; label = L"h_+")
lines!(ax2, t[zoom_mask], hc[zoom_mask]; linestyle = :dash, label = L"h_\times")

Legend(fig[2, 1:2], ax1; orientation = :horizontal, framevisible = false)
fig
```
