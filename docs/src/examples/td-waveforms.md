# Time-domain waveforms

This example evaluates the aligned-spin higher-mode model `IMRPhenomTHM` on a peak-relative
time grid for an inclined, asymmetric binary black hole and plots the plus and cross
polarizations through inspiral, merger, and ringdown.

## Generating the polarizations

`IMRPhenomTHM` includes the $(2, \pm 2)$, $(2, \pm 1)$, $(3, \pm 3)$, $(4, \pm 4)$, and
$(5, \pm 5)$ harmonics. Evaluating `hphc(t, params, generator)` returns a
`GWSeries.TimeSeries` whose `times(H)` coordinate is measured relative to the peak at $t = 0$.

```@example td_waveforms
using AbstractWaveforms: approximant
using CairoMakie
using GWSeries
using LaTeXStrings
using TimeDomainWaveforms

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
H = hphc(t, params, generator)

(;
    approximant = approximant(generator),
    n_samples = size(H, 1),
    peak_strain = maximum(abs, parent(H)),
)
```

## Plotting inspiral, merger, and ringdown

We plot directly against `times(H)` so the merger peak stays centered at $t = 0$ (whereas
`GWSeries`'s default `lines(H)` recipe shifts the horizontal axis to start at zero). The
asymmetry and inclination excite odd-$m$ modes, gently modulating the waveform envelope ahead
of the merger.

```@example td_waveforms
ts = times(H)
hp = parent(H)[:, 1]
hc = parent(H)[:, 2]

full_mask = -0.5 .<= ts .<= 0.03
zoom_mask = -0.08 .<= ts .<= 0.025

fig = Figure(size = (920, 380))

ax1 = Axis(
    fig[1, 1];
    xlabel = L"t - t_c\;\mathrm{(s)}",
    ylabel = L"h(t)",
    title = "IMRPhenomTHM full signal",
)
lines!(ax1, ts[full_mask], hp[full_mask]; label = L"h_+")
lines!(ax1, ts[full_mask], hc[full_mask]; linestyle = :dash, label = L"h_\times")

ax2 = Axis(
    fig[1, 2];
    xlabel = L"t - t_c\;\mathrm{(s)}",
    ylabel = L"h(t)",
    title = "Merger and ringdown",
)
vlines!(ax2, [0.0]; color = :gray, linestyle = :dot)
lines!(ax2, ts[zoom_mask], hp[zoom_mask]; label = L"h_+")
lines!(ax2, ts[zoom_mask], hc[zoom_mask]; linestyle = :dash, label = L"h_\times")

Legend(fig[2, 1:2], ax1; orientation = :horizontal, framevisible = false)
fig
```
