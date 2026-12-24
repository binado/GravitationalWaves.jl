# Frequency-domain waveforms

This example evaluates the aligned-spin `IMRPhenomXAS` model on a uniform frequency grid for a
GW150914-like binary black hole and plots both the strain amplitude and the real part of the
plus and cross polarizations.

## Generating the polarizations

`hphc` returns a `GWSeries.FrequencySeries` with channels `(:plus, :cross)`. Slice it with
interval indexing (`𝑓 = 20 .. 512`) to restrict attention to the active frequency band while
retaining the frequency metadata.

```@example fd_waveforms
using CairoMakie
using FrequencyDomainWaveforms
using GWSeries
using LaTeXStrings

CairoMakie.activate!(type = "png") # hide

params = (;
    mass_1 = 36.0,
    mass_2 = 29.0,
    chi_1 = 0.2,
    chi_2 = -0.1,
    luminosity_distance = 410.0,
    theta_jn = 0.6,
    phase = 0.4,
)

generator = IMRPhenomXAS(; fmin = 20.0, fmax = 1024.0)
f = 0.0:0.25:1024.0
H = hphc(f, params, generator)

band = H[𝑓 = 20 .. 512]
zoom = H[𝑓 = 20 .. 100]

(;
    approximant = approximant(generator),
    n_bins = size(H, 1),
    peak_strain = maximum(abs, parent(band)),
)
```

## Plotting amplitude and phase oscillations

The amplitude drops as $f^{-7/3}$ during the inspiral before flattening through the merger
and decaying exponentially in the ringdown. The zoomed real part shows the chirping oscillation
and the $\pi/2$ phase offset between $\tilde{h}_+$ and $\tilde{h}_\times$.

```@example fd_waveforms
f_band = frequencies(band)
hp_mag = abs.(parent(band)[:, 1])
hc_mag = abs.(parent(band)[:, 2])
mask_p = hp_mag .> 0
mask_c = hc_mag .> 0

f_zoom = frequencies(zoom)
hp_re = real.(parent(zoom)[:, 1])
hc_re = real.(parent(zoom)[:, 2])

fig = Figure(size = (920, 380))

ax1 = Axis(
    fig[1, 1];
    xlabel = L"f\;\mathrm{(Hz)}",
    ylabel = L"|\tilde{h}(f)|\;\mathrm{(Hz^{-1})}",
    xscale = log10,
    yscale = log10,
    title = "IMRPhenomXAS amplitude",
)
lines!(ax1, f_band[mask_p], hp_mag[mask_p]; label = L"h_+")
lines!(ax1, f_band[mask_c], hc_mag[mask_c]; linestyle = :dash, label = L"h_\times")

ax2 = Axis(
    fig[1, 2];
    xlabel = L"f\;\mathrm{(Hz)}",
    ylabel = L"\mathrm{Re}\,\tilde{h}(f)\;\mathrm{(Hz^{-1})}",
    title = "Inspiral oscillations (20–100 Hz)",
)
lines!(ax2, f_zoom, hp_re; label = L"h_+")
lines!(ax2, f_zoom, hc_re; linestyle = :dash, label = L"h_\times")

Legend(fig[2, 1:2], ax1; orientation = :horizontal, framevisible = false)
fig
```

For quick interactive inspection, `GWSeries` also extends `Makie.lines` directly:
`lines(band; representation = :magnitude)` and `lines(zoom; representation = :real)` plot
both channels with automatic labels and legends.
