# Detector PSDs and noise

This example compares bundled detector amplitude spectral densities (ASDs) from `GWNoise` and
`GWDetectors`, samples stationary Gaussian noise in the frequency domain, verifies the ensemble
variance against the target PSD, and transforms a realization to the time domain.

## Comparing curves and sampling noise

An `InterpolatedPSD` is callable (`curve(f)` or `curve.(f)`). The bundled curves do not cover
DC, so on a full `rfft` grid evaluate only the bins inside the analysis band and set the
rest, including DC and Nyquist, to zero. `GaussianNoise` then draws complex coefficients satisfying
$\mathbb{E}[|\tilde{n}(f)|^2] = S_n(f) / (2\Delta f)$ in the physical `dt * rfft` convention.

```@example noise_psd
using CairoMakie
using FFTW
using GWDetectors
using GWNoise
using LaTeXStrings
using Random
using Statistics

CairoMakie.activate!(type = "png") # hide

rng = Xoshiro(42)
ntimes = 4096
df = 0.25
f = range(0.0; step = df, length = ntimes ÷ 2 + 1)

h1_curve = InterpolatedPSD(sensitivities.H1)
S = [20.0 <= x < last(f) ? h1_curve(x) : 0.0 for x in f]
noise = GaussianNoise(S, df)

n1 = rand(rng, noise)

n_draws = 200
buf = similar(n1)
power_sum = zeros(length(f))
for _ in 1:n_draws
    rand!(rng, noise, buf)
    power_sum .+= abs2.(buf)
end
rms_asd = sqrt.(2 * df .* (power_sum ./ n_draws))
single_asd = sqrt.(2 * df) .* abs.(n1)

dt = 1 / (ntimes * df)
n_td = irfft(n1, ntimes) ./ dt

active = S .> 0
ratio = mean(rms_asd[active] ./ sqrt.(S[active]))
(; n_draws, active_bins = count(active), mean_asd_ratio = round(ratio; digits = 3))
```

## Plotting sensitivities and realizations

The top panel compares representative second- and third-generation detector curves. The bottom
panels show a single H1 frequency-domain draw alongside the 200-draw RMS ASD and theoretical
$\sqrt{S_n(f)}$, plus the corresponding 4-second time-domain strain realization.

```@example noise_psd
detector_curves = [
    ("H1 (A+)", sensitivities.H1),
    ("V1 (O5)", sensitivities.V1),
    ("K1 (KAGRA)", sensitivities.K1),
    ("E1 (ET-D)", sensitivities.E1),
    ("C1 (CE)", sensitivities.C1),
]
f_plot = 10 .^ range(log10(2.0), log10(4000.0); length = 500)

fig = Figure(size = (920, 720))

ax_asd = Axis(
    fig[1, 1:2];
    xlabel = L"f\;\mathrm{(Hz)}",
    ylabel = L"\sqrt{S_n(f)}\;\mathrm{(Hz^{-1/2})}",
    xscale = log10,
    yscale = log10,
    title = "Bundled detector amplitude spectral densities",
)
for (label, name) in detector_curves
    curve = InterpolatedPSD(name)
    values = asd.(f_plot, curve; outside = :zero)
    mask = values .> 0
    lines!(ax_asd, f_plot[mask], values[mask]; linewidth = 2, label)
end
axislegend(ax_asd; position = :rt, nbanks = 2)

ax_fd = Axis(
    fig[2, 1];
    xlabel = L"f\;\mathrm{(Hz)}",
    ylabel = L"\mathrm{ASD}\;\mathrm{(Hz^{-1/2})}",
    xscale = log10,
    yscale = log10,
    title = "H1 noise realization (20–512 Hz)",
)
lines!(ax_fd, f[active], single_asd[active]; color = (:steelblue, 0.35), label = "Single draw")
lines!(ax_fd, f[active], rms_asd[active]; color = :darkorange, linewidth = 1.5, label = "200-draw RMS")
lines!(ax_fd, f[active], sqrt.(S[active]); color = :black, linestyle = :dash, linewidth = 2, label = L"\sqrt{S_n(f)}")
axislegend(ax_fd; position = :rt)

ax_td = Axis(
    fig[2, 2];
    xlabel = L"t\;\mathrm{(s)}",
    ylabel = L"n(t)",
    title = "Time-domain realization (4 s)",
)
lines!(ax_td, range(0.0; step = dt, length = ntimes), n_td; color = :steelblue, linewidth = 0.8)

fig
```
