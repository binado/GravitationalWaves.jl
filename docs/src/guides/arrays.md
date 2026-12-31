# Arrays and FFTs

Waveforms, strains, PSDs and noise are plain arrays. Frequencies and times are ranges that you keep
next to them.

## Layout

| Data | Shape |
|---|---|
| Polarizations from `polarizations` | `(sample, 2)`, plus then cross |
| Single-detector strain | `(sample,)` |
| Network strain, independent PSDs | `(sample, detector)` |
| Correlated PSDs and whitening factors | `(detector, detector, frequency)` |

Arrays are matched by position. You are responsible for three things that no function can check:

- **Frequencies**: strains and PSDs cover the same band with the same spacing.
- **Channel order**: PSD columns follow the order of the detector network.
- **Start time**: all strains use the same `start_time` and `reference_time` in `project`.

Collect named vectors into a matrix with `reduce(hcat, values(nt))` or `stack(values(nt))`.

## Physical FFTs

Spectra follow the convention `dt * rfft(x, 1)`, in strain per hertz. With any
[AbstractFFTs](https://juliamath.github.io/AbstractFFTs.jl/stable/) backend:

```@example arrays
using FFTW

n, dt = 4096, 1 / 4096
t = range(-0.5; step = dt, length = n)
x = @. exp(-(t / 0.05)^2) * cos(2π * 60 * t)

f = rfftfreq(n, 1 / dt)
h = dt .* rfft(x)
x ≈ irfft(h, n) ./ dt
```

This transform takes the first sample as time zero. Multiply by a phase to refer it to `t = 0`,
which is where waveform spectra have their merger:

```@example arrays
h0 = h .* cis.(-2π .* f .* first(t))
maximum(abs ∘ imag, h0) < 1.0e-12  # x is even about t = 0
```

[`FourierTransformed`](../api/abstract-waveforms.md) does this for a waveform generator.

## Tapers

`AbstractWaveforms.planck_window` returns a vector of weights:

```@example arrays
using AbstractWaveforms: planck_window

w = planck_window(n, dt; start_width = 0.1, end_width = 0.1)
tapered = w .* x
extrema(w)
```

To window whole data segments instead of the edges of a waveform, broadcast one of the windows of
[`GWNoise`](../api/gw-noise.md) over the elapsed fraction of the segment:

```@example arrays
using GWNoise: HannWindow

weights = HannWindow().((0:(n - 1)) ./ n)
sum(abs2, weights) / n  # divide a power spectrum by this
```

## Labelled arrays

To have frequencies and channels compared, wrap your arrays in
[DimensionalData](https://rafaqz.github.io/DimensionalData.jl/stable/) `DimArray`s. The inner products
of `GWMatchedFiltering` accept them, and their own broadcasting throws a `DimensionMismatch`
when two labelled operands disagree:

```julia
using DimensionalData, GWMatchedFiltering

data = DimArray(d, (Dim{:f}(f), Dim{:detector}([:H1, :L1])))
swapped = DimArray(h, (Dim{:f}(f), Dim{:detector}([:L1, :H1])))
inner(swapped, metric, data)  # DimensionMismatch
```

A labelled array combined with a plain one is matched by position, and the start time is never
compared.

## Comparing with GWpy

GWpy 4.0.2 `TimeSeries.fft()` is normalized as an amplitude. Multiply its zero-frequency bin by
`1 / df` and the positive frequencies by `1 / (2df)` to obtain `dt * rfft(x)`.
