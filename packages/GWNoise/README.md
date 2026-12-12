# GWNoise

Read one-sided PSD/ASD tables and draw stationary Gaussian strain noise in Julia.
PSD estimation and continuous streaming are outside the current scope.

```julia
using GWNoise, Random

curve = TabulatedPSD("H1_psd.txt", ' ')  # use kind=:asd for ASD input
f = range(0.0; step = 0.25, length = 4097)
S = band_psd(curve, f; fmin = 20.0, fmax = 1024.0)
noise = GaussianNoise(S, step(f))
W = whitening_factor(noise)
rng = Xoshiro(42)
n = rand(rng, noise)       # Vector{ComplexF64}
rand!(rng, noise, n)       # draw again into the same buffer
```

Files have two columns: frequency in Hz and PSD in strain²/Hz (or ASD in strain/√Hz).
Pass the delimiter explicitly (for example, `','`, `' '` or `'\t'`); it is forwarded
directly to `DelimitedFiles.readdlm`. Blank lines and `#` comments are supported.
The file constructor accepts a path or `IO`. There is no inferred delimiter, header,
unit conversion or network access. `TabulatedPSD(f, values; kind=:psd)` accepts
frequency/density vectors, and `TabulatedPSD(table; kind=:psd)` accepts a two-column
matrix. Use `kind=:asd` for ASD values. Tables and draws
use `Float64`/`ComplexF64`.

The default interpolation is linear in PSD and frequency. Use
`TabulatedPSD(path, ' '; interpolation=:loglog)` for linear interpolation of log PSD against
log frequency; this requires positive frequencies and densities. ASD is squared
before interpolation. `asd(f, curve)` evaluates the square root of the resulting PSD.
Use `psd.(frequencies, curve)` or `asd.(frequencies, curve)` for collections of
frequencies; each curve broadcasts as a scalar.
Evaluation outside file coverage throws by default. Use `outside=:zero` with `psd`
or `asd` to mark inactive bins for whitening, or `outside=:inf` for zero
inverse-variance weight. Frequencies must be strictly increasing; densities nonnegative.

## Plain-array conventions

Everything works on ordinary arrays; no series types are involved.

- Data are complex one-sided arrays from DC, in `rfft(x) * dt` units. Use a vector of
  length `nf` for one channel or a matrix of shape `(nf, nc)` for `nc` channels.
- `S` is the one-sided PSD in strain²/Hz. Use an `nf`-element real vector for one
  channel, an `(nf, nc)` real matrix for independent channels, or an `(nc, nc, nf)`
  Hermitian array for correlated channels. Zeros mark inactive bins on the full grid.
- Coefficients of a draw satisfy `E[n n†] = S / (2Δf)`, so interior real and imaginary
  parts independently have variance `S/(4Δf)`.
- `band_psd(curve, f; fmin, fmax)` evaluates a `TabulatedPSD` on a frequency range and
  zeroes everything outside `[fmin, fmax]`, plus DC and the last bin (it assumes an
  even-length transform, so for an odd-length one it also drops a real bin).
- `GaussianNoise(S, df)` validates the PSD and caches the diagonal draw scales or
  correlated Cholesky factors. `size(noise)`, `length(noise)`, and `eltype(noise)` give
  the shape and element type of a draw. Use `rand([rng], noise)` for a fresh draw or
  `rand!([rng], noise, out)` to fill a complex buffer of the draw's shape.
- `whitening_factor(S)` or `whitening_factor(noise)` computes `W = L⁻¹` with `L L† = S`.
  For a real vector or matrix PSD, `W` has the same shape and contains `1/√S` in
  active bins. For a correlated PSD, `W` contains the inverse lower Cholesky factor per
  active bin. Inactive bins get zero factors. Nonzero blocks must be finite, Hermitian and
  positive definite. Invalid PSDs throw `ArgumentError`.
- Draws consume random numbers for every bin, which keeps streams aligned across bands.
  Use zeros in `S` at DC and Nyquist as appropriate for your transform length.

Each draw is a finite periodic FFT segment; concatenating independent segments does not
produce a continuous stream. RNGs are never reseeded by this package. Transforming to the
time domain is left to the caller (for instance with GWSeries and an FFT backend).

Run tests with `julia --project=packages/GWNoise -e 'using Pkg; Pkg.test()'` from
the monorepo root. No Python or LAL installation is needed.

## Bundled detector noise curves

`available_psds()` lists twelve bundled designs: A+, Virgo O5 low/high, KAGRA
128 Mpc, ET D and COBA 10/15/20 km, and CE reference, 20 km,
20 km post-merger, and 40 km low-frequency curves. `psd_path(name)` accepts
a symbol or string and returns a local table path. `TabulatedPSD(name)` loads a
bundled curve directly by symbol or string.

```julia
using GWNoise
curve = TabulatedPSD(:AplusDesign)
value = psd(100.0, curve)
```

The supplied files are retained verbatim in `data/noise_curves`; columns are
frequency in Hz and one-sided PSD in strain²/Hz. No additional provenance or
licensing information was supplied with the tables. Interpolation and coverage
follow `TabulatedPSD` and `psd`, including errors outside the tabulated band by default.

GWDetectors provides independent geometry and default sensitivity mappings:

```julia
using GWDetectors
curve = TabulatedPSD(sensitivities.H1)
```
