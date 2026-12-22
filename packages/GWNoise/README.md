# GWNoise

Read one-sided PSD/ASD tables and sample stationary Gaussian strain noise on plain arrays. PSD estimation and continuous streaming are out of scope.

## Usage

```julia
using GWNoise, Random

curve = TabulatedPSD("H1_psd.txt", ' ')   # use kind = :asd for ASD input
f = range(0.0; step = 0.25, length = 4097)
S = band_psd(curve, f; fmin = 20.0, fmax = 1024.0)
noise = GaussianNoise(S, step(f))
W = whitening_factor(noise)

rng = Xoshiro(42)
n = rand(rng, noise)                      # Vector{ComplexF64}
rand!(rng, noise, n)                      # refill in place
```

## Loading PSD and ASD tables

Files have two columns: frequency in Hz and PSD in strain²/Hz (or ASD in strain/√Hz). Pass the delimiter explicitly (`','`, `' '`, or `'\t'`); blank lines and `#` comments are supported. You can also construct from vectors (`TabulatedPSD(f, values; kind = :psd)`) or a two-column matrix.

- Default interpolation is linear in PSD and frequency; pass `interpolation = :loglog` for log-log interpolation (positive frequencies and densities required). ASDs are squared before interpolation.
- Broadcast with `psd.(f, curve)` or `asd.(f, curve)`. Out-of-coverage queries throw unless you pass `outside = :zero` or `outside = :inf`.

### Bundled detector noise curves

`available_psds()` lists twelve bundled designs (A+, Virgo O5 low/high, KAGRA 128 Mpc, ET D and COBA 10/15/20 km, and CE reference/20 km/40 km curves). Load them by symbol or string:

```julia
using GWNoise, GWDetectors

curve = TabulatedPSD(:AplusDesign)
h1 = TabulatedPSD(sensitivities.H1)
psd(100.0, curve)
```

## Plain-array conventions

- Data are complex one-sided arrays from DC in `rfft(x) * dt` units: length-`nf` vectors for one channel or `(nf, nc)` matrices for `nc` channels.
- `S` uses shape `(nf,)` (single channel), `(nf, nc)` (independent channels), or `(nc, nc, nf)` Hermitian (correlated channels). Zeros mark inactive bins on the full grid.
- Draws satisfy `E[n n†] = S / (2Δf)` and consume random numbers for every bin so streams stay aligned across bands. Caller RNGs are never reseeded.
- `band_psd(curve, f; fmin, fmax)` zeroes bins outside `[fmin, fmax]`, DC, and the last bin (assuming an even-length transform).
- `whitening_factor(S)` returns `W = L⁻¹` with `L L† = S` on active bins and zero on inactive bins. Non-finite, non-Hermitian, or non-positive-definite active blocks throw `ArgumentError`.

## Tests

From the repository root:

```sh
just test-pkg GWNoise
```

## License

MIT; see [LICENSE](LICENSE).
