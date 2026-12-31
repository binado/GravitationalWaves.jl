# GWNoise

Read one-sided PSD/ASD tables as callable interpolators and sample stationary Gaussian strain noise on plain arrays. PSD estimation and continuous streaming are out of scope.

## Usage

```julia
using GWNoise, Random

curve = InterpolatedPSD("H1_psd.txt", ' ')   # use kind = :asd for ASD input
f = 20.0:0.25:1024.0
S = curve.(f)
noise = GaussianNoise(S, step(f))
W = whitening_factor(noise)

rng = Xoshiro(42)
n = rand(rng, noise)                         # Vector{ComplexF64}
rand!(rng, noise, n)                         # refill in place
```

## Loading PSD and ASD tables

Files have two columns: frequency in Hz and PSD in strain²/Hz (or ASD in strain/√Hz). Pass the delimiter explicitly (`','`, `' '`, or `'\t'`); blank lines and `#` comments are supported. You can also construct from vectors (`InterpolatedPSD(f, values; kind = :psd)`) or a two-column matrix.

- Default interpolation is linear in PSD and frequency; pass `interpolation = :loglog` for log-log interpolation (positive frequencies and densities required). ASDs are squared before interpolation.
- Call `curve(f)` or broadcast `curve.(f)` to evaluate the PSD, and `asd.(f, curve)` for its square root. Out-of-coverage queries throw unless you pass `outside = :zero` or `outside = :inf`.

### Noise averaged over frequency bins

`smooth_psd(curve, frequencies, width)` averages a curve over a window of `width` Hz around each frequency and returns another `InterpolatedPSD`. Use it when the data are averaged over bins, so that lines narrower than a bin count wherever they lie in it:

```julia
bins = 10.0:1.0:200.0
smooth = smooth_psd(InterpolatedPSD(:ET_000A_18_ETD_hlf), bins, step(bins))
```

The average is the root mean square, because the variance of a cross-correlation is a mean of products of two PSDs. Draw simulated noise from the original curve: the noise of the bin average is the average of the original noise.

### Bundled detector noise curves

`available_psds()` lists twelve bundled designs (A+, Virgo O5 low/high, KAGRA 128 Mpc, ET D and COBA 10/15/20 km, and CE reference/20 km/40 km curves). Load them by symbol or string:

```julia
using GWNoise, GWDetectors

curve = InterpolatedPSD(:AplusDesign)
h1 = InterpolatedPSD(sensitivities.H1)
curve(100.0)
```

## Plain-array conventions

- Data are complex one-sided arrays in `rfft(x) * dt` units: length-`nf` vectors for one channel or `(nf, nc)` matrices for `nc` channels.
- `S` uses shape `(nf,)` (single channel), `(nf, nc)` (independent channels), or `(nc, nc, nf)` Hermitian (correlated channels). Zeros mark inactive bins; on full even-length `rfft` grids, zero DC and Nyquist bins when synthesizing real time-domain noise.
- Draws satisfy `E[n n†] = S / (2Δf)` and consume random numbers for every bin, including zero bins, so streams stay aligned across zero masks on the same grid. Grids of different lengths consume different amounts. Caller RNGs are never reseeded.
- `GaussianNoise` stores `df` (`step(noise)`), accepts callable PSDs on a uniform frequency range (`GaussianNoise(curve, f)` or `GaussianNoise((c1, c2), f)`), and combines independent models on the same frequency bins with `hcat(n1, n2)` without recomputing factors. Only bin count and spacing are checked.
- When `GWMatchedFiltering` is loaded, `NoiseMetric(noise)` and `NoiseMetric((n1, n2))` build `W` from the cached square roots or Cholesky factors, without refactorizing the PSD.
- `whitening_factor(S)` returns `W = L⁻¹` with `L L† = S` on active bins and zero on inactive bins. Non-finite, non-Hermitian, or non-positive-definite active blocks throw `ArgumentError`.

## Tests

From the repository root:

```sh
just test-pkg GWNoise
```

## License

MIT; see [LICENSE](LICENSE).
