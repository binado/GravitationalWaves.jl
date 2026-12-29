# EOBWaveforms

Native, differentiable Julia implementation of the effective-one-body waveform `SEOBNRv5HM` for quasi-circular binary black holes with aligned or anti-aligned spins, implementing [AbstractWaveforms](../AbstractWaveforms). It is a port of [pySEOBNR](https://git.ligo.org/waveforms/software/pyseobnr) 0.3.7.

The `modes` keyword selects among (2,2), (2,1), (3,3), (3,2), (4,4), (4,3) and (5,5), each returned with its negative-`m` partner. The default is all but (5,5), as in pySEOBNR; `modes = ((2, 2),)` returns the dominant mode only, in about half the time. All multipoles up to ℓ = 8 enter the energy flux that drives the inspiral, whatever the selection.

## Usage

```julia
using EOBWaveforms

g = SEOBNRv5HM(; fmin = 20.0, fref = 30.0)
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
    luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)

span = polarizations(p, g; dt = 1 / 4096)         # (; t, h) over the whole waveform
h = polarizations(-0.5:1/4096:0.05, p, g)         # (time, polarization) matrix
r = spherical_modes(span.t, p, g)        # one complex column per mode
```

Each call computes the orbit once. Outside `r = 10 M`, or further out for large final orbits, it uses the eighth-order postadiabatic approximation, as pySEOBNR does by default. `postadiabatic = false` integrates the equations of motion from the start instead, which takes longer the lower `fmin` and the lighter the binary. The two agree to mismatches of 4e-7 for moderate spins and 7e-6 for two spins of 0.99.

Wrap the generator in `FourierTransformed` with an FFT backend for frequency-domain polarizations:

```julia
using FFTW

w = FourierTransformed(g; ntimes = 8192, taper = (0.2, 0.0))
H = polarizations(20.0:0.25:1024.0, p, w)
```

## Conventions and limits

- Detector-frame masses in solar masses, distance in Mpc, angles in radians, and times in seconds from the peak of the (2,2) amplitude.
- `fmin` and `fref` are (2,2) frequencies. The waveform starts at `fmin`, or at `r = 10 M` for binaries that are closer than that at `fmin`.
- Mass ratios up to 100. In-plane spins, tides and eccentricity throw an `ArgumentError`.

## Differentiation

ForwardDiff works directly, and Mooncake through an extension that also needs `ChainRulesCore`. Both take the derivatives of the orbital evolution from one forward pass over the masses and spins. Only first derivatives are available. At exactly equal masses and spins the odd-`m` modes vanish, and their derivatives leave out the merger corrections, whose limit depends on the direction in which that point is approached. The derivatives of (3,2) and (4,3) also diverge where the remnant has no spin, like the fits of their mixing with (2,2) and (3,3). Precompilation takes a few minutes because it includes these derivatives and generates the first and second derivatives of the Hamiltonian with Symbolics.

## Agreement with pySEOBNR

[PythonWaveforms](../PythonWaveforms) compares this package with pySEOBNR in the noise of the Einstein Telescope and Cosmic Explorer, from 10 Hz and from 20 Hz. Mismatches are below 3e-6 for moderate spins, where they mostly come from the abrupt start of the time series, and reach 2e-5 for two spins of 0.9 and 1e-4 for two spins of 0.99. The (2,1), (3,3) and (4,4) modes on their own agree as well for moderate spins; at high spins the difference in the orbital phase grows with `m`, and their mismatches reach 1e-4 and 5e-4. The (3,2) mode agrees to 1e-6 for moderate spins and 1e-4 for high ones, and the much weaker (4,3) to 1e-5 and 3e-4. The (5,5) mode agrees to 3e-5 for moderate spins and 6e-4 for high ones; pySEOBNR's own (5,5) changes by up to 1e-4 when its solver tolerances change by a factor of ten. At those high spins pySEOBNR itself changes by about as much when the tolerances of its solver change by a factor of ten.

## Tests

```sh
just test-pkg EOBWaveforms
just test-integration-eob-waveforms      # Mooncake
just test-reference-seobnr               # against pySEOBNR
```

## License

GPL-3.0-or-later; see [LICENSE](LICENSE) and [NOTICE.md](NOTICE.md).
