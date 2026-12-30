# GWDistributions agent guidance

Distributions.jl population models following `astrogwb.distributions`.

- Treat `astrogwb.distributions` as the behavioral reference; `test/test_astrogwb_reference.jl` pins JAX x64 values (regenerate when semantics change).
- Follow Distributions.jl naming, omitting a `Distribution` suffix where it does.
- Keep `Hubble` as the sole cosmology dependency (via `[sources]` until registered). Do not wrap Hubble's distance or volume functions, and leave modified gravitational-wave propagation to the caller.
- Model configuration accepts `DynamicQuantities` quantities; the README lists the fields. Evaluation points and every output stay plain numbers. Strip `H₀` with `ustrip(cosmology)`, and convert rates, masses and delays once in the public constructors with `_to_unit(x, unit)` from `src/units.jl`, before promotion and validation. It keeps a value already in `unit` exact, so do not replace it with a bare `uconvert`.
- Rates own their parameters, like Distributions.jl laws: `rate_density(rate, z)` takes only the redshift. Work that does not depend on redshift, such as unit conversion or a normalization, belongs in the constructor. A rate that depends on the cosmology takes a `Hubble.AbstractCosmology` there.
- Source-frame densities must return plain numbers. `_check_plain_rates` throws an `ArgumentError` for a quantity; call it wherever rates enter a table or an integral.
- Compute time-delay lookback with Hubble's scalar `lookback_time` (formation redshifts exceed the merger grid) and invert via `redshift_at_lookback_time(sol, t)` (`sol` only supplies the cached age).
- Use fixed-order Gauss–Legendre quadrature so ForwardDiff duals propagate (`QuadGK` is test-only).
