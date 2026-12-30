# GWDistributions agent guidance

Distributions.jl population models following `astrogwb.distributions`.

- Treat `astrogwb.distributions` as the behavioral reference; `test/test_astrogwb_reference.jl` pins JAX x64 values (regenerate when semantics change).
- Follow Distributions.jl naming, omitting a `Distribution` suffix where it does.
- Keep `Hubble` as the sole cosmology dependency (via `[sources]` until registered). Do not wrap Hubble's distance or volume functions, and leave modified gravitational-wave propagation to the caller.
- Model configuration accepts `DynamicQuantities` quantities; the README lists the fields. Evaluation points and every output stay plain numbers. Strip `H₀` with `ustrip(cosmology(params))`, and convert rates, masses and delays once in the public constructors with `_to_unit(x, unit)` from `src/units.jl`, before promotion and validation. It keeps a value already in `unit` exact, so do not replace it with a bare `uconvert`.
- Keep the original `params` on the distribution and pass it untouched to `rate_density`. Work that depends on `params` but not on redshift belongs in `_prepare_rate(model, params)`, which runs once per vector call. Evaluate its result with `rate_density(prepared, z, params)` using the same tuple. Rates that depend on the cosmology implement `_prepare_rate(model, params, cosmology)` instead, and wrappers forward it to the rates they contain.
- Source-frame densities must return plain numbers. The vector method of `rate_density` checks this with `_check_plain_rates`, so a quantity throws an `ArgumentError`. Build tables through that method.
- Compute time-delay lookback with Hubble's scalar `lookback_time` (formation redshifts exceed the merger grid) and invert via `redshift_at_lookback_time(sol, t)` (`sol` only supplies the cached age).
- Use fixed-order Gauss–Legendre quadrature so ForwardDiff duals propagate (`QuadGK` is test-only).
