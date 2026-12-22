# GWDistributions agent guidance

Distributions.jl population models following `astrogwb.distributions`.

- Treat `astrogwb.distributions` as the behavioral reference; `test/test_astrogwb_reference.jl` pins JAX x64 values (regenerate when semantics change).
- Follow Distributions.jl naming, omitting a `Distribution` suffix where it does.
- Keep `Hubble` as the sole cosmology dependency (via `[sources]` until registered). Do not wrap Hubble's distance or volume functions; this package adds only `distance_ratio`.
- `H₀` is the only field accepting a `DynamicQuantities` quantity. Strip it with `ustrip(cosmology(params))` before numerical work so every output is a plain number, but keep the original `params` on the distribution and pass it untouched to rate callbacks.
- Compute time-delay lookback with Hubble's scalar `lookback_time` (formation redshifts exceed the merger grid) and invert via `redshift_at_lookback_time(sol, t)` (`sol` only supplies the cached age).
- Use fixed-order Gauss–Legendre quadrature so ForwardDiff duals propagate (`QuadGK` is test-only).
