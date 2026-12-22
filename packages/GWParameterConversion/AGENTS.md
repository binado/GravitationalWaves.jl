# GWParameterConversion agent guidance

Dependency-free, AD-compatible mass, spin, and frame conversions following bilby.

- Keep the runtime dependency-free; optional integrations live in `ext/`.
- Preserve bilby names, units, `mass_ratio = mass_2 / mass_1 ≤ 1`, and floating-point operation order (including `Float64(π)` where mirroring NumPy).
- Keep numerical arguments generic over real-valued `Number` (preserving ForwardDiff duals and `BigFloat` precision) and keep equal-mass derivatives finite in coordinate transforms and their log Jacobians.
- Do not add a `ChangesOfVariables` Jacobian method for `convert_parameters`: it retains inputs and adds derived fields rather than defining a bijection.
- Keep target keys, consistency flags, and tolerances fixed during AD; `check_consistency = false` trusts redundant inputs.
