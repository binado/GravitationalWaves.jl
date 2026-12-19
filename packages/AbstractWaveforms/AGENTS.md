# AbstractWaveforms agent guidance

AbstractWaveforms owns the shared frequency- and time-domain waveform-generator interfaces and harmonic assembly.

- Define shared generics, capability queries, validation/grid helpers, and default
  assembly here; keep backend model physics and restrictions in their packages.
  Frequency-domain support is backend-specific; do not impose FD-only scope on TD generators.
- `domain(g)` determines the units and result of `hphc(x, params, g)`. Accept
  uniform ranges and vectors and return a `FrequencySeries` or `TimeSeries`
  with channels `(:plus, :cross)`. A typed grid must match that domain and keeps
  its metadata (`time_samples`, time reference). A series destination supplies its own
  coordinates for `hphc!`. Keep the native model-span form for TD generators.
- Backends subtype `AbstractWaveformGenerator{D}` (or a subfamily with `{D}`), so `domain(g)`
  derives `D`, and implement `AbstractWaveforms.polarizations(x, params, g)` directly or by
  inheriting assembly from `spherical_modes` (either domain) or `amplitude_phase` (FD quadrupole).
  It takes raw coordinates, never wraps series and never transforms.
  `AbstractWaveforms.polarizations!(out, x, params, g)` checks the destination explicitly, evaluates
  once and returns it. The `AbstractWaveformGenerator` docstring is the contract: update it with
  any interface change.
- An override must equal the inherited assembly up to rounding.
- `FourierTransformed(g)` always reverses the output domain. Run FFTs through
  GWSeries. Time to frequency requires explicit
  `time_samples`; never infer it from the band.
  Lower-level modes may retain native irregular sampling.
- Preserve ordered, unique signed mode labels and `(sample, mode)` storage.
  FD modes provide both positive and negative frequency branches; assembly must
  not infer symmetry between signed modes. Modes exclude observer inclination.
- Keep grids/generators fixed during numerical work and host validation separate
  from backend kernels. Preserve promoted numeric types and finite pole derivatives
  in harmonic assembly.
- Shared contracts live in `AbstractWaveformsTests/src/contract.jl`; use that
  package's exported checks in backend tests, rather than including a local
  `test/contract.jl`. Test downstream generators when changing this interface.

See the [README](README.md) for interface details and
[AbstractWaveformsTests](../AbstractWaveformsTests/README.md) for current contract ownership.
