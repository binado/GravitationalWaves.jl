# Developer Guide

## Workspace and commands

The repository root is a Julia workspace whose `Project.toml` lists all member packages
(excluding `SurrogatePyCallWaveforms` and `docs/`). Run recipes from the repository root
(set `JULIA='julia +1.12'` to select a Julia version):

```sh
just --list                  # list all recipes
just instantiate             # install workspace dependencies
just test                    # run Pkg.test() on every workspace member
just test-pkg GWDetectors    # test one package
just fixtures                # generate local bilby/LAL/surrogate reference fixtures
just test-integration        # run local AD, SNR, and live reference suites
just fmt                     # format with Fatou (`just fmt-check` matches CI)
just lint                    # lint with Fatou (`just lint-fix` applies safe fixes)
just docs                    # build this documentation site into docs/build/1
```

## Test selection

Every package uses TestItems and accepts a single optional `test_args` tag selector:

| `test_args` | Selection |
|---|---|
| `[]` or `["default"]` | Items without `:integration` (CI suite) |
| `["integration"]` | Items with `:integration`, excluding `:reference` |
| `["reference"]` | All items tagged `:reference` |
| `["all"]` | Every item in the package |

Shared contract, reference, and gradient suites live in `packages/AbstractWaveformsTests`.
Heavy acceptance tests run locally via `just test-integration-*` and `just test-reference-*`.

On Linux, Julia loads `libopenlibm` globally, so LAL math calls differ at the ulp level
from glibc (up to ~1e-6 for `IMRPhenomT`). Prefix Julia with
`LD_PRELOAD=/lib/x86_64-linux-gnu/libm.so.6` when running live LAL reference checks on Linux.

## General registration order

Register each package with Registrator's `subdir=packages/<Package>` option once its
prerequisite stages are available in General:

| Stage | Packages | Runtime prerequisites from this repository |
|---|---|---|
| 1 | `GWSeries`, `GWSourceParameters`, `GWNoise`, `GWMatchedFiltering` | None |
| 2 | `AbstractWaveforms`, `GWDetectors` | `GWSeries` |
| 3 | `TimeDomainWaveforms` | `AbstractWaveforms`, `GWSourceParameters`, `GWSeries` |
| 3 | `FrequencyDomainWaveforms`, `LALWaveforms` | `AbstractWaveforms`, `GWSourceParameters` |
| 3 | `AbstractWaveformsTests` | `AbstractWaveforms`, `GWMatchedFiltering`, `GWSeries` |
| 3 | `GWInference` | `AbstractWaveforms`, `GWDetectors`, `GWMatchedFiltering`, `GWSeries` |
| 3 (when ready) | `SurrogateWaveforms` | `AbstractWaveforms`, `GWSourceParameters` |

`GWDistributions` can be registered independently once General has a compatible `Hubble`
`0.7.x` release. `SurrogatePyCallWaveforms` is a local reference adapter outside the
workspace and registration plan.

## Building docs locally

```sh
just docs
python3 -m http.server -d docs/build/1
```
