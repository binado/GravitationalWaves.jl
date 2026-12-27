# Override with JULIA='julia +1.12' to choose a Julia version.
julia := env_var_or_default("JULIA", "julia")

default:
    @just --list

# Resolve the workspace (root + all members) into a single manifest.
resolve:
    {{ julia }} --startup-file=no --project=. -e 'using Pkg; Pkg.resolve()'

# Run Pkg.test() for every workspace member.
test:
    for pkg in packages/AbstractWaveforms packages/LALWaveforms packages/GWSourceParameters packages/FrequencyDomainWaveforms packages/TimeDomainWaveforms packages/EOBWaveforms packages/GWDistributions packages/GWDetectors packages/GWNoise packages/GWMatchedFiltering packages/GWInference packages/SurrogateWaveforms packages/AbstractWaveformsTests; do {{ julia }} --startup-file=no --project=$pkg -e 'using Pkg; Pkg.test()' || exit; done

# Run Pkg.test() for a single workspace member, e.g. `just test-pkg LALWaveforms`.
test-pkg pkg:
    {{ julia }} --startup-file=no --project=packages/{{ pkg }} -e 'using Pkg; Pkg.test()'

# Install the exact versions recorded in the shared workspace manifest.
instantiate:
    {{ julia }} --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'

# Bump versions across the whole workspace into a new shared manifest.
update:
    {{ julia }} --startup-file=no --project=. -e 'using Pkg; Pkg.update()'

# Format everything in place with Fatou (CI enforces it).
fmt:
    fatou format .

# Fail if any file is not Fatou-formatted (what CI runs).
fmt-check:
    fatou format --check .

# Lint every Julia file with Fatou.
lint:
    fatou lint .

# Apply safe Fatou lint fixes in place (run `just fmt` afterward).
lint-fix:
    fatou lint --fix .

# Build the documentation site locally (preview with `python3 -m http.server -d docs/build/1`).
docs:
    {{ julia }} --startup-file=no --project=docs -e 'using Pkg; Pkg.instantiate()'
    {{ julia }} --startup-file=no --project=docs docs/make.jl

# Generate bilby reference fixtures (gitignored) and print the LAL libdir export.
fixtures:
    uv sync --project python
    uv run --project python python python/generate.py
    uv run --project python python python/generate_detectors.py
    uv run --project python python python/generate_inference.py
    uv sync --project python/surrogates
    uv run --project python/surrogates python python/generate_surrogates.py --data-dir reference/surrogates-data --download
    @echo 'export LALWAVEFORMS_LIBDIR=$(uv run --project python python python/libdir.py)'
    @echo 'export GWSURROGATES_DATA_DIR='$(pwd)/reference/surrogates-data

# Run all heavy acceptance suites locally, including configured live references.
test-integration: test-integration-assembly test-integration-td-waveforms test-integration-eob-waveforms test-integration-waveforms test-integration-detectors test-integration-inference test-integration-surrogates test-reference-waveforms test-reference-td-waveforms test-reference-surrogates test-reference-seobnr

# FrequencyDomainWaveforms against LALWaveforms; needs LALWAVEFORMS_LIBDIR.
test-reference-waveforms:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/FrequencyDomainWaveforms -e 'using Pkg; Pkg.test(; test_args = ["reference"])'

# TimeDomainWaveforms against LALWaveforms; needs LALWAVEFORMS_LIBDIR.
test-reference-td-waveforms:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/TimeDomainWaveforms -e 'using Pkg; Pkg.test(; test_args = ["reference"])'

# Native TD waveform derivatives.
test-integration-td-waveforms:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/TimeDomainWaveforms -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# SEOBNRv5HM derivatives with ForwardDiff and Mooncake.
test-integration-eob-waveforms:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/EOBWaveforms -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# ForwardDiff, Mooncake and native Enzyme waveform gradients against finite differences.
test-integration-waveforms:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/FrequencyDomainWaveforms -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# Optional Reactant CPU execution and compiled Enzyme gradients in an isolated environment.
# Not part of test-integration; runs with default bounds checking and compiler optimizations.
test-reactant-waveforms:
    {{ julia }} --startup-file=no --project=packages/FrequencyDomainWaveforms/test/reactant -e 'using Pkg; Pkg.instantiate(); include("packages/FrequencyDomainWaveforms/test/reactant/runtests.jl")'

# Geometry, timing, and phase-sensitive projection gradients (ForwardDiff and Mooncake).
test-integration-detectors:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/GWDetectors -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# Joint metric gradients and waveform/projection/likelihood composition.
test-integration-inference:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/GWMatchedFiltering -e 'using Pkg; Pkg.test(; test_args = ["integration"])'
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/GWInference -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# NRSur7dq4/v2 AD: ForwardDiff and Mooncake. Downloads the model data on first use (or set GWSURROGATES_DATA_DIR); the compile times are several minutes.
test-integration-surrogates:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/SurrogateWaveforms -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# Layout comparison; output includes timings, allocations, CPU, and Julia version.
benchmark-inference:
    {{ julia }} --startup-file=no --project=benchmarks/GWMatchedFiltering -e 'using Pkg; Pkg.instantiate()'
    {{ julia }} --startup-file=no --threads=1 --project=benchmarks/GWMatchedFiltering benchmarks/GWMatchedFiltering/layouts.jl

# Harmonic assembly gradients, including finite pole derivatives, and Fourier AD against explicit DFTs.
test-integration-assembly:
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/AbstractWaveforms -e 'using Pkg; Pkg.test(; test_args = ["integration"])'

# Native surrogates against upstream gwsurrogate (PyCall reference generator); local only.
test-reference-surrogates:
    uv sync --project python/surrogates --locked
    PYTHON=$(uv run --project python/surrogates python -c 'import sys; print(sys.executable)') {{ julia }} --startup-file=no --project=packages/SurrogatePyCallWaveforms -e 'using Pkg; Pkg.instantiate(); Pkg.build("PyCall")'
    {{ julia }} --startup-file=no --check-bounds=yes --project=packages/SurrogatePyCallWaveforms -e 'using Pkg; Pkg.test(; test_args = ["reference"])'

# Native SEOBNRv5HM against upstream pySEOBNR (PythonCall reference generator); local only. Needs GSL and SWIG.
test-reference-seobnr $JULIA_CONDAPKG_BACKEND="Null" $JULIA_PYTHONCALL_EXE=(justfile_directory() / "python/seobnr/.venv/bin/python"):
    CFLAGS=-DPyInt_FromLong=PyLong_FromLong uv sync --project python/seobnr --locked
    {{ julia }} --startup-file=no --project=packages/PythonWaveforms -e 'using Pkg; Pkg.instantiate()'
    {{ julia }} --startup-file=no --project=packages/PythonWaveforms -e 'using Pkg; Pkg.test(; test_args = ["all"])'
