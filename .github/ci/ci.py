"""Select CI matrix entries and verify the aggregate result (standard library only)."""

import json
import os
import sys

PACKAGES = (
    "AbstractWaveforms",
    "LALWaveforms",
    "GWSourceParameters",
    "FrequencyDomainWaveforms",
    "TimeDomainWaveforms",
    "GWDistributions",
    "GWDetectors",
    "GWSeries",
    "GWNoise",
    "GWMatchedFiltering",
    "GWInference",
    "SurrogateWaveforms",
    "AbstractWaveformsTests",
)
AFFECTED = {
    "GWSeries": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWDetectors", "GWSeries", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "AbstractWaveforms": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "LALWaveforms": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "GWSourceParameters": {"AbstractWaveforms", "LALWaveforms", "GWSourceParameters", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "FrequencyDomainWaveforms": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "GWDistributions": {"GWDistributions"},
    "TimeDomainWaveforms": {"TimeDomainWaveforms"},
    "GWDetectors": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "GWDetectors", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "GWNoise": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "GWMatchedFiltering": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"},
    "GWInference": {"GWInference"},
    "SurrogateWaveforms": {"TimeDomainWaveforms", "SurrogateWaveforms"},
    "AbstractWaveformsTests": {"AbstractWaveforms", "LALWaveforms", "FrequencyDomainWaveforms", "TimeDomainWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"},
}
LOCAL_ONLY_PREFIXES = ("packages/SurrogatePyCallWaveforms/",)
DOCS_PREFIXES = ("docs/",)
ROOT_DOCUMENTATION = {
    "README.md",
    "AGENTS.md",
    "CLAUDE.md",
    "LICENSE",
    ".github/workflows/Documentation.yml",
}


def select_packages(paths):
    if not isinstance(paths, list) or any(
        not isinstance(path, str) or not path for path in paths
    ):
        raise ValueError("Changed files must be a JSON array of nonempty paths")
    selected = set()
    for path in paths:
        if path in ROOT_DOCUMENTATION or path.startswith(DOCS_PREFIXES):
            continue
        parts = path.split("/")
        if len(parts) >= 3 and parts[0] == "packages" and parts[1] in AFFECTED:
            selected.update(AFFECTED[parts[1]])
        elif path.startswith(LOCAL_ONLY_PREFIXES):
            # PyCall needs a configured Python; these run locally (`just test-reference-surrogates`).
            continue
        elif path.startswith("python/surrogates/") or path == "python/generate_surrogates.py":
            selected.add("SurrogateWaveforms")
        elif path.startswith("python/"):
            selected.update(AFFECTED["GWSourceParameters"] | {"GWDetectors", "GWMatchedFiltering"})
        else:
            # Shared configuration, new packages and unfamiliar inputs run everything.
            selected.update(PACKAGES)
    return [package for package in PACKAGES if package in selected]


def select_matrix(event, changed_files, changed_count=0):
    if event == "pull_request":
        packages = select_packages(json.loads(changed_files))
        # GitHub's PR files API returns at most 3,000 files. Never use a partial diff.
        if changed_count > 3000:
            packages = list(PACKAGES)
        return {"packages": packages, "julia": ["1.13"]}
    if event in {"push", "workflow_dispatch"}:
        return {"packages": list(PACKAGES), "julia": ["1.13"]}
    raise ValueError(f"Unsupported CI event: {event}")


def check_status(needs):
    for job in ("changes", "fatou"):
        if needs[job]["result"] != "success":
            raise ValueError(f"{job} did not succeed: {needs[job]['result']}")
    packages = json.loads(needs["changes"]["outputs"]["packages"])
    if (
        not isinstance(packages, list)
        or any(not isinstance(p, str) or p not in PACKAGES for p in packages)
        or len(packages) != len(set(packages))
    ):
        raise ValueError("Invalid selected package array")
    expected = "success" if packages else "skipped"
    if needs["test"]["result"] != expected:
        raise ValueError(f"Expected tests to be {expected}: {needs['test']['result']}")


def main():
    if sys.argv[1:] == ["select"]:
        matrix = select_matrix(
            os.environ["CI_EVENT"],
            os.environ.get("CHANGED_FILES", ""),
            int(os.environ.get("PR_CHANGED_FILE_COUNT", "0")),
        )
        with open(os.environ["GITHUB_OUTPUT"], "a") as output:
            output.writelines(
                f"{name}={json.dumps(values)}\n" for name, values in matrix.items()
            )
        summary = (
            f"Packages: {', '.join(matrix['packages']) or 'none (documentation only)'}\n\n"
            f"Julia: {', '.join(matrix['julia'])}\n"
        )
        print(summary)
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as output:
            output.write(summary)
    elif sys.argv[1:] == ["check"]:
        check_status(json.loads(os.environ["CI_NEEDS"]))
        print("All required CI jobs passed.")
    else:
        raise ValueError("Usage: ci.py select|check")


if __name__ == "__main__":
    main()
