import json
import unittest

from ci import INTEGRATION, PACKAGES, SPLIT, check_status, select_matrix, select_packages, test_jobs as jobs_for


CONVERSION_AFFECTED = ["AbstractWaveforms", "LALWaveforms", "GWSourceParameters", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"]


class SelectionTests(unittest.TestCase):
    def test_package_dependencies(self):
        cases = {
            "GWDistributions": ["GWDistributions"],
            "EOBWaveforms": ["EOBWaveforms"],
            "GWDetectors": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "GWDetectors", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "GWNoise": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "GWMatchedFiltering": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "GWInference": ["GWInference"],
            "AbstractWaveformsTests": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "SurrogateWaveforms": ["PhenomWaveforms", "SurrogateWaveforms"],
            "PhenomWaveforms": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "LALWaveforms": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "AbstractWaveforms": ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
            "GWSourceParameters": ["AbstractWaveforms", "LALWaveforms", "GWSourceParameters", "PhenomWaveforms", "EOBWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
        }
        for package, expected in cases.items():
            for suffix in (
                "src/model.jl",
                "test/deleted.jl",
                "Project.toml",
                "README.md",
            ):
                with self.subTest(package=package, suffix=suffix):
                    self.assertEqual(
                        select_packages([f"packages/{package}/{suffix}"]), expected
                    )

    def test_shared_and_unknown_paths(self):
        for path in (
            "Project.toml",
            "Manifest.toml",
            "Manifest-v1.12.toml",
            ".github/workflows/CI.yml",
            ".github/ci/ci.py",
            ".gitignore",
            "packages/NewPackage/src/new.jl",
            "new-tool.sh",
        ):
            with self.subTest(path=path):
                self.assertEqual(select_packages([path]), list(PACKAGES))

    def test_python_tooling(self):
        for name in (
            "generate.py",
            "generate_detectors.py",
            "generate_inference.py",
            "libdir.py",
            "cases.json",
            "uv.lock",
            "pyproject.toml",
        ):
            with self.subTest(name=name):
                self.assertEqual(
                    select_packages([f"python/{name}"]),
                    [p for p in PACKAGES if p in set(CONVERSION_AFFECTED) | {"GWDetectors", "GWMatchedFiltering"}],
                )

    def test_surrogate_python_tooling_selects_only_surrogates(self):
        for path in (
            "python/generate_surrogates.py",
            "python/surrogates/uv.lock",
            "python/surrogates/pyproject.toml",
        ):
            with self.subTest(path=path):
                self.assertEqual(select_packages([path]), ["SurrogateWaveforms"])

    def test_documentation_only_and_empty(self):
        self.assertEqual(
            select_packages([
                "README.md",
                "AGENTS.md",
                "CLAUDE.md",
                "LICENSE",
                "docs/make.jl",
                "docs/src/index.md",
                ".github/workflows/Documentation.yml",
            ]),
            [],
        )
        self.assertEqual(select_packages([]), [])

    def test_union_and_deduplication(self):
        self.assertEqual(
            select_packages(
                [
                    "packages/GWDistributions/test/new.jl",
                    "packages/LALWaveforms/src/fd.jl",
                    "packages/LALWaveforms/Project.toml",
                    "README.md",
                ]
            ),
            ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "GWDistributions", "GWNoise", "GWMatchedFiltering", "SurrogateWaveforms", "AbstractWaveformsTests"],
        )

    def test_local_only_paths_select_nothing(self):
        for path in ("packages/PythonWaveforms/src/gwsurrogate.jl",
                     "packages/PythonWaveforms/Project.toml",
                     "packages/PythonWaveforms/test/test_gwsurrogate_reference.jl",
                     "packages/PythonWaveforms/src/seobnr.jl",
                     "python/seobnr/uv.lock"):
            self.assertEqual(select_packages([path]), [])

    def test_cross_package_rename(self):
        # paths-filter supplies both the deleted old path and added new path.
        self.assertEqual(
            select_packages(
                [
                    "packages/GWDistributions/src/old.jl",
                    "packages/GWSourceParameters/src/new.jl",
                ]
            ),
            [p for p in PACKAGES if p in set(CONVERSION_AFFECTED) | {"GWDistributions"}],
        )

    def test_unusual_filenames_are_data(self):
        self.assertEqual(
            select_packages(["packages/PhenomWaveforms/test/space ' quote $(cmd)\n.jl"]),
            ["AbstractWaveforms", "LALWaveforms", "PhenomWaveforms", "GWNoise", "GWMatchedFiltering", "GWInference", "SurrogateWaveforms", "AbstractWaveformsTests"],
        )

    def test_event_matrices(self):
        self.assertEqual(
            select_matrix("pull_request", '["README.md"]'),
            {"packages": [], "jobs": [], "julia": ["1.13"]},
        )
        for event in ("push", "workflow_dispatch"):
            self.assertEqual(
                select_matrix(event, ""),
                {"packages": list(PACKAGES), "jobs": jobs_for(PACKAGES), "julia": ["1.13"]},
            )

    def test_every_suite_runs_once(self):
        self.assertLessEqual(SPLIT, INTEGRATION)
        ran = [
            (job["package"], suite)
            for job in jobs_for(PACKAGES)
            for suite in ("default", "integration")
            if job["suite"] in (suite, "all")
        ]
        expected = [(p, "default") for p in PACKAGES] + [(p, "integration") for p in INTEGRATION]
        self.assertCountEqual(ran, expected)

    def test_large_pr_falls_back_to_full_matrix(self):
        self.assertEqual(
            select_matrix("pull_request", '["README.md"]', 3001),
            {"packages": list(PACKAGES), "jobs": jobs_for(PACKAGES), "julia": ["1.13"]},
        )

    def test_invalid_input_fails(self):
        for data in ("", "null", "{}", '"README.md"', "[null]", '[""]', "[1]"):
            with self.subTest(data=data), self.assertRaises(ValueError):
                select_matrix("pull_request", data)
        with self.assertRaises(ValueError):
            select_matrix("unknown", "[]")


class StatusTests(unittest.TestCase):
    @staticmethod
    def needs(packages, test="success", changes="success", fatou="success"):
        return {
            "changes": {
                "result": changes,
                "outputs": {"packages": json.dumps(packages)},
            },
            "test": {"result": test},
            "fatou": {"result": fatou},
        }

    def test_success(self):
        check_status(self.needs(list(PACKAGES)))
        check_status(self.needs(["PhenomWaveforms"]))
        check_status(self.needs([], test="skipped"))

    def test_unsuccessful_dependencies(self):
        for result in ("failure", "cancelled", "skipped"):
            for field in ("changes", "fatou", "test"):
                with (
                    self.subTest(result=result, field=field),
                    self.assertRaises(ValueError),
                ):
                    check_status(self.needs(list(PACKAGES), **{field: result}))

    def test_empty_selection_requires_skipped_tests(self):
        for result in ("success", "failure", "cancelled"):
            with self.subTest(result=result), self.assertRaises(ValueError):
                check_status(self.needs([], test=result))

    def test_invalid_outputs_fail(self):
        for packages in (
            None,
            {},
            "",
            ["unknown"],
            [1],
            [["PhenomWaveforms"]],
            ["PhenomWaveforms", "PhenomWaveforms"],
        ):
            with self.subTest(packages=packages), self.assertRaises(ValueError):
                check_status(self.needs(packages))
        needs = self.needs([])
        needs["changes"]["outputs"] = {}
        with self.assertRaises(KeyError):
            check_status(needs)


if __name__ == "__main__":
    unittest.main()
