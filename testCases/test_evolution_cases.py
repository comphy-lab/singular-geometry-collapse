"""Evolution inputs bind the prepared scalar field and refuse unsupported cases."""

from copy import deepcopy
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from singular_geometry.evolution_cases import PIN, source_artifacts, validate_evolution_case
from testCases.test_initial_flow import example as prepared_example


def example(kind="accelerating_plug"):
    prepared = prepared_example()
    return {"schema": "pyoomph-case-v1", "case_id": "evolution-test",
            "geometry": {"kind": "axisymmetric", "coordinates": ["r", "z"],
                         "frame": "laboratory",
                         "shape": {"kind": "cylinder", "radius": 1.0, "height": 1.0}
                         if kind == "accelerating_plug" else prepared["geometry"]["shape"]},
            "nondimensionalization": {"length": "L0", "time": "L0/U0"},
            "physics": {"problem": "evolution", "model": "inviscid_graph", "density": 1,
                        "gravity": 0, "surface_tension": 0, "gas_pressure": 0,
                        "initial_kind": kind, "source": None},
            "numerics": {"mesh_size": 0.2 if kind == "accelerating_plug" else 0.25,
                         "apex_size": 0.2 if kind == "accelerating_plug" else 0.0025,
                         "dt": 0.001, "t_end": 0.01, "max_steps": 20,
                         "max_wall_s": 600, "threads": 1, "output_every": 1}}


def snapshot_case(folder: Path):
    case = example("stationary_snapshot")
    prepared = prepared_example()
    case_file = folder / "prepared.json"
    case_file.write_text(json.dumps(prepared), encoding="utf-8")
    run = folder / "run"
    (run / "liquid").mkdir(parents=True)
    manifest_file = run / "run-manifest.json"
    manifest_file.write_text(json.dumps({"schema": "pyoomph-runner-manifest-v1",
                                        "case_file": str(case_file),
                                        "case_sha256": hashlib.sha256(case_file.read_bytes()).hexdigest(),
                                        "case_id": prepared["case_id"],
                                        "component_commit": "a" * 40,
                                        "pyoomph": {"commit": PIN}}), encoding="utf-8")
    summary_file = run / "summary.json"
    summary_file.write_text(json.dumps({"status": "reached_stop", "manufactured": False,
                                       "mesh_size": 0.25, "apex_size": 0.0025}), encoding="utf-8")
    vtu_file = run / "liquid/liquid_000000.vtu"
    vtu_file.write_bytes(b"source scalar field: native reader checks its quadratic topology")
    source = {"component_commit": "a" * 40, "pyoomph_commit": PIN}
    for name, path in (("case", case_file), ("manifest", manifest_file),
                       ("summary", summary_file), ("vtu", vtu_file)):
        source[name + "_file"] = str(path)
        source[name + "_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    case["physics"]["source"] = source
    return case


class EvolutionCaseTests(unittest.TestCase):
    def test_rehashed_nonunit_preparation_flux_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = snapshot_case(Path(tmp))
            source = case["physics"]["source"]
            path = Path(source["case_file"])
            prepared = json.loads(path.read_text())
            prepared["physics"]["flow"]["flux"] = 2
            path.write_text(json.dumps(prepared))
            source["case_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            path = Path(source["manifest_file"])
            manifest = json.loads(path.read_text())
            manifest["case_sha256"] = source["case_sha256"]
            path.write_text(json.dumps(manifest))
            source["manifest_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "flux must be one"):
                validate_evolution_case(case)

    def test_analytic_and_rest_cases_validate_without_source(self):
        for kind in ("accelerating_plug", "rest"):
            with self.subTest(kind=kind):
                case = example(kind)
                validate_evolution_case(case)
                self.assertEqual(source_artifacts(case), {})
        case = example()
        del case["physics"]["source"]
        with self.assertRaisesRegex(ValueError, "physics.source must be explicit"):
            validate_evolution_case(case)

    def test_unsupported_physics_and_malformed_tags_are_named(self):
        for key, value in (("initial_kind", []), ("model", {}), ("density", True),
                           ("gravity", 1), ("surface_tension", 0.1), ("gas_pressure", 1)):
            case = example()
            case["physics"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError) as failure:
                validate_evolution_case(case)
            self.assertIn("physics." + key, str(failure.exception))

    def test_extreme_numerics_refuse_before_native_work(self):
        cases = [("dt", float("nan")), ("dt", float("inf")), ("dt", 0),
                 ("apex_size", 1e-300), ("mesh_size", 10**400), ("mesh_size", .0001), ("threads", True),
                 ("threads", 3), ("max_steps", 0), ("max_wall_s", 3601),
                 ("output_every", 0), ("max_steps", 2), ("t_end", 1)]
        for key, value in cases:
            case = example()
            case["numerics"][key] = value
            with self.subTest(key=key, value=value), self.assertRaises(ValueError) as failure:
                validate_evolution_case(case)
            self.assertIn("numerics.", str(failure.exception))

    def test_snapshot_hashes_and_run_relationship_are_checked(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = snapshot_case(Path(tmp))
            validate_evolution_case(case)
            self.assertEqual(set(source_artifacts(case)), {"case", "manifest", "summary", "vtu"})
            Path(case["physics"]["source"]["vtu_file"]).write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "vtu_sha256"):
                validate_evolution_case(case)

    def test_snapshot_geometry_mesh_and_pin_cannot_be_changed(self):
        with tempfile.TemporaryDirectory() as tmp:
            original = snapshot_case(Path(tmp))
            for section, key, value, message in (("source", "pyoomph_commit", "b" * 40, "pyoomph_commit"),
                                                 ("numerics", "mesh_size", 0.5, "mesh_size"),
                                                 ("shape", "depth", 3.6, "matching")):
                case = deepcopy(original)
                target = case["physics"]["source"] if section == "source" else (
                    case["geometry"]["shape"] if section == "shape" else case["numerics"])
                target[key] = value
                with self.subTest(section=section, key=key), self.assertRaisesRegex(ValueError, message):
                    validate_evolution_case(case)

    def test_rehashed_but_misattributed_manifest_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = snapshot_case(Path(tmp))
            source = case["physics"]["source"]
            path = Path(source["manifest_file"])
            manifest = json.loads(path.read_text())
            manifest["component_commit"] = "b" * 40
            path.write_text(json.dumps(manifest), encoding="utf-8")
            source["manifest_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "manifest does not bind"):
                validate_evolution_case(case)

    def test_summary_is_bound_and_must_report_physical_completed_preparation(self):
        with tempfile.TemporaryDirectory() as tmp:
            case = snapshot_case(Path(tmp))
            source = case["physics"]["source"]
            path = Path(source["summary_file"])
            summary = json.loads(path.read_text())
            summary["manufactured"] = True
            path.write_text(json.dumps(summary), encoding="utf-8")
            source["summary_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "physical preparation"):
                validate_evolution_case(case)


if __name__ == "__main__":
    unittest.main()
