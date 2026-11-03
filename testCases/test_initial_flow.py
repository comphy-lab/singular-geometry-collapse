"""Initial-flow cases refuse malformed inputs and create no output during checks."""

from copy import deepcopy
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import types
import unittest
from unittest import mock

from singular_geometry.initial_flow_cases import parse_initial_flow_case
from singular_geometry.initial_flow import reference_mean, mesh_radii
from singular_geometry.preparation import Cavity, NormalFlow


ROOT = Path(__file__).resolve().parents[1]


def example():
    return {"schema": "pyoomph-case-v1", "case_id": "test-initial-flow",
            "geometry": {"kind": "axisymmetric", "coordinates": ["r", "z"], "frame": "laboratory",
                         "shape": {"kind": "cone", "depth": 3.5, "width": 1.0,
                                   "closure_width": 0.5, "rounding": 0.02, "beta0_deg": 35.0,
                                   "domain_radius": 5.0, "bottom_z": -6.0}},
            "nondimensionalization": {"length": "L0", "velocity": "Q/L0^2"},
            "physics": {"problem": "initial_flow", "model": "prescribed_normal",
                        "flow": {"kind": "cone_mode", "flux": 1.0, "core_length": 0.02,
                                 "reference_beta_deg": 35.0, "arclength_bounds": [0.0, 1.0],
                                 "compensation_radii": [2.0, 4.0]}}}


class InitialFlowTests(unittest.TestCase):
    def runner(self):
        spec = importlib.util.spec_from_file_location("initial_runner", ROOT / "simulationCases/run_initial_flow.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    def test_parsing_and_reference_integral_are_finite(self):
        cavity, flow, manufactured = parse_initial_flow_case(example())
        self.assertFalse(manufactured)
        self.assertEqual(flow.core_length, 0.02)
        self.assertGreater(reference_mean(cavity), 0)
        self.assertAlmostEqual(reference_mean(cavity, 4096), reference_mean(cavity, 8192), places=9)

    def test_malformed_shape_or_flow_refuses(self):
        for section, field, value in [("shape", "depth", True), ("shape", "rounding", 0),
                                      ("shape", "domain_radius", 1), ("flow", "core_length", float("nan")),
                                      ("flow", "arclength_bounds", [-1, 1]),
                                      ("flow", "compensation_radii", [1, 2])]:
            case = deepcopy(example())
            case["geometry" if section == "shape" else "physics"][section][field] = value
            with self.subTest(section=section, field=field), self.assertRaises(ValueError):
                parse_initial_flow_case(case)

    def test_mesh_endpoints_are_exact_for_awkward_decimal_inputs(self):
        cavity = Cavity(kind="cone", depth=5, width=0.84, closure_width=1.691,
                        rounding=0.02, beta0_deg=35, domain_radius=7.562, bottom_z=-8)
        radii = mesh_radii(cavity, 0.005)
        self.assertEqual(radii[-1], cavity.domain_radius)
        self.assertEqual(radii[0], 0)
        self.assertTrue(all(a < b for a, b in zip(radii, radii[1:])))
        for radius in radii:
            cavity.height(radius)

    def test_non_apex_patch_is_refused_instead_of_introducing_a_flux_jump(self):
        cavity, _, _ = parse_initial_flow_case(example())
        with self.assertRaises(ValueError):
            NormalFlow(cavity, "cone_mode", arclength_bounds=(0.2, 0.9))

    def test_collapse_runner_refuses_initial_flow_problem(self):
        from singular_geometry.cases import validate_case
        with self.assertRaises(SystemExit):
            validate_case(example())

    def test_extreme_numbers_and_wrong_tags_are_named_refusals(self):
        for key, value in [("depth", 10**400), ("kind", ["cone"])]:
            case = example()
            case["geometry"]["shape"][key] = value
            with self.assertRaises(ValueError) as raised:
                parse_initial_flow_case(case)
            self.assertIn("geometry.shape." + key, str(raised.exception))

    def test_check_is_independent_of_native_environment_and_creates_nothing(self):
        runner = self.runner()
        with tempfile.TemporaryDirectory() as tmp:
            case, output = Path(tmp) / "case.json", Path(tmp) / "out"
            case.write_text(json.dumps(example()), encoding="utf-8")
            with contextlib.redirect_stdout(io.StringIO()) as text:
                status = runner.main([str(case), "--out", str(output), "--mesh-size", "0.5",
                                      "--apex-size", "0.005", "--check"])
            self.assertEqual(status, 0)
            self.assertEqual(json.loads(text.getvalue())["model"], "stationary_initial_potential")
            self.assertFalse(output.exists())

    def test_bad_mesh_and_component_output_are_refused(self):
        runner = self.runner()
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp) / "case.json"
            case.write_text(json.dumps(example()), encoding="utf-8")
            for output, size in [(Path(tmp)/"out", "nan"), (ROOT/"invalid-output", "0.5")]:
                with self.assertRaises(SystemExit):
                    runner.main([str(case), "--out", str(output), "--mesh-size", size,
                                 "--apex-size", "0.005", "--check"])
                self.assertFalse(output.exists())

    def test_postsolve_outcomes_are_complete_json_and_journalled(self):
        runner = self.runner()
        pin = "f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0"
        cases = [(0.001, 1.0, 0), (1.0, 1.0, 1), (0.001, 0.0, 1), (1e300, 1e-300, 1),
                 (float("nan"), 1.0, 1), (float("inf"), 1.0, 1)]
        for error, reference, expected in cases:
            with self.subTest(error=error, reference=reference), tempfile.TemporaryDirectory() as tmp:
                case, output = Path(tmp)/"case.json", Path(tmp)/"out"
                value = example()
                value["physics"]["model"] = "point_source_verification"
                case.write_text(json.dumps(value), encoding="utf-8")
                result = {"status": "reached_stop", "degrees_of_freedom": 7,
                          "integrals": {"gradient_error_sq": error, "reference_gradient_sq": reference,
                                        "potential_error_sq": 0.001, "reference_potential_sq": 1.0}}
                with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                        mock.patch.object(runner, "pyoomph_revision", return_value={"commit": pin}), \
                        mock.patch.object(runner, "imported_pyoomph_path", return_value="/example/pyoomph/__init__.py"), \
                        mock.patch("singular_geometry.initial_flow.solve_initial_flow", return_value=result):
                    status = runner.main([str(case), "--out", str(output), "--mesh-size", "0.5", "--apex-size", "0.005"])
                self.assertEqual(status, expected)
                summary = json.loads((output/"summary.json").read_text())
                events = [json.loads(line) for line in (output/"progress.jsonl").read_text().splitlines()]
                self.assertEqual(events[-1]["event"], "end")
                self.assertEqual(events[-1]["status"], summary["status"])
                if error != error or error == float("inf"):
                    self.assertIsNone(summary["integrals"]["gradient_error_sq"])
                    self.assertIsNone(summary["reference_relative_errors"]["gradient"])

    def test_dirty_source_and_pin_mismatch_refuse_before_output(self):
        runner = self.runner()
        with tempfile.TemporaryDirectory() as tmp:
            case, output = Path(tmp)/"case.json", Path(tmp)/"out"
            case.write_text(json.dumps(example()), encoding="utf-8")
            args = [str(case), "--out", str(output), "--mesh-size", "0.5", "--apex-size", "0.005"]
            with mock.patch.object(runner, "component_commit", return_value="a"*40+"-dirty"), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": "wrong"}):
                with self.assertRaises(SystemExit):
                    runner.main(args)
            self.assertFalse(output.exists())
            with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": "wrong"}):
                with self.assertRaises(SystemExit):
                    runner.main(args)
            self.assertFalse(output.exists())

    def test_imported_package_shadow_is_refused(self):
        runner = self.runner()
        package = types.ModuleType("pyoomph")
        package.__file__ = "/shadow/pyoomph/__init__.py"
        distribution = mock.Mock(locate_file=mock.Mock(return_value="/installed/pyoomph"))
        with mock.patch.dict("sys.modules", {"pyoomph": package}), \
                mock.patch("importlib.metadata.distribution", return_value=distribution):
            with self.assertRaises(SystemExit):
                runner.imported_pyoomph_path()

    def test_postsolve_serialisation_failure_is_journalled_before_summary_creation(self):
        runner = self.runner()
        pin = "f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0"
        with tempfile.TemporaryDirectory() as tmp:
            case, output = Path(tmp)/"case.json", Path(tmp)/"out"
            case.write_text(json.dumps(example()), encoding="utf-8")
            result = {"status": "reached_stop", "degrees_of_freedom": 7, "invalid": {1, 2}}
            with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": pin}), \
                    mock.patch.object(runner, "imported_pyoomph_path", return_value="/example/pyoomph/__init__.py"), \
                    mock.patch("singular_geometry.initial_flow.solve_initial_flow", return_value=result):
                with self.assertRaises(TypeError):
                    runner.main([str(case), "--out", str(output), "--mesh-size", "0.5", "--apex-size", "0.005"])
            self.assertFalse((output/"summary.json").exists())
            events = [json.loads(line) for line in (output/"progress.jsonl").read_text().splitlines()]
            self.assertEqual(events[-1]["event"], "failed")


if __name__ == "__main__":
    unittest.main()
