"""Runner attribution and failure records, with native work replaced by a fake."""

import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from singular_geometry.paraboloid_cases import PIN, default_case, hydrostatic_flat_case

ROOT = Path(__file__).resolve().parents[1]


def runner_module():
    spec = importlib.util.spec_from_file_location("paraboloid_runner", ROOT / "simulationCases/run_paraboloid.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class RunnerTests(unittest.TestCase):
    def write_case(self, directory):
        path = Path(directory)/"case.json"
        case = hydrostatic_flat_case("test")
        path.write_text(json.dumps(case), encoding="utf-8")
        return path

    def native_guards(self, runner, stack):
        stack.enter_context(mock.patch.object(runner, "component_commit", return_value="a"*40))
        stack.enter_context(mock.patch.object(runner, "pyoomph_revision", return_value={"commit": PIN}))
        stack.enter_context(mock.patch.object(runner, "require_topology_dependency", return_value="fake"))
        stack.enter_context(mock.patch.object(runner, "imported_pyoomph_path", return_value="/pinned/pyoomph"))

    def test_check_is_native_free_and_creates_nothing(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp)/"out"
            with mock.patch.object(runner, "imported_pyoomph_path", side_effect=AssertionError("native import")), \
                    mock.patch.object(runner, "require_topology_dependency", side_effect=AssertionError("dependency probe")), \
                    contextlib.redirect_stdout(io.StringIO()) as text:
                self.assertEqual(runner.main([str(case), "--out", str(out), "--check"]), 0)
            self.assertFalse(out.exists())
            self.assertFalse(json.loads(text.getvalue())["native_verified"])

    def test_output_ownership_and_option_abbreviation_refused(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp)/"out"
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                runner.main([str(case), "--o", str(out), "--check"])
            with self.assertRaisesRegex(SystemExit, "outside the component"):
                runner.main([str(case), "--out", str(ROOT/"refused-output"), "--check"])
            out.mkdir()
            (out/"preserve").write_text("original")
            with self.assertRaisesRegex(SystemExit, "new or empty"):
                runner.main([str(case), "--out", str(out), "--check"])
            self.assertEqual((out/"preserve").read_text(), "original")

    def test_source_pin_and_missing_topology_refusals_precede_output(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp)/"out"
            with mock.patch.object(runner, "component_commit", return_value="a"*40+"-dirty"):
                with self.assertRaisesRegex(SystemExit, "clean and committed"):
                    runner.main([str(case), "--out", str(out)])
            with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": "wrong"}):
                with self.assertRaisesRegex(SystemExit, "source pin"):
                    runner.main([str(case), "--out", str(out)])
            with contextlib.ExitStack() as stack:
                self.native_guards(runner, stack)
                stack.enter_context(mock.patch.object(runner, "require_topology_dependency",
                                                      side_effect=SystemExit("missing topology")))
                with self.assertRaisesRegex(SystemExit, "missing topology"):
                    runner.main([str(case), "--out", str(out)])
            self.assertFalse(out.exists())

    def test_native_cavity_requires_verification_gate_before_output(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = Path(tmp)/"case.json", Path(tmp)/"out"
            case.write_text(json.dumps(default_case("test", 1, 0.01, 0.1)))
            with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                    self.assertRaisesRegex(SystemExit, "verification gate"):
                runner.main([str(case), "--out", str(out)])
            self.assertFalse(out.exists())

    def test_complete_unresolved_and_nonfinite_outcomes_are_distinct(self):
        for result, code in (({"status": "reached_stop", "classification": "no_entrainment_in_observation_window"}, 0),
                             ({"status": "topology_candidate", "classification": "unresolved"}, 0),
                             ({"status": "safety_failure", "classification": "unresolved"}, 1),
                             ({"status": "reached_stop", "energy": float("nan")}, 1)):
            runner = runner_module()
            with self.subTest(result=result), tempfile.TemporaryDirectory() as tmp:
                case, out = self.write_case(tmp), Path(tmp)/"out"
                with contextlib.ExitStack() as stack:
                    self.native_guards(runner, stack)
                    stack.enter_context(mock.patch.object(runner, "solve_case", return_value=result))
                    self.assertEqual(runner.main([str(case), "--out", str(out)]), code)
                manifest = json.loads((out/"run-manifest.json").read_text())
                self.assertEqual(manifest["case_fields_used"], runner.CASE_FIELDS_USED)
                self.assertEqual(manifest["component_commit"], "a"*40)
                summary = json.loads((out/"summary.json").read_text())
                events = [json.loads(line) for line in (out/"progress.jsonl").read_text().splitlines()]
                self.assertEqual(events[-1], {"event": "end", "status": summary["status"]})
                if "energy" in result:
                    self.assertEqual(summary["classification"], "unresolved")
                    self.assertIsNone(summary["energy"])

    def test_exception_or_interrupt_preserves_failure_summary(self):
        for error in (RuntimeError("native setup failed"), KeyboardInterrupt()):
            runner = runner_module()
            with self.subTest(error=type(error).__name__), tempfile.TemporaryDirectory() as tmp:
                case, out = self.write_case(tmp), Path(tmp)/"out"
                with contextlib.ExitStack() as stack:
                    self.native_guards(runner, stack)
                    stack.enter_context(mock.patch.object(runner, "solve_case", side_effect=error))
                    with self.assertRaises(type(error)):
                        runner.main([str(case), "--out", str(out)])
                summary = json.loads((out/"summary.json").read_text())
                self.assertEqual(summary["classification"], "unresolved")
                self.assertFalse(summary["entrainment_confirmed"])
                self.assertIsNone(summary["final"])
