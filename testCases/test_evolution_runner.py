"""Pure software checks for attribution, failure journaling and output ownership."""

import contextlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from singular_geometry.evolution_cases import PIN
from testCases.test_evolution_cases import example


ROOT = Path(__file__).resolve().parents[1]


def runner_module():
    spec = importlib.util.spec_from_file_location("evolution_runner", ROOT / "simulationCases/run_evolution.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class EvolutionRunnerTests(unittest.TestCase):
    def write_case(self, folder, value=None):
        path = Path(folder) / "case.json"
        path.write_text(json.dumps(example() if value is None else value), encoding="utf-8")
        return path

    def native_guards(self, runner, stack):
        stack.enter_context(mock.patch.object(runner, "component_commit", return_value="a" * 40))
        stack.enter_context(mock.patch.object(runner, "pyoomph_revision", return_value={"commit": PIN}))
        stack.enter_context(mock.patch.object(runner, "imported_pyoomph_path", return_value="/pinned/pyoomph/__init__.py"))

    def test_check_creates_nothing_and_never_imports_pyoomph(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp) / "out"
            with mock.patch.object(runner, "imported_pyoomph_path", side_effect=AssertionError("native import")), \
                    contextlib.redirect_stdout(io.StringIO()) as text:
                self.assertEqual(runner.main([str(case), "--out", str(out), "--check"]), 0)
            self.assertEqual(json.loads(text.getvalue())["check"], "passed")
            self.assertFalse(out.exists())

    def test_abbreviated_options_and_existing_or_component_output_are_refused(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp) / "out"
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                runner.main([str(case), "--o", str(out), "--check"])
            self.assertFalse(out.exists())
            out.mkdir()
            (out / "preserve").write_text("original", encoding="utf-8")
            with self.assertRaisesRegex(SystemExit, "new or empty"):
                runner.main([str(case), "--out", str(out), "--check"])
            self.assertEqual((out / "preserve").read_text(), "original")
            with self.assertRaisesRegex(SystemExit, "outside the component"):
                runner.main([str(case), "--out", str(ROOT / "refused-evolution-output"), "--check"])
            self.assertFalse((ROOT / "refused-evolution-output").exists())

    def test_dirty_source_and_pin_mismatch_refuse_before_output(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp) / "out"
            args = [str(case), "--out", str(out)]
            with mock.patch.object(runner, "component_commit", return_value="a" * 40 + "-dirty"):
                with self.assertRaisesRegex(SystemExit, "clean and committed"):
                    runner.main(args)
            self.assertFalse(out.exists())
            with mock.patch.object(runner, "component_commit", return_value="a" * 40), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": "wrong"}):
                with self.assertRaisesRegex(SystemExit, "source pin"):
                    runner.main(args)
            self.assertFalse(out.exists())

    def test_thread_count_exceeding_affinity_refuses_before_output(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            value = example()
            value["numerics"]["threads"] = 2
            case, out = self.write_case(tmp, value), Path(tmp)/"out"
            with mock.patch.object(runner.os, "sched_getaffinity", return_value={0}, create=True):
                with self.assertRaisesRegex(SystemExit, "CPU affinity"):
                    runner.main([str(case), "--out", str(out), "--check"])
            self.assertFalse(out.exists())

    def test_complete_finite_results_and_nonfinite_failures_are_journalled(self):
        for result, expected in (({"status": "reached_stop", "energy": 1.0}, 0),
                                 ({"status": "resolved_cutoff", "time": 0.002}, 0),
                                 ({"status": "safety_failure", "time": 0.002}, 1),
                                 ({"status": "reached_stop", "energy": float("nan")}, 1),
                                 ({"status": "reached_stop", "energy": float("inf")}, 1)):
            runner = runner_module()
            with self.subTest(result=result), tempfile.TemporaryDirectory() as tmp:
                case, out = self.write_case(tmp), Path(tmp) / "out"
                with contextlib.ExitStack() as stack:
                    self.native_guards(runner, stack)
                    stack.enter_context(mock.patch.object(runner, "solve_case", return_value=result))
                    self.assertEqual(runner.main([str(case), "--out", str(out)]), expected)
                manifest = json.loads((out / "run-manifest.json").read_text())
                self.assertEqual(manifest["case_fields_used"], runner.CASE_FIELDS_USED)
                self.assertIn("effective_cpu_affinity", manifest)
                self.assertEqual(manifest["threads"], 1)
                self.assertEqual(set(manifest["thread_environment"]), set(runner.THREAD_VARIABLES))
                summary = json.loads((out / "summary.json").read_text())
                events = [json.loads(row) for row in (out / "progress.jsonl").read_text().splitlines()]
                self.assertEqual(events[-1], {"event": "end", "status": summary["status"]})
                if expected == 1 and result["status"] == "reached_stop":
                    self.assertEqual(summary["status"], "nonfinite_observable")
                    self.assertIsNone(summary["energy"])

    def test_exceptions_and_interrupts_leave_final_journal_event(self):
        for error, event in ((RuntimeError("native failure"), "failed"),
                             (KeyboardInterrupt(), "interrupted"), (SystemExit(2), "interrupted")):
            runner = runner_module()
            with self.subTest(error=type(error).__name__), tempfile.TemporaryDirectory() as tmp:
                case, out = self.write_case(tmp), Path(tmp) / "out"
                with contextlib.ExitStack() as stack:
                    self.native_guards(runner, stack)
                    stack.enter_context(mock.patch.object(runner, "solve_case", side_effect=error))
                    with self.assertRaises(type(error)):
                        runner.main([str(case), "--out", str(out)])
                events = [json.loads(row) for row in (out / "progress.jsonl").read_text().splitlines()]
                self.assertEqual(events[-1]["event"], event)
                self.assertFalse((out / "summary.json").exists())

    def test_serialisation_failure_cannot_leave_a_truncated_summary(self):
        runner = runner_module()
        with tempfile.TemporaryDirectory() as tmp:
            case, out = self.write_case(tmp), Path(tmp) / "out"
            with contextlib.ExitStack() as stack:
                self.native_guards(runner, stack)
                stack.enter_context(mock.patch.object(runner, "solve_case",
                                                      return_value={"status": "reached_stop", "invalid": {1, 2}}))
                with self.assertRaises(TypeError):
                    runner.main([str(case), "--out", str(out)])
            self.assertFalse((out / "summary.json").exists())
            self.assertEqual(json.loads((out / "progress.jsonl").read_text().splitlines()[-1])["event"], "failed")


if __name__ == "__main__":
    unittest.main()
