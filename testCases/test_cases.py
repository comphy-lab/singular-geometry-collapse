"""Every committed case is valid, and the case validator names each defect."""

from __future__ import annotations

import copy
import json
import tempfile
import unittest
from unittest import mock
from pathlib import Path

from singular_geometry.cases import SCHEMA, case_problems, validate_case

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CASE = ROOT / "simulationCases" / "collapse.json"
CASE_FOLDERS = ("simulationCases", "validationCases", "verificationCases", "modelComparisonCases")


def committed_cases() -> list[tuple[Path, dict]]:
    """Every recognizable case envelope, including cases with a malformed schema tag."""
    cases = []
    for folder in CASE_FOLDERS:
        for path in sorted((ROOT / folder).rglob("*.json")):
            value = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(value, dict) and (value.get("schema") == SCHEMA
                                           or "case_id" in value or "geometry" in value):
                cases.append((path, value))
    return cases


class CommittedCaseTests(unittest.TestCase):
    def test_bad_schema_case_is_not_silently_skipped(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "simulationCases").mkdir()
            (root / "simulationCases" / "bad.json").write_text(
                json.dumps({"schema": "typo", "case_id": "bad"}), encoding="utf-8")
            with mock.patch(__name__ + ".ROOT", root):
                cases = committed_cases()
            self.assertEqual(len(cases), 1)
            self.assertTrue(any("schema" in problem for problem in case_problems(cases[0][1])))

    def test_default_case_is_committed(self) -> None:
        self.assertTrue(DEFAULT_CASE.is_file())

    def test_every_committed_case_is_valid(self) -> None:
        cases = committed_cases()
        self.assertTrue(cases)
        for path, case in cases:
            with self.subTest(case=str(path.relative_to(ROOT))):
                if case.get("physics", {}).get("problem") == "initial_flow":
                    from singular_geometry.initial_flow_cases import parse_initial_flow_case
                    parse_initial_flow_case(case)
                else:
                    self.assertEqual(case_problems(case), [])


class ValidatorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.case = json.loads(DEFAULT_CASE.read_text(encoding="utf-8"))

    def test_unhashable_geometry_kind_is_a_named_refusal(self) -> None:
        for kind in [["axisymmetric"], {"kind": "axisymmetric"}]:
            self.case["geometry"]["kind"] = kind
            self.assertTrue(any("geometry.kind" in problem for problem in case_problems(self.case)))
            with self.assertRaises(SystemExit):
                validate_case(self.case)

    def test_each_defect_is_named(self) -> None:
        defects = {
            "schema": lambda c: c.update(schema="other"),
            "case_id": lambda c: c.update(case_id=""),
            "geometry.kind": lambda c: c["geometry"].update(kind="spherical"),
            "geometry.coordinates": lambda c: c["geometry"].update(
                coordinates=list(reversed(c["geometry"]["coordinates"]))),
            "geometry.frame": lambda c: c["geometry"].update(frame="rotating"),
            "nondimensionalization": lambda c: c.update(nondimensionalization={}),
            "physics.problem": lambda c: c["physics"].update(problem=""),
            "nondimensionalization.length": lambda c: c["nondimensionalization"].update(length=None),
        }
        for name, spoil in defects.items():
            case = copy.deepcopy(self.case)
            spoil(case)
            with self.subTest(defect=name):
                problems = case_problems(case)
                self.assertTrue(any(name in problem for problem in problems), problems)
                with self.assertRaises(SystemExit):
                    validate_case(case)

    def test_other_problem_and_planar_geometry_are_refused(self) -> None:
        self.case["geometry"].update(kind="planar", coordinates=["x", "y"])
        self.case["physics"]["problem"] = "drop-impact"
        problems = case_problems(self.case)
        self.assertTrue(any("axisymmetric" in problem for problem in problems))
        self.assertTrue(any("physics.problem" in problem for problem in problems))

    def test_every_problem_is_reported_together(self) -> None:
        problems = case_problems({"schema": "other", "geometry": {}, "physics": {}})
        for field in ("schema", "case_id", "geometry.kind", "geometry.frame",
                      "nondimensionalization", "physics"):
            self.assertTrue(any(field in problem for problem in problems), (field, problems))

    def test_a_non_object_is_refused(self) -> None:
        self.assertEqual(case_problems([]), ["the case is not a JSON object"])


if __name__ == "__main__":
    unittest.main()
