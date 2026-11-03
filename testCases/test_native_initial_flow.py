"""Optional native checks; enable only inside an admitted build/verification allocation."""

import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from testCases.test_initial_flow import example


ROOT = Path(__file__).resolve().parents[1]
ENABLED = os.environ.get("SJS_NATIVE_TESTS") == "1" and importlib.util.find_spec("pyoomph") is not None


@unittest.skipUnless(ENABLED, "requires admitted native verification and SJS_NATIVE_TESTS=1")
class NativeInitialFlowTests(unittest.TestCase):
    def solve(self, manufactured):
        code = """
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path('src').resolve()))
from singular_geometry.initial_flow_cases import parse_initial_flow_case
from singular_geometry.initial_flow import solve_initial_flow
case=json.loads(sys.argv[1]);cavity,flow,_=parse_initial_flow_case(case)
result=solve_initial_flow(cavity,flow,Path(sys.argv[2]),mesh_size=0.5,apex_size=0.01,
                          manufactured=sys.argv[3]=='true',compiler='system')
Path(sys.argv[4]).write_text(json.dumps(result))
"""
        with tempfile.TemporaryDirectory() as tmp:
            output, result = Path(tmp)/"output", Path(tmp)/"result.json"
            completed = subprocess.run([sys.executable, "-B", "-c", code, json.dumps(example()),
                                        str(output), str(manufactured).lower(), str(result)],
                                       cwd=ROOT, capture_output=True, text=True, timeout=300)
            self.assertEqual(completed.returncode, 0, completed.stdout[-3000:] + completed.stderr[-3000:])
            return json.loads(result.read_text())

    def test_manufactured_point_source_and_neumann_sign(self):
        result = self.solve(True)
        values = result["integrals"]
        for name in ["gradient", "potential"]:
            self.assertLess(values[name+"_error_sq"] / values["reference_"+name+"_sq"], 0.1**2)
        errors = sum(b["flux_error_sq"] for b in result["boundaries"].values())
        normal = sum(b["prescribed_flux_sq"] for b in result["boundaries"].values())
        self.assertLess(errors / normal, 0.2**2)
        self.assertLess(abs(result["mean_potential"]), 1e-8)

    def test_prescribed_normal_field_has_small_independent_flux_error(self):
        result = self.solve(False)
        boundaries = result["boundaries"].values()
        self.assertLess(abs(sum(b["prescribed_flux"] for b in boundaries)), 0.01)
        self.assertLess(abs(sum(b["recovered_flux"] for b in result["boundaries"].values())), 0.05)
        self.assertGreater(result["integrals"]["kinetic_energy"], 0)


if __name__ == "__main__":
    unittest.main()
