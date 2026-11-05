"""Pure references and runner contracts; these do not execute native FEM work."""

import contextlib
from copy import deepcopy
import importlib.util
import io
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from singular_geometry.operator_cases import operator_case, validate_operator_case
from singular_geometry.paraboloid_cases import PIN

ROOT = Path(__file__).resolve().parents[1]
STUDY = ROOT/"verificationCases/paraboloid_operators"


def load(name, filename):
    spec = importlib.util.spec_from_file_location(name, STUDY/filename)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


reference = load("paraboloid_operator_reference", "reference.py")


class ReferenceTests(unittest.TestCase):
    def test_equal_diffusivity_has_independent_cosine_eigenvalue(self):
        ref = reference.ShearReference(rho_l=1, rho_g=.1, mu_l=.1, mu_g=.01)
        rate = ref.decay_rate()
        self.assertAlmostEqual(rate, .1*(math.pi/2)**2, places=14)
        for z, phase in ((-.5, "liquid"), (.5, "gas")):
            self.assertAlmostEqual(ref.velocity(z, 1, phase=phase, rate=rate),
                                   math.cos(math.pi*z/2)*math.exp(-rate), places=14)

    def test_shear_satisfies_diffusion_and_interface_traces(self):
        ref = reference.ShearReference()
        rate = ref.decay_rate()
        self.assertLess(abs(ref.traction_residual(rate)), 1e-14)
        for phase, rho, mu, z in (("liquid", ref.rho_l, ref.mu_l, -.4),
                                   ("gas", ref.rho_g, ref.mu_g, .4)):
            self.assertAlmostEqual(ref.velocity(0, 1/rate, phase=phase, rate=rate), math.exp(-1))
            h = 1e-4
            f = lambda coordinate: ref.velocity(coordinate, .7, phase=phase, rate=rate)
            self.assertAlmostEqual(-rho*rate*f(z), mu*(f(z+h)-2*f(z)+f(z-h))/h**2, delta=1e-8)
        self.assertEqual(ref.velocity(-1, 0, phase="liquid", rate=rate), 0)
        self.assertEqual(ref.velocity(1, 0, phase="gas", rate=rate), 0)

    def test_revolved_volume_and_reservoir_closure(self):
        volume = reference.revolved_polyline_volume([(0, -1), (1, 0), (0, 1)])
        self.assertAlmostEqual(volume, 2*math.pi/3)  # Two unit cones.
        reservoir = reference.revolved_polyline_volume([(0, 0), (1, 0)], reservoir_height=3)
        self.assertAlmostEqual(reservoir, 3*math.pi)
        with self.assertRaises(ValueError):
            reference.revolved_polyline_volume([(0, 0), (1, 0)])
        points = reference.reservoir_neck_profile()
        self.assertEqual(points[0], (0, -4))
        self.assertEqual(points[-1], (1, 0))
        self.assertGreater(reference.revolved_polyline_volume(points, reservoir_height=3), 3*math.pi)


class OperatorCasesTests(unittest.TestCase):
    def test_bounded_bubble_protocol_rejects_unbudgeted_bulk_refinement(self):
        original = operator_case("laplace_bubble")
        validate_operator_case(original)
        for size in (.039, .035, .02, .01):
            refined = deepcopy(original)
            refined["numerics"]["mesh_size"] = size
            with self.assertRaisesRegex(ValueError, "bounded 250000-DOF protocol"):
                validate_operator_case(refined)
        for operator in ("viscous_decay", "gas_neck_surgery"):
            refined = operator_case(operator)
            refined["numerics"]["mesh_size"] = .01
            validate_operator_case(refined)

    def test_single_fixed_protocols_validate(self):
        for operator in ("viscous_decay", "laplace_bubble", "gas_neck_surgery"):
            validate_operator_case(operator_case(operator))

    def test_loosened_guards_and_unimplemented_modes_refused(self):
        for operator in ("viscous_decay", "laplace_bubble", "gas_neck_surgery"):
            original = operator_case(operator)
            changed = deepcopy(original)
            name = next(iter(changed["limits"]))
            changed["limits"][name] *= 10
            with self.assertRaises(ValueError):
                validate_operator_case(changed)
            changed = deepcopy(original)
            changed["numerics"]["threads"] = 2
            with self.assertRaises(ValueError):
                validate_operator_case(changed)
        with self.assertRaises(ValueError):
            operator_case("implicit_sweep")


class RunnerTests(unittest.TestCase):
    def test_check_is_native_free_and_does_not_create_output(self):
        runner = load("paraboloid_operator_runner", "run_operators.py")
        for operator in ("viscous_decay", "laplace_bubble", "gas_neck_surgery"):
            with self.subTest(operator=operator), tempfile.TemporaryDirectory() as tmp:
                case, output = Path(tmp)/"case.json", Path(tmp)/"out"
                case.write_text(json.dumps(operator_case(operator)))
                with mock.patch.object(runner, "native_path", side_effect=AssertionError("native")), \
                        contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(runner.main([str(case), "--out", str(output), "--check"]), 0)
                self.assertFalse(output.exists())

    def test_native_exception_is_preserved_in_summary(self):
        runner = load("paraboloid_operator_runner", "run_operators.py")
        with tempfile.TemporaryDirectory() as tmp:
            case, output = Path(tmp)/"case.json", Path(tmp)/"out"
            case.write_text(json.dumps(operator_case("viscous_decay")))
            with mock.patch.object(runner, "component_commit", return_value="a"*40), \
                    mock.patch.object(runner, "pyoomph_revision", return_value={"commit": PIN}), \
                    mock.patch.object(runner, "native_path", return_value="/pinned/pyoomph"), \
                    mock.patch.object(runner, "solve_case", side_effect=RuntimeError("fixture failed")):
                with self.assertRaisesRegex(RuntimeError, "fixture failed"):
                    runner.main([str(case), "--out", str(output)])
            result = json.loads((output/"summary.json").read_text())
            self.assertEqual(result["status"], "failed")
            self.assertEqual(result["error"]["error_type"], "RuntimeError")
