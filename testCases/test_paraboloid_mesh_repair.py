"""Exercise the emitted cavity geometry and quality refusals without native meshing."""

import ast
import importlib.util
import json
import math
from pathlib import Path
from types import SimpleNamespace
import unittest

from singular_geometry.paraboloid import Paraboloid

SOURCE = Path(__file__).resolve().parents[1]/"src/singular_geometry/paraboloid_dynamics.py"
TREE = ast.parse(SOURCE.read_text())
HAS_NUMPY = importlib.util.find_spec("numpy") is not None


def extracted_function(name, namespace):
    """Compile only the actual nested function; never execute the native solve body."""
    nodes = [n for n in ast.walk(TREE) if isinstance(n, ast.FunctionDef) and n.name == name]
    if len(nodes) != 1:
        raise AssertionError(f"expected one {name}")
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(SOURCE), "exec"), namespace)
    return namespace[name]


def radial_derivative(points, parameter):
    s = parameter
    weights = (-1.5*s*s+2*s-.5, 4.5*s*s-5*s,
               -4.5*s*s+4*s+.5, 1.5*s*s-s)
    return math.fsum(p*w for p, w in zip(points, weights))


def minimum_segment_derivative(points):
    c = radial_derivative(points, 0.)
    end = radial_derivative(points, 1.)
    middle = radial_derivative(points, .5)
    a = 2*(end+c-2*middle)
    b = end-c-a
    parameters = [0., 1.]
    if a and 0 < -b/(2*a) < 1:
        parameters.append(-b/(2*a))
    return min(radial_derivative(points, s) for s in parameters)


class CavitySamplingTests(unittest.TestCase):
    def test_coarse_outer_spacing_reproduces_radial_reversal(self):
        controls = [126/128, 127/128, 1., 1.+3/32]
        self.assertAlmostEqual(radial_derivative(controls, 1/3), -5/768)
        self.assertLess(minimum_segment_derivative(controls), 0)

    def test_actual_initial_sampler_preserves_joins_and_radial_monotonicity(self):
        class CapturedSpline(Exception):
            pass

        class Template:
            def __init__(self):
                self.gmsh_options = {}

            def is_first_time(self):
                return True

            def point(self, r, z, *, size):
                return r, z

            def spline(self, points, *, name):
                self.points = points
                raise CapturedSpline

        for radius in (2., 2.+1e-12, 2.001, 2.1, 2.5, math.pi, 4.-1e-9, 4.):
            with self.subTest(radius=radius):
                cavity = Paraboloid(1, outer_radius=radius)
                namespace = {"math": math, "flat": False, "cavity": cavity, "radius": radius,
                             "numerics": {"min_mesh_size": .00125, "mesh_size": .15,
                                          "interface_size": .04}}
                define = extracted_function("define_geometry", namespace)
                template = Template()
                with self.assertRaises(CapturedSpline):
                    define(template)
                rs = [p[0] for p in template.points]
                self.assertEqual((rs[0], rs[-1]), (0., radius))
                self.assertIn(.75, rs)
                self.assertIn(1., rs)
                self.assertTrue(all(a < b for a, b in zip(rs, rs[1:])))
                gaps = [b-a for a, b in zip(rs, rs[1:])]
                self.assertGreater(min(gaps)/max(gaps), .99)
                for r, z in template.points:
                    self.assertEqual(z, cavity.height(r))
                # Match the spline's linearly extrapolated phantom endpoints.
                padded = [2*rs[0]-rs[1], *rs, 2*rs[-1]-rs[-2]]
                for i in range(len(padded)-3):
                    self.assertGreater(minimum_segment_derivative(padded[i:i+4]), 0)


@unittest.skipUnless(HAS_NUMPY, "quality checks require numpy")
class CavityQualityTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from singular_geometry.evolution_geometry import basis_derivative
        self.np = np
        self.events = []
        self.template = SimpleNamespace(remesh_count=0)
        self.quality = extracted_function("phase_quality", {
            "np": np, "math": math, "basis_derivative": basis_derivative,
            "record": self.events.append, "template": self.template})
        self.reference = [(0, 0), (1, 0), (0, 1), (.5, 0), (.5, .5), (0, .5)]

    def problem(self, points, cells):
        np = self.np
        cache = SimpleNamespace(elem_indices=np.asarray(cells), elem_types=np.full(len(cells), 9),
                                get_coordinates=lambda: np.asarray(points, dtype=float).T,
                                get_data=lambda field: np.ones(len(points)))
        return SimpleNamespace(get_cached_mesh_data=lambda *args, **kwargs: cache)

    def test_valid_and_uniformly_mirrored_geometry_remain_valid(self):
        for points in (self.reference, [(x, -y) for x, y in self.reference]):
            self.assertGreater(self.quality(self.problem(points, [list(range(6))]), "liquid"), 0)
        self.assertEqual(self.events, [])

    def test_bad_geometry_keeps_refusal_and_identifies_current_cells(self):
        folded = list(self.reference)
        folded[3] = (.5, 1.5)
        points = self.reference + [(x+2, y) for x, y in folded] + [(x+4, y) for x, y in folded]
        cells = [list(range(offset, offset+6)) for offset in (0, 6, 12)]
        self.template.remesh_count = 3
        with self.assertRaisesRegex(ValueError, "folded or singular quadratic element"):
            self.quality(self.problem(points, cells), "gas")
        self.assertEqual(len(self.events), 1)
        event, = self.events
        self.assertEqual(event["event"], "mesh_quality_failure")
        self.assertEqual(event["phase"], "gas")
        self.assertEqual(event["remesh_count"], 3)
        self.assertEqual(event["diagnostic_reference_sign"], 1)
        self.assertFalse(event["orientation_ambiguous"])
        self.assertEqual(event["bad_element_count"], 2)
        self.assertEqual(event["first_bad_element"], 1)
        self.assertEqual(event["coordinates"], [list(p) for p in points[6:12]])
        self.assertEqual(len(event["sampled_determinants"]), 7)
        self.assertLess(min(event["sampled_determinants"]), 0)
        json.dumps(event, allow_nan=False)
        self.events.clear()
        with self.assertRaisesRegex(ValueError, "folded or singular quadratic element"):
            self.quality(self.problem([(x, 0) for x, _ in self.reference], [list(range(6))]), "liquid")
        self.assertIsNone(self.events[0]["bad_element_count"])
        self.assertEqual(self.events[0]["definite_invalid_elements"], [0])
        self.assertEqual(self.events[0]["first_bad_element"], 0)
        json.dumps(self.events[0], allow_nan=False)

    def test_faulty_first_element_does_not_blame_healthy_elements(self):
        folded = list(self.reference)
        folded[5] = (0, -.5)  # Invert the first sampled Jacobian while keeping valid corners.
        for first in ([(x, -y) for x, y in self.reference],
                      [(x, 0) for x, _ in self.reference], folded):
            with self.subTest(first=first):
                self.events.clear()
                points = first + [(x+offset, y) for offset in (2, 4, 6, 8)
                                  for x, y in self.reference]
                cells = [list(range(offset, offset+6)) for offset in range(0, 30, 6)]
                with self.assertRaisesRegex(ValueError, "folded or singular quadratic element"):
                    self.quality(self.problem(points, cells), "liquid")
                event, = self.events
                self.assertEqual(event["diagnostic_reference_sign"], 1)
                self.assertEqual(event["bad_element_count"], 1)
                self.assertEqual(event["first_bad_element"], 0)
                self.assertEqual(event["coordinates"], [list(p) for p in first])
                self.assertLessEqual(min(event["sampled_determinants"]), 0)
                json.dumps(event, allow_nan=False)

    def test_tied_orientation_reports_classes_without_arbitrary_blame(self):
        points = self.reference + [(x+2, -y) for x, y in self.reference]
        with self.assertRaisesRegex(ValueError, "folded or singular quadratic element"):
            self.quality(self.problem(points, [list(range(6)), list(range(6, 12))]), "gas")
        event, = self.events
        self.assertTrue(event["orientation_ambiguous"])
        self.assertIsNone(event["diagnostic_reference_sign"])
        self.assertEqual(event["orientation_classes"], {"positive": [0], "negative": [1],
                                                       "degenerate": []})
        self.assertIsNone(event["bad_element_count"])
        self.assertEqual(event["definite_invalid_elements"], [])
        self.assertIsNone(event["first_bad_element"])
        self.assertIsNone(event["coordinates"])
        self.assertIsNone(event["sampled_determinants"])
        json.dumps(event, allow_nan=False)
