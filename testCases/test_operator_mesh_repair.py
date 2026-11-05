"""Software-only geometry refusals and local sizing; no native meshing occurs."""

from copy import deepcopy
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

STUDY = Path(__file__).resolve().parents[1]/"verificationCases/paraboloid_operators"
spec = importlib.util.spec_from_file_location("operator_mesh_repair", STUDY/"operators.py")
operators = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = operators
sys.path.insert(0, str(STUDY))
try:
    spec.loader.exec_module(operators)
finally:
    sys.path.remove(str(STUDY))

RIGHT_TRIANGLE = [(0, 0), (1, 0), (0, 1), (.5, 0), (.5, .5), (0, .5)]
CELL = [0, 1, 2, 3, 4, 5]


class QualityTests(unittest.TestCase):
    def test_bubble_background_field_has_local_grading_and_retains_bulk_cap(self):
        class Template:
            def __init__(self):
                self.gmsh_options = {}

            def add_mesh_size_field(self, kind, **options):
                self.kind, self.expression = kind, options["F"]
                return 17

            def set_mesh_size_background_field(self, field):
                self.background = field

        template = Template()
        operators._bubble_mesh_sizing(template, .04, 1)
        self.assertEqual(template.kind, "MathEval")
        self.assertEqual(template.background, 17)
        self.assertEqual(template.gmsh_options["Mesh.MeshSizeFromPoints"], 0)
        self.assertEqual(template.gmsh_options["Mesh.MeshSizeExtendFromBoundary"], 0)
        # Evaluate only the expression emitted by this helper, with no builtins.
        names = {"__builtins__": {}, "Min": min, "Abs": abs, "Sqrt": math.sqrt}
        for radius, expected in ((1, .02), (.96, .03), (1.04, .03), (.92, .04), (1.08, .04), (3, .04)):
            for x, y in ((radius, 0), (0, -radius)):
                size = eval(template.expression, names, {"x": x, "y": y})
                self.assertAlmostEqual(size, expected)
                self.assertGreaterEqual(size, template.gmsh_options["Mesh.MeshSizeMin"])
                self.assertLessEqual(size, template.gmsh_options["Mesh.MeshSizeMax"])

    def test_bubble_geometry_receipt_uses_elements_and_retains_input_mesh_hash(self):
        points = [(0, -1), (.6, -.8), (1, 0), (.6, .8), (0, 1)]
        cache = SimpleNamespace(elem_indices=[[0, 1, 2], [2, 3, 4]],
                                get_coordinates=lambda: SimpleNamespace(T=points))
        problem = SimpleNamespace(ndof=lambda: 123)
        with tempfile.TemporaryDirectory() as temp:
            mesh = Path(temp)/"mesh.msh"; mesh.write_bytes(b"mesh evidence")
            with patch.object(operators, "_cache", return_value=cache):
                record = operators._bubble_discretisation(problem, SimpleNamespace(_meshfile=mesh), .04)
        self.assertEqual(record["interface_elements"], 2)
        self.assertAlmostEqual(record["minimum_interface_chord_length"], math.sqrt(2))
        self.assertAlmostEqual(record["maximum_interface_chord_length"], math.sqrt(2))
        self.assertEqual(record["source_mesh"]["sha256"], hashlib.sha256(b"mesh evidence").hexdigest())
        self.assertEqual(record["degrees_of_freedom"], 123)

    def test_affine_and_curved_positive_maps_have_known_determinants(self):
        self.assertEqual(operators._quadratic_determinants(RIGHT_TRIANGLE), [1.0]*7)
        # Map X=x, Y=y+x^2/4 has det(J)=1, while its lower edge is curved.
        curved = [(x, y+x*x/4) for x, y in RIGHT_TRIANGLE]
        for value in operators._quadratic_determinants(curved):
            self.assertAlmostEqual(value, 1)
        self.assertGreater(operators._triangle_quality(curved, [CELL], "gas"), 0)
        mirrored = [(x, -y) for x, y in RIGHT_TRIANGLE]
        self.assertGreater(operators._triangle_quality(mirrored, [CELL], "gas"), 0)

    def test_folded_midpoint_with_valid_corners_keeps_phase_element_and_source(self):
        points = deepcopy(RIGHT_TRIANGLE)
        points[3] = (.5, 1.5)
        # Corner area remains +1/2; a corner-only quality check would miss the fold.
        self.assertEqual(points[:3], RIGHT_TRIANGLE[:3])
        source = {"path": "/private/run/_gmsh/ReservoirMesh.msh", "sha256": "a"*64}
        events = []
        with self.assertRaisesRegex(ValueError, "folded verification mesh in liquid"):
            operators._triangle_quality(points, [CELL], "liquid", record=events.append,
                source_mesh=source, stage="initial_before_projection")
        event, = events
        self.assertEqual(event["phase"], "liquid")
        self.assertEqual(event["source_mesh"], source)
        self.assertEqual(event["invalid_elements"], 1)
        self.assertEqual(event["offending_element"]["coordinates"], [list(p) for p in points])
        self.assertEqual(event["offending_element"]["node_indices"], CELL)
        self.assertLess(min(event["offending_element"]["sampled_determinants"]), 0)
        self.assertEqual(event["coordinate_state"], "after_macro_element_mapping")
        self.assertEqual(event["index_space"], "pyoomph_mesh_cache")
        self.assertEqual(event["source_mesh_role"], "gmsh_input_provenance_only")
        json.dumps(event, allow_nan=False)

    def test_inverted_first_element_is_blamed_using_phase_majority(self):
        points = [(x, -y) for x, y in RIGHT_TRIANGLE]
        points += [(x+2, y) for x, y in RIGHT_TRIANGLE]
        points += [(2*x+4, y) for x, y in RIGHT_TRIANGLE]
        cells = [[node+offset for node in CELL] for offset in (0, 6, 12)]
        events = []
        with self.assertRaisesRegex(ValueError, "cache_element=0"):
            operators._triangle_quality(points, cells, "gas", record=events.append)
        event, = events
        self.assertEqual(event["reference_sign"], 1)
        self.assertEqual(event["invalid_elements"], 1)
        self.assertEqual(event["offending_element"]["index"], 0)

    def test_tied_or_degenerate_orientation_refuses_without_false_attribution(self):
        points = RIGHT_TRIANGLE+[(x+2, -y) for x, y in RIGHT_TRIANGLE]
        for coordinates, cells in ((points, [CELL, [i+6 for i in CELL]]),
                                   ([(x, 0) for x, _ in RIGHT_TRIANGLE], [CELL])):
            events = []
            with self.assertRaisesRegex(ValueError, "ambiguous verification mesh orientation"):
                operators._triangle_quality(coordinates, cells, "gas", record=events.append)
            event, = events
            self.assertTrue(event["orientation_ambiguous"])
            self.assertIsNone(event["invalid_elements"])
            self.assertNotIn("offending_element", event)

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "numpy unavailable")
    def test_phase_forwards_mapped_coordinate_and_current_source_identity(self):
        import numpy as np

        class Cache:
            elem_types = np.array([9])
            elem_indices = np.array([CELL])

            def get_coordinates(self):
                return np.array(RIGHT_TRIANGLE).T

            def get_data(self, name):
                return np.zeros(6) if name.startswith("velocity") else np.ones(6)

        class Problem:
            def get_cached_mesh_data(self, name, **kwargs):
                return Cache()

            def get_mesh(self, name):
                return SimpleNamespace(evaluate_observable=lambda key: 1.0)

        events = []
        source = {"path": "/private/run/remeshed.msh", "sha256": "b"*64}
        values = operators._phase(Problem(), "gas", record=events.append,
                                  source_mesh=source, stage="after_surgery_transfer")
        self.assertGreater(values["minimum_sampled_scaled_jacobian"], 0)
        self.assertEqual(events[0]["source_mesh"], source)
        self.assertEqual(events[0]["stage"], "after_surgery_transfer")
        self.assertEqual(events[0]["index_space"], "pyoomph_mesh_cache")

    def test_initial_check_uses_geometry_before_projection_fields_exist(self):
        class GeometryCache:
            elem_types = [9]
            elem_indices = [CELL]

            def get_coordinates(self):
                return SimpleNamespace(T=RIGHT_TRIANGLE)

            def get_data(self, _name):
                raise AssertionError("projection field was read before its solve")

        class Problem:
            def get_cached_mesh_data(self, name, **_kwargs):
                self.reads.append(name)
                return GeometryCache()

            def solve(self, **_kwargs):
                raise AssertionError("initial geometry check must not solve")

        problem, events = Problem(), []
        problem.reads = []
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"initial.msh"
            path.write_bytes(b"synthetic source-mesh identity for a software test")
            operators._initial_mesh_validity(problem, SimpleNamespace(_meshfile=str(path)), events.append)
            self.assertEqual(problem.reads, ["liquid", "gas"])
            self.assertEqual([row["stage"] for row in events], ["initial_before_projection"]*2)
            self.assertTrue(all(row["invalid_elements"] == 0 for row in events))
            expected_hash = hashlib.sha256(path.read_bytes()).hexdigest()
            self.assertTrue(all(row["source_mesh"]["sha256"] == expected_hash for row in events))


class SizingTests(unittest.TestCase):
    def test_ordinary_remesh_drops_inherited_point_sizes_without_rewriting_geometry(self):
        chains = [SimpleNamespace(points=[(0, -4), (.01, -3.99), (0, -2.4)],
                                  suggested_sizes=[.000117, .00175, .000117]),
                  SimpleNamespace(points=[(0, -2), (.3, -1), (1, 0)],
                                  suggested_sizes=[.000117, .027, .04])]
        original = deepcopy(chains)

        class Template:
            def __init__(self):
                self._point_size_hash = {}

            def spline_from_chain(self, chain, name, *, size=None):
                sizes = chain.suggested_sizes if size is None else [size]*len(chain.points)
                points = [object() for _ in chain.points]
                self._point_size_hash.update(zip(points, sizes))
                return SimpleNamespace(points=points, coordinates=chain.points, name=name,
                                       point_sizes=sizes)

        for has_plan, bulk_size in ((False, .04), (True, .04), (False, .15), (True, .15)):
            with self.subTest(has_plan=has_plan, bulk_size=bulk_size):
                boundaries = SimpleNamespace(has_plan=has_plan, interface_chains=chains)
                template = Template()
                curves = operators._reconnected_interfaces(template, boundaries, bulk_size)
                self.assertEqual(len(curves), 2)
                for curve, chain in zip(curves, chains):
                    self.assertIs(curve.coordinates, chain.points)
                    self.assertEqual(curve.name, "interface")
                    self.assertEqual(curve.point_sizes, chain.suggested_sizes
                                     if has_plan else [bulk_size]*len(chain.points))
                self.assertEqual(template._interface_size_request["has_plan"], has_plan)
                self.assertEqual(template._interface_size_request["size_argument"],
                                 None if has_plan else bulk_size)
                self.assertEqual(chains, original)

    def test_sizing_evidence_records_actual_cached_sizes_without_assuming_bulk(self):
        class Point:
            def __init__(self, coordinates):
                self.x = coordinates

        template = SimpleNamespace(mesh_size_factor=.5,
            gmsh_options={"Mesh.MeshSizeMax": .04},
            _point_size_hash={Point((0, -4, 0)): .002, Point((1, 0, 0)): .02})
        template._interface_size_request = {"has_plan": False, "size_argument": .04, "bulk_cap": .04}
        template._interface_sizing_points = set(template._point_size_hash)
        evidence = operators._sizing_record(template, "after_surgery_transfer", .04)
        self.assertEqual(evidence["point_size_policy"], "ordinary_bulk_cap")
        self.assertEqual(evidence["mesh_size_factor"], .5)
        self.assertEqual(evidence["maximum_mesh_size"], .04)
        points = evidence["point_sizes_before_curvature_and_background_fields"]
        self.assertEqual([p["mesh_size"] for p in points], [.002, .02])
        self.assertEqual(points[0]["coordinates"], [0, -4, 0])
        self.assertFalse(evidence["ordinary_point_sizes_match_bulk"])
        self.assertEqual(evidence["ordinary_point_size_exceptions"], 1)
        template._point_size_hash = dict.fromkeys(template._interface_sizing_points, .02)
        self.assertTrue(operators._sizing_record(template, "after_ordinary_quality_remesh", .04)
                        ["ordinary_point_sizes_match_bulk"])
        json.dumps(evidence, allow_nan=False)

    def test_sizing_restricts_current_interfaces_and_axes_without_changing_bulk_cap(self):
        class Template:
            gmsh_options = {}

            def __init__(self):
                self.fields = []

            def add_mesh_size_field(self, kind, **kwargs):
                self.fields.append((kind, kwargs))
                return len(self.fields)

            def set_mesh_size_background_field(self, tag):
                self.background = tag

        template = Template()
        interfaces, axes = ["bubble", "reservoir"], ["gas-a", "gas-b", "liquid-a", "liquid-b"]
        operators._surgery_mesh_sizing(template, interfaces, axes, .04, .03)
        self.assertEqual(template.gmsh_options["Mesh.MeshSizeMax"], .04)
        self.assertEqual(template.gmsh_options["Mesh.MeshSizeFromCurvature"], 96)
        self.assertGreater(template.gmsh_options["Mesh.MeshSizeMin"], 0)
        self.assertLess(template.gmsh_options["Mesh.MeshSizeMin"], .03/8)
        self.assertEqual(template.fields[1], ("Restrict", {"InField": 1, "CurvesList": interfaces}))
        self.assertEqual(template.fields[2], ("Distance", {"CurvesList": interfaces, "Sampling": 400}))
        self.assertEqual(template.fields[4], ("Restrict", {"InField": 4, "CurvesList": axes}))
        self.assertEqual(template.fields[-1], ("Min", {"FieldsList": [2, 5]}))
        self.assertEqual(template.background, 6)
