"""Independent polynomial checks for direct quadratic-gradient evolution diagnostics."""

import unittest
import importlib.util
import hashlib
from pathlib import Path
import tempfile

from singular_geometry.evolution import plug_reference, read_verified_vtu

HAS_NUMPY = importlib.util.find_spec("numpy") is not None
if HAS_NUMPY:
    import numpy as np
    from singular_geometry.evolution_geometry import QuadraticGeometry, quadratic_signature


def quadratic_strip():
    points, cells, lookup = [], [], {}

    def node(r, z):
        key = (r, z)
        if key not in lookup:
            lookup[key] = len(points)
            points.append(key)
        return lookup[key]

    for i in range(4):
        a, b = i/4, (i+1)/4
        for vertices in [((a, 0.), (b, 0.), (b, 1.)),
                         ((a, 0.), (b, 1.), (a, 1.))]:
            ids = [node(*v) for v in vertices]
            for x, y in ((0, 1), (1, 2), (2, 0)):
                ids.append(node((vertices[x][0]+vertices[y][0])/2,
                                (vertices[x][1]+vertices[y][1])/2))
            cells.append(ids)
    return np.asarray(points), np.asarray(cells)


@unittest.skipUnless(HAS_NUMPY, "quadratic geometry checks require numpy")
class EvolutionGeometryTests(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("meshio"), "source reader requires meshio")
    def test_verified_triangle6_reader_uses_the_pinned_path_api(self):
        import meshio

        points, cells = quadratic_strip()
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            source = folder/"source.vtu"
            meshio.write(source, meshio.Mesh(np.column_stack((points, np.zeros(len(points)))),
                                            [("triangle6", cells)],
                                            point_data={"phi": points[:, 1]}))
            expected = hashlib.sha256(source.read_bytes()).hexdigest()
            output = folder/"output"
            output.mkdir()
            read = read_verified_vtu(source, expected, output)
            np.testing.assert_array_equal(read.cells[0].data, cells)
            np.testing.assert_allclose(read.point_data["phi"], points[:, 1])
            self.assertEqual(hashlib.sha256((output/"initial-potential-source.vtu").read_bytes()).hexdigest(), expected)
            with self.assertRaisesRegex(ValueError, "immutable snapshot"):
                read_verified_vtu(source, "0"*64, output)

    def test_transfer_signature_retains_midpoint_incidence(self):
        correct = np.array([[0, 1, 2, 3, 4, 5]])
        reversed_orientation = np.array([[0, 2, 1, 5, 4, 3]])
        wrong_midpoints = np.array([[0, 1, 2, 4, 3, 5]])
        self.assertEqual(quadratic_signature(correct), quadratic_signature(reversed_orientation))
        self.assertNotEqual(quadratic_signature(correct), quadratic_signature(wrong_midpoints))

    def test_direct_polynomial_gradient_and_uniform_vertical_deformation(self):
        points, cells = quadratic_strip()
        geometry = QuadraticGeometry(points, cells, radius=1., bottom=0.)
        stretched = points.copy()
        stretched[:, 1] *= 1.2
        r, z = stretched.T
        # Its exact gradient is (2r, 2z); axis ur=0 and top speed<=sqrt(4+4*1.2^2).
        result = geometry.measure(stretched, r*r+z*z)
        self.assertLess(result["axis_max_abs_ur"], 1e-12)
        self.assertAlmostEqual(result["axis_max_abs_uz"], 2.4, places=11)
        self.assertAlmostEqual(result["minimum_relative_jacobian"], 1.2, places=11)
        self.assertAlmostEqual(result["apex_z"], 1.2, places=11)
        self.assertEqual(result["apex_radius"], None)

    def test_folded_mesh_and_radial_mesh_motion_refused(self):
        points, cells = quadratic_strip()
        geometry = QuadraticGeometry(points, cells, radius=1., bottom=0.)
        points[:, 1] *= -1
        with self.assertRaisesRegex(ValueError, "inverted"):
            geometry.measure(points, np.zeros(len(points)))
        points, _ = quadratic_strip()
        points[0, 0] += .01
        with self.assertRaisesRegex(ValueError, "radial mesh"):
            geometry.measure(points, np.zeros(len(points)))

class PlugReferenceTests(unittest.TestCase):
    def test_accelerating_plug_exact_bernoulli(self):
        for t in (0., .03, .1):
            speed, height, offset = plug_reference(t)
            self.assertAlmostEqual(speed, 1+t)
            self.assertAlmostEqual(height, 1+t+t*t/2)
            # phi_t + |grad phi|^2/2 vanishes at z=H; evaluated independently.
            offset_derivative = -1.5-2*t-t*t
            self.assertAlmostEqual(height+offset_derivative+speed*speed/2, 0.)
            self.assertAlmostEqual(offset, -1.5*t-t*t-t**3/3)


if __name__ == "__main__":
    unittest.main()
