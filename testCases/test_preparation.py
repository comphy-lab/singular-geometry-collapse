"""Geometry and compatible-flow checks against independent identities."""

import math
import unittest

from singular_geometry.preparation import Cavity, NormalFlow, cone_degree, integrate


class PreparationTests(unittest.TestCase):
    def cavity(self, **changes):
        values = dict(kind="cone", depth=3.5, width=1.0, closure_width=0.5,
                      rounding=0.02, beta0_deg=35.0, domain_radius=5.0, bottom_z=-6.0)
        values.update(changes)
        return Cavity(**values)

    def test_geometry_endpoints_and_curvature(self):
        cavity = self.cavity()
        self.assertEqual(cavity.height(0), -3.5)
        self.assertEqual(cavity.slope(0), 0)
        self.assertEqual(cavity.height(1.5), 0)
        self.assertEqual(cavity.slope(1.5), 0)
        small = 1e-5
        inverse_radius = 2 * (cavity.height(small) - cavity.height(0)) / small**2
        self.assertAlmostEqual(inverse_radius * cavity.apex_radius, 1.0, places=6)
        for junction in [1.0, 1.5]:
            self.assertLess(abs(cavity.height(junction-small)-cavity.height(junction+small)), 1e-3)
            self.assertLess(abs(cavity.slope(junction-small)-cavity.slope(junction+small)), 1e-3)

    def test_paraboloid_matches_rim_height_and_is_admissible(self):
        cone = self.cavity()
        apex_radius = 1 / (2 * (cone.inner_height(1) + cone.depth))
        parabola = self.cavity(kind="paraboloid", rounding=apex_radius)
        self.assertAlmostEqual(cone.height(1), parabola.height(1))
        self.assertLess(parabola.inner_height(1.5), 0)
        with self.assertRaises(ValueError):
            self.cavity(kind="paraboloid", rounding=0.02)

    def test_reference_cone_eigenvalue(self):
        self.assertAlmostEqual(cone_degree(30), 0.346184, places=5)
        self.assertAlmostEqual(cone_degree(45), 0.463099, places=5)

    def test_zero_net_flux_with_independent_finer_quadrature(self):
        cavity = self.cavity()
        for kind in ["cone_mode", "line_sink"]:
            flow = NormalFlow(cavity, kind)
            outward = integrate(lambda r: flow(r) * cavity.surface_measure(r), *flow.patch_radii, 4096)
            inward = integrate(lambda r: flow(r) * 2 * math.pi * r, *flow.c_bounds, 4096)
            self.assertAlmostEqual(outward, 1.0, places=7)
            self.assertAlmostEqual(inward, -1.0, places=10)
            self.assertAlmostEqual(outward + inward, 0.0, places=7)
            self.assertGreater(flow(0), 0)
            self.assertAlmostEqual(flow.compensation_integral, 192 * math.pi / 35, places=9)

    def test_rounding_change_keeps_flow_controls_independent(self):
        baseline = NormalFlow(self.cavity(), "cone_mode")
        repeat = NormalFlow(self.cavity(rounding=0.01), "cone_mode")
        self.assertEqual(baseline.core_length, repeat.core_length)
        self.assertEqual(baseline.degree, repeat.degree)
        for s in [0.3, 0.6, 1.0]:
            self.assertAlmostEqual(baseline.cavity_profile(baseline.arclength.inverse(s)),
                                   repeat.cavity_profile(repeat.arclength.inverse(s)), places=10)


if __name__ == "__main__":
    unittest.main()
