"""Geometry and dimensionless-parameter checks without native dependencies."""

import math
import unittest

from singular_geometry.paraboloid import Paraboloid, capillary_parameters


class ParaboloidTests(unittest.TestCase):
    def test_apex_and_core_are_exact_parabola(self):
        p = Paraboloid(4)
        self.assertEqual(p.profile(0), (-4, 0, 8))
        self.assertEqual(p.profile(0.5), (-3, 4, 8))
        self.assertEqual(p.bottom_z, -8)

    def test_blend_matches_two_derivatives_at_both_ends(self):
        p = Paraboloid(1)
        for r in (0.75, 1.0):
            left, right = p.profile(r - 1e-9), p.profile(r + 1e-9)
            for a, b in zip(left, right):
                self.assertAlmostEqual(a, b, delta=3e-6)
        self.assertEqual(p.profile(1), (0, 0, 0))
        self.assertEqual(p.profile(4), (0, 0, 0))

    def test_no_raised_rim_or_inward_slope(self):
        p = Paraboloid(4)
        for i in range(1001):
            h, slope, _ = p.profile(i / 1000)
            self.assertLessEqual(h, 0)
            self.assertGreaterEqual(slope, 0)

    def test_derivatives_agree_with_independent_finite_differences(self):
        p = Paraboloid(2)
        for r in (0.2, 0.79, 0.88, 0.97):
            h = 1e-5
            value, slope, curvature = p.profile(r)
            self.assertAlmostEqual((p.height(r+h)-p.height(r-h))/(2*h), slope, delta=1e-6)
            self.assertAlmostEqual((p.height(r+h)-2*value+p.height(r-h))/h**2,
                                   curvature, delta=2e-5)

    def test_invalid_geometries_and_samples_refused(self):
        for value in (False, 0, -1, math.inf, math.nan, "4"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                Paraboloid(value)
        with self.assertRaises(ValueError):
            Paraboloid(1, outer_radius=1)
        for r in (-0.1, 4.1, math.nan, True):
            with self.subTest(r=r), self.assertRaises(ValueError):
                Paraboloid(1).profile(r)

    def test_capillary_units_and_fixed_gas_ratios(self):
        p = capillary_parameters(0.01, 1)
        self.assertEqual(p["liquid_density"], 1)
        self.assertEqual(p["liquid_viscosity"], 0.01)
        self.assertEqual(p["gas_density"], 0.001)
        self.assertAlmostEqual(p["gas_viscosity"], 0.00018)
        self.assertEqual(p["gravity_rz"], (0, -1))
        self.assertEqual(capillary_parameters(0.1, 0)["gravity_rz"], (0, 0))
        for oh, bo in ((0, 1), (-1, 1), (1, -1), (True, 1), (1, math.nan)):
            with self.subTest(oh=oh, bo=bo), self.assertRaises(ValueError):
                capillary_parameters(oh, bo)
