"""Check cavity-neck detection independently of native topology machinery."""

import json
import math
import unittest

from singular_geometry.entrainment import (cavity_necks, classify_window, observation_record,
                                          quadratic_detached_volume)


class NeckTests(unittest.TestCase):
    def test_existing_bottom_axis_contact_is_not_a_neck(self):
        points = [(0, -4), (0.25, -3.75), (0.5, -3), (1, 0), (4, 0)]
        self.assertEqual(cavity_necks(points, [0.01]*5), [])
        record = observation_record([])
        self.assertFalse(record["entrainment_confirmed"])
        self.assertEqual(record["classification"], "no_neck_observed")

    def test_interior_neck_and_independent_frustum_volume(self):
        points = [(0, -3), (1, -2), (0.5, -1), (1, 0), (4, 0)]
        neck, = cavity_necks(points, [0.05]*5)
        self.assertEqual((neck.index, neck.radius, neck.height), (2, 0.5, -1))
        self.assertAlmostEqual(neck.gas_volume_below, math.pi*(1/3 + 7/12))
        self.assertEqual(neck.radius_over_element, 10)
        self.assertTrue(neck.resolved)
        record = observation_record([neck])
        self.assertFalse(record["entrainment_confirmed"])
        json.dumps(record, allow_nan=False)

    def test_element_size_not_plot_sampling_sets_resolution(self):
        points = [(0, -3), (1, -2), (0.5, -1), (1, 0), (4, 0)]
        neck, = cavity_necks(points, [0.1]*5)
        self.assertFalse(neck.resolved)
        self.assertEqual(neck.radius_over_element, 5)

    def test_equal_radius_plateau_is_one_neck(self):
        points = [(0, -4), (1, -3), (0.5, -2), (0.5, -1), (1, 0), (4, 0)]
        self.assertEqual(len(cavity_necks(points, [0.05]*6)), 1)

    def test_invalid_or_ambiguous_geometry_refused(self):
        examples = [
            [(0, -3), (1, -2), (0, -1), (1, 0)],
            [(0, -3), (1, 1), (0.5, -1), (1, 0)],
            [(0, -3), (1, -2), (1, -2), (4, 0)],
            [(0, -3), (-1, -2), (1, 0), (4, 0)],
            [(0, -3), (math.nan, -2), (1, 0), (4, 0)],
        ]
        for points in examples:
            with self.subTest(points=points), self.assertRaises(ValueError):
                cavity_necks(points, [0.01]*len(points))


class WindowTests(unittest.TestCase):
    def test_quadratic_detached_volume_is_exact_for_polynomial_body(self):
        points = [(0, -1), (1, 0), (0, 1)]  # r=1-z^2.
        expected = 16*math.pi/15
        self.assertAlmostEqual(quadratic_detached_volume(points), expected)
        self.assertAlmostEqual(quadratic_detached_volume(list(reversed(points))), expected)
        with self.assertRaises(ValueError):
            quadratic_detached_volume([(0, -1), (1, 0), (1, 1)])

    def test_only_verified_detachment_is_entrainment(self):
        args = dict(reached_declared_end=False, safety_stop=False,
                    topology_verified=False, detached_gas_volume=None)
        self.assertEqual(classify_window(**args), "unresolved")
        self.assertEqual(classify_window(**(args | {"reached_declared_end": True})),
                         "no_entrainment_in_observation_window")
        self.assertEqual(classify_window(**(args | {"detached_gas_volume": 1})), "unresolved")
        self.assertEqual(classify_window(**(args | {"topology_verified": True,
                                                   "detached_gas_volume": 1})), "entrainment")
        self.assertEqual(classify_window(**(args | {"topology_verified": True,
                        "detached_gas_volume": 1, "safety_stop": True})), "unresolved")
        with self.assertRaises(ValueError):
            classify_window(**(args | {"topology_verified": True}))
