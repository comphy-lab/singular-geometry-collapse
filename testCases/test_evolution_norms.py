"""Squared-error norms retain strict nonfinite and resolved-negative refusals."""

import math
import json
import unittest

from singular_geometry.evolution import relative_error_from_integrals, evaluate_plug_norms, NormRefusal


class EvolutionNormTests(unittest.TestCase):
    def test_raw_measurements_are_recorded_on_success_and_refusal(self):
        for squared_error in (1e-6, float("nan"), -1e-5):
            values = {"gradient_error_sq": squared_error, "reference_gradient_sq": 1.,
                      "potential_error_sq": 0., "reference_potential_sq": 2.}
            records = []
            if squared_error == 1e-6:
                raw, errors = evaluate_plug_norms(values.__getitem__, records.append, step=0, now=0.)
                self.assertAlmostEqual(errors["gradient"], .001)
                self.assertEqual(raw["potential"]["squared_reference"], 2.)
            else:
                with self.assertRaisesRegex(NormRefusal, "gradient:.*squared_error=.*reference="):
                    evaluate_plug_norms(values.__getitem__, records.append, step=0, now=0.)
            self.assertEqual(records[0]["event"], "exact_plug_norm_integrals")
            self.assertEqual(records[0]["raw"]["gradient"]["squared_error"], repr(squared_error))
            json.dumps(records, allow_nan=False)

    def test_exact_and_positive_norms(self):
        self.assertEqual(relative_error_from_integrals(0., 1.), 0.)
        self.assertAlmostEqual(relative_error_from_integrals(1e-6, 1.), .001)
        self.assertAlmostEqual(relative_error_from_integrals(.04, 4.), .1)

    def test_only_roundoff_negative_integrals_can_be_zero(self):
        reference = 1.3
        self.assertEqual(relative_error_from_integrals(-math.ulp(reference), reference), 0.)
        with self.assertRaisesRegex(ValueError, "exceeds roundoff"):
            relative_error_from_integrals(-1e-9, reference)

    def test_undefined_norms_are_never_a_pass(self):
        for error, reference in ((float("nan"), 1.), (float("inf"), 1.),
                                 (0., float("nan")), (0., float("inf")),
                                 (0., 0.), (0., -1.), (1., 1e-320)):
            with self.subTest(error=error, reference=reference), self.assertRaises(ValueError):
                relative_error_from_integrals(error, reference)


if __name__ == "__main__":
    unittest.main()
