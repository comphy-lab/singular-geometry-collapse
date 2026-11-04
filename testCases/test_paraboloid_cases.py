"""Pure input and budget contracts for the two-fluid release runner."""

from copy import deepcopy
import math
import unittest

from singular_geometry.paraboloid_cases import (default_case, validate_paraboloid_case,
                                               hydrostatic_flat_case,
                                               validate_hydrostatic_flat_case)
from singular_geometry.paraboloid_dynamics import (balance_record, next_timestep,
    principal_curvatures, require_initial_geometry, accept_topology_event,
    final_event_record, failure_outcome, observe_necks, step_stop_decision)
from singular_geometry.entrainment import AmbiguousNeckPartition, cavity_necks


class CaseTests(unittest.TestCase):
    def test_hydrostatic_protocol_is_fixed(self):
        case = hydrostatic_flat_case()
        validate_hydrostatic_flat_case(case)
        self.assertEqual((case["numerics"]["dt"], case["numerics"]["t_end"],
                          case["numerics"]["max_steps"]), (0.01, 0.05, 5))
        for key, value in (("dt", 0.001), ("interface_size", 0.1), ("t_end", 0.01)):
            changed = deepcopy(case)
            changed["numerics"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate_hydrostatic_flat_case(changed)

    def test_corners_refinement_and_flat_mode_validate(self):
        for a in (1, 4):
            for oh in (0.01, 0.1):
                for bo in (0.1, 1):
                    validate_paraboloid_case(default_case("test", a, oh, bo))
                    validate_paraboloid_case(default_case("test", a, oh, bo, refined=True))
        flat = default_case("flat", 0, 0.1, 1)
        flat["geometry"]["shape"]["kind"] = "flat"
        validate_paraboloid_case(flat)

    def test_unsupported_physics_and_ineffective_controls_refused(self):
        original = default_case("test", 1, 0.01, 0.1)
        variants = [("physics", "initial_kind", "incoming_flow"),
                    ("physics", "Oh", 0), ("physics", "Bo", -1),
                    ("physics", "gas_density_ratio", 0.01),
                    ("physics", "gas_roof", "sealed"),
                    ("physics", "surface_tension", False),
                    ("numerics", "threads", 2), ("numerics", "max_wall_s", 1801),
                    ("numerics", "max_steps", 1), ("numerics", "dt", math.nan),
                    ("numerics", "minimum_dt", 0.01),
                    ("numerics", "min_mesh_size", 0.01),
                    ("limits", "min_neck_elements", 4),
                    ("limits", "energy_budget_relative", 1),
                    ("limits", "min_curvature_elements", 4)]
        for section, key, value in variants:
            case = deepcopy(original)
            case[section][key] = value
            with self.subTest(section=section, key=key, value=value), self.assertRaises(ValueError):
                validate_paraboloid_case(case)
        case = deepcopy(original)
        case["numerics"]["ignored_option"] = 1
        with self.assertRaisesRegex(ValueError, "exactly"):
            validate_paraboloid_case(case)

    def test_refinement_changes_actual_caps_and_mesh_targets(self):
        first, fine = default_case("a", 4, 0.01, 1), default_case("b", 4, 0.01, 1, refined=True)
        for key in ("dt", "interface_size", "min_mesh_size"):
            self.assertEqual(fine["numerics"][key], first["numerics"][key]/2)
        self.assertEqual(first["physics"], fine["physics"])
        self.assertEqual(first["limits"], fine["limits"])


class BudgetTests(unittest.TestCase):
    def test_failed_terminal_output_cannot_leave_confirmed_entrainment(self):
        event_verified, detached_volume = True, 0.01
        status = "entrainment_cutoff"
        self.assertTrue(final_event_record(status, event_verified, detached_volume)
                        ["entrainment_confirmed"])
        try:
            raise RuntimeError("terminal field output failed after accepted event")
        except RuntimeError as error:
            status, _ = failure_outcome(error)
        result = final_event_record(status, event_verified, detached_volume)
        self.assertEqual(result, {"classification": "unresolved", "entrainment_confirmed": False,
                                  "measured_detached_gas_volume": None})

    def test_bulbous_jet_preserves_polyline_as_geometric_limit(self):
        points = [(0, 1), (1, 0), (0.5, -1), (4, 0)]
        lengths = [0.01]*4
        with self.assertRaises(AmbiguousNeckPartition) as caught:
            cavity_necks(points, lengths)
        error = caught.exception
        self.assertEqual(error.interface_points, points)
        self.assertEqual(error.element_lengths, lengths)
        self.assertEqual(error.candidate_index, 2)
        observation = observe_necks(points, lengths, minimum_elements_per_radius=8)
        self.assertEqual(observation["ambiguous_neck_partition"]["interface_points"], points)
        self.assertEqual(observation["ambiguous_neck_partition"]["candidate_index"], 2)
        self.assertEqual(observation["necks"], [])
        # An uncaught observation error must not skip the numerical guards.
        self.assertEqual(failure_outcome(error),
                         ("safety_failure", "solver_mesh_or_measurement_failure"))

    def test_a_conserved_wrong_initial_cavity_is_refused(self):
        reference = {"apex_height_error_absolute": 0.0, "expected_liquid_volume": 10,
                     "expected_gas_volume": 5, "liquid_volume_error_absolute": 0.0,
                     "gas_volume_error_absolute": 0.0, "exact_cavity_gas_deficit": 1,
                     "cavity_deficit_relative_error": 0.0}
        require_initial_geometry(reference, flat=False)
        require_initial_geometry(reference, flat=True)
        for key in ("gas_volume_error_absolute", "cavity_deficit_relative_error"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "cavity volume"):
                require_initial_geometry(reference | {key: 0.002}, flat=False)
        with self.assertRaisesRegex(ValueError, "initial apex"):
            require_initial_geometry(reference | {"apex_height_error_absolute": 1e-4}, flat=False)
        with self.assertRaisesRegex(ValueError, "flat phase volumes"):
            require_initial_geometry(reference | {"gas_volume_error_absolute": 1e-5}, flat=True)

    def test_opposite_principal_curvatures_do_not_hide_a_short_length(self):
        first, second = principal_curvatures(1, 1, 1, 0, -2)
        self.assertAlmostEqual(first + second, 0)
        self.assertAlmostEqual(max(abs(first), abs(second)), 1/math.sqrt(2))
        for args in ((0, 1, 1, 0, 0), (1, 0, 0, 1, 1), (1, math.nan, 0, 0, 0)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                principal_curvatures(*args)

    def test_timestep_uses_full_mesh_speed_and_capillary_scale(self):
        numerics = {"t_end": 2, "dt": 0.1}
        latest = {"time": 0, "minimum_surface_element_length": 0.1,
                  "minimum_capillary_length": 0.1,
                  "maximum_surface_speed": 1, "maximum_mesh_speed": 100}
        self.assertAlmostEqual(next_timestep(numerics, latest), 0.0001)
        latest["maximum_mesh_speed"] = 0
        self.assertAlmostEqual(next_timestep(numerics, latest), 0.1*math.sqrt(1.001*0.1**3))
        latest["time"] = 2 - 1e-5
        self.assertAlmostEqual(next_timestep(numerics, latest), 1e-5)

    def test_open_roof_volume_and_energy_flux_signs(self):
        baseline = {"liquid_volume": 10, "gas_volume": 5, "total_energy": -100}
        latest = {"liquid_volume": 10, "gas_volume": 4, "total_energy": -103}
        result = balance_record(baseline, latest, cumulative_gas_flux=1,
                                 cumulative_energy_flux=2, cumulative_dissipation=1,
                                 energy_scale=1)
        self.assertEqual(result["gas_volume_balance_relative"], 0)
        self.assertEqual(result["liquid_volume_error_relative"], 0)
        self.assertEqual(result["energy_budget_error_relative"], 0)
        bad = balance_record(baseline, latest, cumulative_gas_flux=-1,
                              cumulative_energy_flux=-2, cumulative_dissipation=1,
                              energy_scale=1)
        self.assertGreater(bad["gas_volume_balance_relative"], 0)
        self.assertGreater(bad["energy_budget_error_relative"], 0)


class StepStopPrecedenceTests(unittest.TestCase):
    def evidence(self):
        case = default_case("test", 1, 0.01, 0.1)
        observation = observe_necks([(0, 1), (1, 0), (0.5, -1), (4, 0)], [0.01]*4,
                                    minimum_elements_per_radius=8)
        values = {"minimum_scaled_jacobian": 0.5, "degrees_of_freedom": 1000,
                  "liquid_volume_error_relative": 0.0, "gas_volume_balance_relative": 0.0,
                  "energy_budget_error_relative": 0.0, **observation}
        return values, case["numerics"], case["limits"]

    def test_only_numerically_accepted_ambiguity_is_a_resolution_stop(self):
        values, numerics, limits = self.evidence()
        self.assertEqual(step_stop_decision(values, numerics, limits),
                         ("resolution_stop", "ambiguous_neck_partition"))
        self.assertIn("interface_points", values["ambiguous_neck_partition"])

    def test_every_numerical_guard_precedes_an_ambiguous_partition(self):
        for key, value, reason in (
                ("minimum_scaled_jacobian", 0.01, "mesh_or_dof_limit"),
                ("degrees_of_freedom", 200001, "mesh_or_dof_limit"),
                ("liquid_volume_error_relative", 0.001, "phase_or_energy_balance_limit"),
                ("gas_volume_balance_relative", 0.001, "phase_or_energy_balance_limit"),
                ("energy_budget_error_relative", 0.0100001, "phase_or_energy_balance_limit")):
            values, numerics, limits = self.evidence()
            values[key] = value
            with self.subTest(key=key):
                self.assertEqual(step_stop_decision(values, numerics, limits),
                                 ("safety_failure", reason))

    def test_nonfinite_values_cannot_be_reported_as_geometric_limits(self):
        for nested in (False, True):
            values, numerics, limits = self.evidence()
            if nested:
                values["ambiguous_neck_partition"]["interface_points"][1] = (math.nan, 0)
            else:
                values["energy_budget_error_relative"] = math.inf
            with self.subTest(nested=nested):
                self.assertEqual(step_stop_decision(values, numerics, limits),
                                 ("safety_failure", "nonfinite_diagnostic"))

    def test_ordinary_accepted_step_continues(self):
        values, numerics, limits = self.evidence()
        del values["ambiguous_neck_partition"]
        self.assertIsNone(step_stop_decision(values, numerics, limits))


class TopologyEventTests(unittest.TestCase):
    def evidence(self):
        return ({"necks": [{"resolved": True}]},
                {"measured_gas_fragments": [
                    {"end_types": ["axis", "axis"], "detached_volume": 0.01},
                    {"end_types": ["axis", "fixed"], "endpoints": [[0, -1], [4, 0]]}],
                 "interface_conformity_error": 0.0,
                 "minimum_curvature_radius_over_element": 10},
                [{"events": [{"kind": "pinch"}]}], {"min_curvature_elements": 8})

    def test_one_resolved_bubble_and_reversed_anchored_chain_pass(self):
        previous, latest, reports, limits = self.evidence()
        first = accept_topology_event(previous, latest, reports, limits, 4, gate_supplied=True)
        self.assertTrue(first["entrainment_confirmed_at_finite_cutoff"])
        self.assertEqual(first["detached_gas_volume"], 0.01)
        anchored = latest["measured_gas_fragments"][1]
        anchored["end_types"].reverse()
        anchored["endpoints"].reverse()
        self.assertEqual(accept_topology_event(previous, latest, reports, limits, 4,
                                             gate_supplied=True), first)

    def test_each_missing_event_gate_refuses_confirmation(self):
        for mutation in ("contact", "two_reports", "coalescence", "missing_conformity",
                         "unresolved_neck", "no_neck", "curvature", "no_gate", "volume"):
            previous, latest, reports, limits = self.evidence()
            if mutation == "contact":
                latest["measured_gas_fragments"][1]["endpoints"][1] = [4, 0.1]
            elif mutation == "two_reports":
                reports *= 2
            elif mutation == "coalescence":
                reports[0]["events"][0]["kind"] = "coalescence"
            elif mutation == "missing_conformity":
                del latest["interface_conformity_error"]
            elif mutation == "unresolved_neck":
                previous["necks"][0]["resolved"] = False
            elif mutation == "no_neck":
                previous["necks"] = []
            elif mutation == "curvature":
                latest["minimum_curvature_radius_over_element"] = 7
            elif mutation == "volume":
                latest["measured_gas_fragments"][0]["detached_volume"] = 0
            result = accept_topology_event(previous, latest, reports, limits, 4,
                                           gate_supplied=mutation != "no_gate")
            with self.subTest(mutation=mutation):
                self.assertFalse(result["entrainment_confirmed_at_finite_cutoff"])
                self.assertIsNone(result["detached_gas_volume"])
