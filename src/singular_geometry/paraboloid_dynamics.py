"""Two-fluid, axisymmetric paraboloid release with a first-topology-event stop.

Native imports are delayed until an admitted run. Gas-side reconnection is a
numerical regularisation; this candidate records its first event as unresolved
until cavity-specific topology and mesh-transfer evidence has been established.
"""

from __future__ import annotations

import math
from pathlib import Path
import time

from .entrainment import (AmbiguousNeckPartition, cavity_necks, classify_window,
                          observation_record, quadratic_detached_volume)
from .paraboloid import Paraboloid, capillary_parameters
from .paraboloid_cases import validate_paraboloid_case, validate_hydrostatic_flat_case


def failure_outcome(error: Exception) -> tuple[str, str]:
    """Uncaught measurement or solver exceptions never certify a clean stop."""
    return "safety_failure", "solver_mesh_or_measurement_failure"


def observe_necks(points, element_lengths, *, minimum_elements_per_radius: float) -> dict:
    """Retain ambiguous geometry while allowing the remaining diagnostics to finish."""
    try:
        return observation_record(cavity_necks(points, element_lengths,
            minimum_elements_per_radius=minimum_elements_per_radius))
    except AmbiguousNeckPartition as error:
        return {"classification": "unresolved_ambiguous_neck_partition",
                "entrainment_confirmed": False, "necks": [],
                "ambiguous_neck_partition": {"interface_points": error.interface_points,
                    "element_lengths": error.element_lengths,
                    "candidate_index": error.candidate_index}}


def step_stop_decision(values: dict, numerics: dict, limits: dict) -> tuple[str, str] | None:
    """Numerical failures take precedence over a geometric observation limit."""
    def finite(value):
        if isinstance(value, dict):
            return all(finite(item) for item in value.values())
        if isinstance(value, (list, tuple)):
            return all(finite(item) for item in value)
        return not isinstance(value, (int, float)) or math.isfinite(value)

    if not finite(values):
        return "safety_failure", "nonfinite_diagnostic"
    if (values["minimum_scaled_jacobian"] < limits["min_scaled_jacobian"]
            or values["degrees_of_freedom"] > numerics["max_dofs"]):
        return "safety_failure", "mesh_or_dof_limit"
    if (values["liquid_volume_error_relative"] > limits["phase_volume_relative"]
            or values["gas_volume_balance_relative"] > limits["phase_volume_relative"]
            or values["energy_budget_error_relative"] > limits["energy_budget_relative"]):
        return "safety_failure", "phase_or_energy_balance_limit"
    if "ambiguous_neck_partition" in values:
        return "resolution_stop", "ambiguous_neck_partition"
    return None


def final_event_record(status: str, event_verified: bool, detached_volume: float | None) -> dict:
    """Make the final run status authoritative after output and exception handling."""
    classification = classify_window(reached_declared_end=status == "reached_stop",
        safety_stop=status not in ("reached_stop", "entrainment_cutoff"),
        topology_verified=event_verified, detached_gas_volume=detached_volume)
    confirmed = classification == "entrainment"
    return {"classification": classification, "entrainment_confirmed": confirmed,
            "measured_detached_gas_volume": detached_volume if confirmed else None}


def accept_topology_event(previous: dict, latest: dict, reports: list, limits: dict,
                          radius: float, *, gate_supplied: bool) -> dict:
    """Evaluate event evidence after the caller has accepted mesh and balance guards."""
    fragments = latest.get("measured_gas_fragments", [])
    free = [f for f in fragments if f.get("end_types") == ["axis", "axis"]]
    anchored = [f for f in fragments if f.get("end_types", []).count("fixed") == 1]
    fixed_contact_correct = False
    if len(anchored) == 1 and len(anchored[0].get("endpoints", [])) == 2:
        index = anchored[0]["end_types"].index("fixed")
        rr, zz = anchored[0]["endpoints"][index]
        fixed_contact_correct = abs(rr-radius) <= 1e-9 and abs(zz) <= 1e-9
    previous_resolved = bool(previous.get("necks")) and all(
        neck.get("resolved") is True for neck in previous["necks"])
    curvature = latest.get("minimum_curvature_radius_over_element")
    volume = free[0].get("detached_volume") if len(free) == 1 else None
    actual_event_valid = (len(fragments) == 2 and len(free) == len(anchored) == 1
        and isinstance(volume, (int, float)) and not isinstance(volume, bool)
        and math.isfinite(volume) and volume > 0 and fixed_contact_correct
        and latest.get("interface_conformity_error", math.inf) <= 1e-9
        and previous_resolved and len(reports) == 1
        and (curvature is None or (math.isfinite(curvature)
             and curvature >= limits["min_curvature_elements"]))
        and [e.get("kind") for e in reports[0].get("events", [])] == ["pinch"])
    confirmed = gate_supplied and actual_event_valid
    return {"actual_event_valid": actual_event_valid,
            "pre_event_neck_resolved": previous_resolved,
            "entrainment_confirmed_at_finite_cutoff": confirmed,
            "detached_gas_volume": volume if confirmed else None}


def require_initial_geometry(reference: dict, *, flat: bool) -> None:
    """Refuse a conserved mesh that does not represent the declared release."""
    if abs(reference["apex_height_error_absolute"]) > 1e-8:
        raise ValueError("initial apex differs from the declared geometry")
    if flat:
        errors = [abs(reference[phase+"_volume_error_absolute"])
                  / reference["expected_"+phase+"_volume"] for phase in ("liquid", "gas")]
        if max(errors) > 1e-8:
            raise ValueError("initial flat phase volumes differ from the analytic geometry")
    else:
        deficit = reference["exact_cavity_gas_deficit"]
        if (abs(reference["cavity_deficit_relative_error"]) > 1e-3
                or abs(reference["gas_volume_error_absolute"])/deficit > 1e-3):
            raise ValueError("initial cavity volume differs from the analytic geometry")


def principal_curvatures(radius: float, tangent_r: float, tangent_z: float,
                         second_r: float, second_z: float) -> tuple[float, float]:
    """Signed principal curvatures at an off-axis parametric surface sample.

    Resolve each principal curvature separately: their sum can vanish at a
    saddle-shaped neck even when both curvature lengths are small.
    """
    values = (radius, tangent_r, tangent_z, second_r, second_z)
    if not all(math.isfinite(v) for v in values) or radius <= 0:
        raise ValueError("require a finite off-axis interface sample")
    speed = math.hypot(tangent_r, tangent_z)
    if speed <= 0:
        raise ValueError("singular parametric interface tangent")
    return ((tangent_r*second_z-tangent_z*second_r)/speed**3,
            tangent_z/(speed*radius))


def next_timestep(numerics: dict, latest: dict) -> float:
    """Bound elapsed time, full vector motion and the local capillary time.

    Both interface coordinates are free. There is no graph-normal factor: the
    displacement guard uses the norm of actual mesh and material velocities.
    """
    remaining = numerics["t_end"] - latest["time"]
    spacing = latest["minimum_surface_element_length"]
    speed = max(latest["maximum_surface_speed"], latest["maximum_mesh_speed"], 1e-12)
    capillary_length = latest["minimum_capillary_length"]
    return min(numerics["dt"], remaining, 0.1 * spacing / speed,
               0.1 * math.sqrt(1.001 * capillary_length**3))


def balance_record(baseline: dict, latest: dict, *, cumulative_gas_flux: float,
                   cumulative_energy_flux: float, cumulative_dissipation: float,
                   energy_scale: float) -> dict:
    """Open-roof gas-volume and two-fluid mechanical-energy residuals."""
    liquid = abs(latest["liquid_volume"] - baseline["liquid_volume"])
    gas = abs(latest["gas_volume"] - baseline["gas_volume"] + cumulative_gas_flux)
    energy = (latest["total_energy"] - baseline["total_energy"]
              + cumulative_energy_flux + cumulative_dissipation)
    return {"liquid_volume_error_relative": liquid / baseline["liquid_volume"],
            "gas_volume_balance_relative": gas / baseline["gas_volume"],
            "gas_outward_volume_integral": cumulative_gas_flux,
            "roof_outward_energy_integral": cumulative_energy_flux,
            "viscous_dissipation_integral": cumulative_dissipation,
            "energy_budget_error_relative": abs(energy) / energy_scale,
            "energy_budget_residual": energy}


def solve_paraboloid(case: dict, output: Path, record, *, verification_context=None) -> dict:
    """Advance one validated input; retain failures and stop at the first event."""
    validate_paraboloid_case(case)
    if case["geometry"]["shape"]["kind"] == "flat":
        validate_hydrostatic_flat_case(case)
    if verification_context is not None:
        from .provenance import component_commit
        from .verification_gate import read_verification_gate
        verification_context = read_verification_gate(Path(verification_context.path),
            source_commit=component_commit(Path(__file__).resolve().parents[2]),
            expected_sha256=verification_context.sha256)
    import numpy as np
    import shapely  # noqa: F401 -- reconnection is not available without this extra.
    from pyoomph import (Problem, MeshFileOutput, InitialCondition, DirichletBC,
                         IntegralObservables, LocalExpressions)
    from pyoomph.equations.ALE import HyperelasticSmoothedMesh, ConnectMeshAtInterface
    from pyoomph.equations.generic import AxisymmetryBC, RemeshWhen, RemeshingOptions
    from pyoomph.equations.navier_stokes import (NavierStokesEquations,
                                                NavierStokesFreeSurface,
                                                ConnectVelocityAtInterface,
                                                NavierStokesNormalTraction)
    from pyoomph.equations.topological_changes import (TopologicalChangesGmshTemplate,
                                                      AxisymmetricReconnection)
    from pyoomph.meshes.zeta import (AssignZetaCoordinatesByArclength,
                                    AssignZetaCoordinatesByEulerianCoordinate)
    from pyoomph.expressions import (var, vector, dot, grad, sym, double_dot,
                                    mesh_velocity, matproduct)
    from .evolution_geometry import basis_derivative

    physics, numerics, limits = case["physics"], case["numerics"], case["limits"]
    shape = case["geometry"]["shape"]
    flat = shape["kind"] == "flat"
    cavity = None if flat else Paraboloid(**{k: v for k, v in shape.items() if k != "kind"})
    radius, roof = shape["outer_radius"], shape["gas_height"]
    bottom = -shape["aspect_ratio"] - shape["bottom_clearance"]
    material = capillary_parameters(physics["Oh"], physics["Bo"],
                                    density_ratio=physics["gas_density_ratio"],
                                    viscosity_ratio=physics["gas_viscosity_ratio"])
    started = time.monotonic()

    class CavityMesh(TopologicalChangesGmshTemplate):
        def __init__(self):
            super().__init__()
            self.default_resolution = numerics["mesh_size"]
            self.mesh_mode = "tris"
            self.remesh_count = 0
            self.topology_reports = []

        def define_geometry(self):
            self.gmsh_options["General.NumThreads"] = 1
            self.gmsh_options["Mesh.MeshSizeMin"] = numerics["min_mesh_size"]
            self.gmsh_options["Mesh.MeshSizeMax"] = numerics["mesh_size"]
            self.gmsh_options["Mesh.MeshSizeFromCurvature"] = 96
            if self.is_first_time():
                # Retain both joins with comparable spacing for the uniform spline parameter.
                rs = [i / 128 for i in range(129)]
                n_outer = math.ceil(128 * (radius - 1))
                rs.extend(1 + (radius - 1) * (i / n_outer)
                          for i in range(1, n_outer + 1))
                rs[-1] = radius
                pts = []
                for r in rs:
                    height, slope, second = (0, 0, 0) if flat else cavity.profile(r)
                    curvature = (second/(1+slope*slope)**1.5
                                 + (slope/(r*math.sqrt(1+slope*slope)) if r > 0 else second))
                    size = min(numerics["interface_size"],
                               1/(16*abs(curvature)) if abs(curvature) > 1e-12
                               else numerics["interface_size"])
                    pts.append(self.point(r, height, size=max(numerics["min_mesh_size"], size)))
                interfaces = [self.spline(pts, name="interface")]
                liquid_axes = self.lines_from_axis_segments(
                    [((0, bottom), (0, 0 if flat else -shape["aspect_ratio"]))], "liquid_axis")
                gas_axes = self.lines_from_axis_segments(
                    [((0, 0 if flat else -shape["aspect_ratio"]), (0, roof))], "gas_axis")
            else:
                rb = self.get_reconnected_boundaries("gas/interface", "gas/gas_axis",
                                                     "liquid/liquid_axis")
                interfaces = [self.spline_from_chain(chain, "interface")
                              for chain in rb.interface_chains]
                gas_axes = self.lines_from_axis_segments(rb.axis_segments, "gas_axis")
                liquid_axes = self.lines_from_axis_segments(rb.opposite_axis_segments,
                                                            "liquid_axis")
                self.remesh_count += 1
                if rb.has_plan:
                    evidence = {"event": "topology_plan", "remesh": self.remesh_count,
                                "events": [{"kind": e.kind, "z_center": float(e.z_center)}
                                           for e in rb.events],
                                "fragment_volumes": [float(v) for v in rb.fragment_volumes],
                                "chain_end_types": [list(chain.end_types)
                                                    for chain in rb.interface_chains],
                                "gas_axis_spans": [[float(a[1]), float(b[1])]
                                                   for a, b in rb.axis_segments],
                                "liquid_axis_spans": [[float(a[1]), float(b[1])]
                                                      for a, b in rb.opposite_axis_segments],
                                "topology_verified": False}
                    self.topology_reports.append(evidence)
                    record(evidence)
            contact = self.point(radius, 0)
            low = self.point(radius, bottom)
            high = self.point(radius, roof)
            self.line(contact, low, name="liquid_side")
            self.line(low, self.point(0, bottom), name="bottom")
            self.line(contact, high, name="gas_side")
            self.line(high, self.point(0, roof), name="roof")
            self.plane_surface("interface", "liquid_axis", "liquid_side", "bottom", name="liquid")
            self.plane_surface("interface", "gas_axis", "gas_side", "roof", name="gas")
            at_interface = self.add_mesh_size_field(
                "MathEval", F=f"Min({numerics['interface_size']},x/12)")
            restricted = self.add_mesh_size_field("Restrict", InField=at_interface,
                                                   CurvesList=interfaces)
            distance = self.add_mesh_size_field("Distance", CurvesList=interfaces, Sampling=400)
            at_axis = self.add_mesh_size_field("MathEval", F=f"F{distance}/9")
            axes = self.add_mesh_size_field("Restrict", InField=at_axis,
                                             CurvesList=liquid_axes + gas_axes)
            combined = self.add_mesh_size_field("Min", FieldsList=[restricted, axes])
            self.set_mesh_size_background_field(combined)

    template = CavityMesh()

    class ReleaseProblem(Problem):
        def __init__(self):
            super().__init__()
            self.ignore_command_line = True

        def define_problem(self):
            self.set_coordinate_system("axisymmetric")
            self.set_scaling(spatial=1, temporal=1, velocity=1, pressure=1, mass_density=1)
            self.set_linear_solver("superlu")
            self.set_c_compiler("system")
            self.set_num_threads(numerics["threads"])
            self.add_mesh(template)
            for domain in ("liquid", "gas"):
                rho, mu = material[domain + "_density"], material[domain + "_viscosity"]
                u, z = var("velocity"), var("coordinate_y")
                strain = sym(grad(u))
                eq = NavierStokesEquations(mass_density=rho, dynamic_viscosity=mu,
                                          gravity=vector(0, -physics["Bo"]), mode="TH")
                eq += HyperelasticSmoothedMesh()
                eq += MeshFileOutput()
                eq += RemeshWhen(RemeshingOptions())
                hydrostatic_pressure = (rho * physics["Bo"] * (roof-z) if domain == "gas"
                                        else material["gas_density"]*physics["Bo"]*roof
                                        - physics["Bo"]*z)
                eq += InitialCondition(velocity_x=0, velocity_y=0,
                                       pressure=hydrostatic_pressure)
                eq += IntegralObservables(volume=1, kinetic_energy=rho*dot(u, u)/2,
                                          gravitational_energy=rho*physics["Bo"]*z,
                                          viscous_dissipation=2*mu*double_dot(strain, strain))
                axis = domain + "_axis"
                eq += AxisymmetryBC() @ axis
                eq += AssignZetaCoordinatesByEulerianCoordinate("y") @ axis
                side = domain + "_side"
                eq += DirichletBC(mesh_x=True, mesh_y=True, velocity_x=0) @ side
                # The fixed contact has no normal motion. Pin the remaining
                # component explicitly: redundant kinematic multipliers are
                # removed where both mesh coordinates have been fixed.
                eq += DirichletBC(velocity_y=0) @ ("interface/" + side)
                eq += AssignZetaCoordinatesByEulerianCoordinate("y") @ side
                end = "bottom" if domain == "liquid" else "roof"
                eq += DirichletBC(mesh_x=True, mesh_y=True) @ end
                eq += AssignZetaCoordinatesByEulerianCoordinate("x") @ end
                eq += AssignZetaCoordinatesByArclength(sort_along_axis="y+") @ "interface"
                if domain == "liquid":
                    eq += DirichletBC(velocity_y=0) @ "bottom"
                    eq += (NavierStokesFreeSurface(surface_tension=physics["surface_tension"],
                                                 static_interface=False)
                           + ConnectVelocityAtInterface() + ConnectMeshAtInterface()
                           + IntegralObservables(surface_energy=physics["surface_tension"])) @ "interface"
                else:
                    eq += LocalExpressions(mesh_speed=dot(mesh_velocity(), mesh_velocity())**0.5) @ "interface"
                    eq += NavierStokesNormalTraction(0) @ "roof"
                    n, p = var("normal"), var("pressure")
                    # Mechanical energy carried through the fixed open roof, including stress work.
                    flux = (rho*dot(u, u)/2 + rho*physics["Bo"]*z + p)*dot(u, n)
                    flux -= 2*mu*dot(u, matproduct(strain, n))
                    eq += IntegralObservables(outward_volume_flux=dot(u, n),
                                              outward_energy_flux=flux) @ "roof"
                    eq += AxisymmetricReconnection(
                        rmin=numerics["topology_radius"], distmin=None,
                        reservoir_depth=roof, allow_fragment_removal=False) @ "interface"
                self.add_equations(eq @ domain)

    def evaluate(problem, domain, name):
        return float(problem.get_mesh(domain).evaluate_observable(name))

    def phase_quality(problem, domain):
        cache = problem.get_cached_mesh_data(domain, nondimensional=True, tesselate_tri=False)
        coords = np.asarray(cache.get_coordinates().T, dtype=float)
        cells = np.asarray(cache.elem_indices, dtype=int)
        if (coords.shape[1] != 2 or not np.all(np.isfinite(coords))
                or cells.shape[1] != 6 or np.any(cache.elem_types != 9)):
            raise ValueError("require finite quadratic-triangle meshes in both phases")
        triangles = coords[cells]
        edges = triangles[:, [1, 2, 0]] - triangles[:, [0, 1, 2]]
        denominator = np.sum(edges*edges, axis=(1, 2))
        determinants = np.asarray([np.linalg.det(np.einsum("eic,ij->ecj", triangles,
                                                    basis_derivative(x, y)))
                                   for x, y in ((0, 0), (1, 0), (0, 1),
                                                (0.5, 0), (0.5, 0.5), (0, 0.5), (1/3, 1/3))])
        sign = np.sign(determinants[0, 0])
        if sign == 0 or np.any(sign*determinants <= 0) or np.any(denominator <= 0):
            # Diagnose independently of the first element without changing the refusal above.
            votes = np.sign(edges[:, 0, 0]*edges[:, 1, 1] - edges[:, 0, 1]*edges[:, 1, 0])
            reference = int(np.sign(np.sum(votes)))
            if reference:
                bad = np.flatnonzero(np.any(reference*determinants <= 0, axis=0)
                                     | (denominator <= 0))
            else:
                # Without a majority, identify only folds/zeros; do not blame an orientation.
                bad = np.flatnonzero(((np.min(determinants, axis=0) <= 0)
                                      & (np.max(determinants, axis=0) >= 0))
                                     | (denominator <= 0))
            index = int(bad[0]) if len(bad) else None
            record({"event": "mesh_quality_failure", "phase": domain,
                    "remesh_count": template.remesh_count,
                    "diagnostic_reference_method": "majority_signed_corner_area",
                    "diagnostic_reference_sign": reference or None,
                    "orientation_ambiguous": reference == 0,
                    "orientation_classes": {"positive": np.flatnonzero(votes > 0).tolist(),
                                            "negative": np.flatnonzero(votes < 0).tolist(),
                                            "degenerate": np.flatnonzero(votes == 0).tolist()}
                        if reference == 0 else None,
                    "bad_element_count": len(bad) if reference else None,
                    "definite_invalid_elements": bad.tolist() if reference == 0 else None,
                    "first_bad_element": index,
                    "coordinates": triangles[index].tolist() if index is not None else None,
                    "sampled_determinants": determinants[:, index].tolist()
                        if index is not None else None})
            raise ValueError("folded or singular quadratic element")
        for field in ("velocity_x", "velocity_y", "pressure"):
            data = cache.get_data(field)
            if data is None or not np.all(np.isfinite(data)):
                raise ValueError(f"nonfinite or missing {domain}/{field}")
        return float(np.min(2*math.sqrt(3)*np.abs(determinants)/denominator))

    def measure(problem, step):
        data = problem.get_cached_mesh_data("gas/interface", nondimensional=True, tesselate_tri=False)
        coords = np.asarray(data.get_coordinates().T, dtype=float)
        ur, uz = data.get_data("velocity_x"), data.get_data("velocity_y")
        w = data.get_data("mesh_speed")
        if ur is None or uz is None or w is None:
            raise ValueError("missing interface velocity diagnostics")
        fragments, intermediate = data.get_interface_line_segments()
        if intermediate != 1:
            raise ValueError("require quadratic interface line elements")
        lengths = np.zeros(len(coords))
        element_lengths = []
        curvature_ratios = []
        curvature_radii = []
        gauss, weights = np.polynomial.legendre.leggauss(5)
        for ids in np.asarray(data.elem_indices):
            if len(ids) != 3:
                raise ValueError("require quadratic interface connectivity")
            first, middle, last = coords[ids]
            a, b = (first + last)/2 - middle, (last - first)/2
            length = sum(float(weight*np.linalg.norm(b + 2*t*a))
                         for t, weight in zip(gauss, weights))
            if not math.isfinite(length) or length <= 0:
                raise ValueError("collapsed interface element")
            lengths[ids] = np.maximum(lengths[ids], length)
            element_lengths.append(length)
            for t in gauss:
                tangent = b + 2*t*a
                speed = float(np.linalg.norm(tangent))
                rr = float((middle + b*t + a*t*t)[0])
                if speed <= 0 or rr <= 0:
                    raise ValueError("singular or axis-crossing quadratic interface")
                meridional, azimuthal = principal_curvatures(
                    rr, float(tangent[0]), float(tangent[1]), float(2*a[0]), float(2*a[1]))
                largest_curvature = max(abs(meridional), abs(azimuthal))
                if largest_curvature > 1e-12:
                    curvature_ratios.append(1/(largest_curvature*length))
                    curvature_radii.append(1/largest_curvature)
        if not fragments or np.any(lengths <= 0):
            raise ValueError("empty or incomplete interface connectivity")
        values = {"event": "step", "step": step,
                  "time": float(problem.get_current_time()), "degrees_of_freedom": problem.ndof(),
                  "elapsed_wall_s": time.monotonic()-started, "remesh_count": template.remesh_count,
                  "interface_components": len(fragments),
                  "minimum_surface_element_length": min(element_lengths),
                  "minimum_curvature_radius_over_element": min(curvature_ratios)
                      if curvature_ratios else None,
                  "minimum_capillary_length": min([1.0, *curvature_radii]),
                  "maximum_surface_speed": float(np.max(np.sqrt(ur*ur + uz*uz))),
                  "maximum_mesh_speed": float(np.max(np.abs(w))),
                  "minimum_scaled_jacobian": min(phase_quality(problem, d)
                                                  for d in ("liquid", "gas")),
                  "surface_energy": evaluate(problem, "liquid/interface", "surface_energy"),
                  "gas_roof_volume_flux": evaluate(problem, "gas/roof", "outward_volume_flux"),
                  "gas_roof_energy_flux": evaluate(problem, "gas/roof", "outward_energy_flux")}
        for domain in ("liquid", "gas"):
            for name in ("volume", "kinetic_energy", "gravitational_energy", "viscous_dissipation"):
                values[domain + "_" + name] = evaluate(problem, domain, name)
        if flat:
            values["flat_interface_displacement"] = float(np.max(np.abs(coords[:, 1])))
            values["flat_maximum_bulk_speed"] = 0.0
            values["flat_maximum_relative_pressure_error"] = 0.0
            for domain in ("liquid", "gas"):
                bulk = problem.get_cached_mesh_data(domain, nondimensional=True, tesselate_tri=False)
                z = bulk.get_coordinates()[1]
                expected = (material["gas_density"]*physics["Bo"]*(roof-z) if domain == "gas"
                            else material["gas_density"]*physics["Bo"]*roof-physics["Bo"]*z)
                error = float(np.max(np.abs(bulk.get_data("pressure")-expected))) / max(
                    1.0, float(np.max(np.abs(expected))))
                speed = float(np.max(np.hypot(bulk.get_data("velocity_x"), bulk.get_data("velocity_y"))))
                values["flat_maximum_relative_pressure_error"] = max(
                    values["flat_maximum_relative_pressure_error"], error)
                values["flat_maximum_bulk_speed"] = max(values["flat_maximum_bulk_speed"], speed)
        values["total_energy"] = values["surface_energy"] + sum(
            values[d + "_" + e] for d in ("liquid", "gas")
            for e in ("kinetic_energy", "gravitational_energy"))
        values["total_viscous_dissipation"] = sum(values[d + "_viscous_dissipation"]
                                                    for d in ("liquid", "gas"))
        if len(fragments) == 1:
            ids = fragments[0]
            if coords[ids[0], 0] > coords[ids[-1], 0]:
                ids = list(reversed(ids))
            points = coords[ids]
            values["apex_z"] = float(points[0, 1])
            if np.any(points[:-1, 0] >= radius-1e-9):
                raise ValueError("interface reached the outer wall away from its fixed contact")
            values["interface_boundary_clearance"] = min(
                float(np.min(points[:, 1])-bottom), float(roof-np.max(points[:, 1])))
            values.update(observe_necks(points.tolist(), lengths[ids].tolist(),
                                       minimum_elements_per_radius=limits["min_neck_elements"]))
            if "ambiguous_neck_partition" in values:
                record({"event": "unaccepted_neck_partition", "step": step,
                        "time": values["time"], "geometry": values["ambiguous_neck_partition"]})
            if values["necks"]:
                values["minimum_capillary_length"] = min(values["minimum_capillary_length"],
                                                         *(n["radius"] for n in values["necks"]))
        else:
            values.update(classification="unresolved_topology_candidate", entrainment_confirmed=False,
                          necks=[], apex_z=None, interface_boundary_clearance=None)
            measured_fragments = []
            for ids in fragments:
                chain = coords[ids]
                end_types = ["axis" if abs(float(p[0])) <= 1e-9 else "fixed"
                             for p in (chain[0], chain[-1])]
                fragment = {"end_types": end_types,
                            "endpoints": [chain[0].tolist(), chain[-1].tolist()]}
                if end_types == ["axis", "axis"]:
                    fragment["detached_volume"] = quadratic_detached_volume(chain.tolist())
                measured_fragments.append(fragment)
            values["measured_gas_fragments"] = measured_fragments
            from scipy.spatial import cKDTree
            other = problem.get_cached_mesh_data("liquid/interface", nondimensional=True, tesselate_tri=False)
            other_points = other.get_coordinates().T
            if len(other_points) != len(coords):
                raise ValueError("post-event interface node counts differ")
            distances, mapping = cKDTree(other_points).query(coords)
            if len(np.unique(mapping)) != len(coords):
                raise ValueError("post-event interface mapping is not bijective")
            values["interface_conformity_error"] = max(float(np.max(distances)),
                float(np.max(cKDTree(coords).query(other_points)[0])))
        if any(not math.isfinite(v) for v in values.values() if isinstance(v, (int, float))):
            raise ValueError("nonfinite two-fluid diagnostic")
        return values

    baseline = latest = None
    status, reason = "safety_failure", "setup_failure"
    cumulative_gas = cumulative_energy = cumulative_dissipation = 0.0
    final_output_state = "none"
    error_record = None
    event_verified = False
    detached_volume = None
    flat_maxima = {}
    initial_geometry_reference = None
    with ReleaseProblem() as problem:
        problem.set_output_directory(str(output))
        try:
            problem.initialise()
            problem.set_num_threads(numerics["threads"])
            problem.initialise_dt(numerics["dt"])
            problem.set_initial_condition()
            if time.monotonic()-started >= numerics["max_wall_s"]:
                raise RuntimeError("wall budget exceeded during native setup")
            baseline = latest = measure(problem, 0)
            deficit = math.pi*shape["aspect_ratio"]*8563/17920 if not flat else 0.0
            expected_liquid = math.pi*radius**2*(-bottom)-deficit
            expected_gas = math.pi*radius**2*roof+deficit
            initial_geometry_reference = {
                "expected_liquid_volume": expected_liquid, "expected_gas_volume": expected_gas,
                "exact_cavity_gas_deficit": deficit,
                "liquid_volume_error_absolute": baseline["liquid_volume"]-expected_liquid,
                "gas_volume_error_absolute": baseline["gas_volume"]-expected_gas,
                "apex_height_error_absolute": baseline["apex_z"]+shape["aspect_ratio"],
                "cavity_deficit_relative_error":
                    (math.pi*radius**2*(-bottom)-baseline["liquid_volume"])/deficit-1
                    if deficit > 0 else None}
            record({"event": "initial_geometry_reference", **initial_geometry_reference})
            if flat:
                flat_maxima = {key: baseline[key] for key in
                    ("flat_interface_displacement", "flat_maximum_bulk_speed",
                     "flat_maximum_relative_pressure_error")}
                flat_maxima.update(liquid_volume_error_relative=0.0, gas_volume_balance_relative=0.0)
            record(baseline)
            require_initial_geometry(initial_geometry_reference, flat=flat)
            energy_scale = max(1.0, baseline["surface_energy"]-math.pi*radius**2,
                               physics["Bo"]*shape["aspect_ratio"]**2)
            if latest["minimum_scaled_jacobian"] < limits["min_scaled_jacobian"]:
                raise ValueError("initial mesh quality below guard")
            if latest["degrees_of_freedom"] > numerics["max_dofs"]:
                raise ValueError("initial mesh exceeds DOF budget")
            if (latest["minimum_curvature_radius_over_element"] is not None
                    and latest["minimum_curvature_radius_over_element"]
                    < limits["min_curvature_elements"]):
                raise ValueError("initial curvature is below the eight-element guard")
            if "ambiguous_neck_partition" in latest:
                raise ValueError("initial declared graph has an ambiguous radial waist")
            problem.output()
            final_output_state = "accepted"
            for step in range(1, numerics["max_steps"]+1):
                if time.monotonic()-started >= numerics["max_wall_s"]:
                    status, reason = "safety_failure", "wall_budget"
                    break
                if latest["time"] >= numerics["t_end"]-1e-12:
                    status, reason = "reached_stop", "declared_time"
                    break
                dt = next_timestep(numerics, latest)
                if dt < numerics["minimum_dt"]:
                    status, reason = "resolution_stop", "minimum_timestep"
                    break
                previous = latest
                final_output_state = "last_saved_accepted_state; current solve in progress"
                problem.solve(timestep=dt, do_not_set_IC=True, max_newton_iterations=15,
                              newton_solver_tolerance=1e-9)
                current = measure(problem, step)
                elapsed = current["time"]-previous["time"]
                cumulative_gas += elapsed*(current["gas_roof_volume_flux"]
                                           + previous["gas_roof_volume_flux"])/2
                cumulative_energy += elapsed*(current["gas_roof_energy_flux"]
                                              + previous["gas_roof_energy_flux"])/2
                cumulative_dissipation += elapsed*(current["total_viscous_dissipation"]
                                                   + previous["total_viscous_dissipation"])/2
                current.update(balance_record(baseline, current, cumulative_gas_flux=cumulative_gas,
                    cumulative_energy_flux=cumulative_energy,
                    cumulative_dissipation=cumulative_dissipation, energy_scale=energy_scale))
                current["dt"] = elapsed
                if flat:
                    for key in flat_maxima:
                        flat_maxima[key] = max(flat_maxima[key], current[key])
                latest = current
                record(latest)
                decision = step_stop_decision(latest, numerics, limits)
                if decision is not None:
                    status, reason = decision
                    break
                if template.topology_reports or latest["interface_components"] != 1:
                    status, reason = "topology_candidate", "native_topology_gate_unproved"
                    acceptance = accept_topology_event(previous, latest, template.topology_reports,
                        limits, radius, gate_supplied=verification_context is not None)
                    if acceptance["entrainment_confirmed_at_finite_cutoff"]:
                        event_verified = True
                        detached_volume = acceptance["detached_gas_volume"]
                        status, reason = "entrainment_cutoff", "verified_finite_radius_gas_detachment"
                    record({"event": "topology_acceptance", "verification_gate_supplied":
                        verification_context is not None, **acceptance})
                    break
                if latest["interface_boundary_clearance"] < limits["boundary_margin"]:
                    status, reason = "resolution_stop", "boundary_contact_guard"
                    break
                if any(not neck["resolved"] for neck in latest["necks"]):
                    status, reason = "resolution_stop", "interior_neck_resolution"
                    break
                if (latest["minimum_curvature_radius_over_element"] is not None
                        and latest["minimum_curvature_radius_over_element"]
                        < limits["min_curvature_elements"]):
                    status, reason = "resolution_stop", "curvature_resolution"
                    break
                if step % numerics["output_every"] == 0:
                    problem.output()
                    final_output_state = "accepted"
            else:
                status, reason = (("reached_stop", "declared_time")
                                  if latest["time"] >= numerics["t_end"]-1e-12 else
                                  ("safety_failure", "step_budget"))
            problem.output()
            final_output_state = "terminal_measured_state"
        except (RuntimeError, ValueError) as error:
            error_record = {"event": "native_failure", "error_type": type(error).__name__,
                            "error": str(error), "last_measured_time": None if latest is None
                            else latest["time"], "current_fields_may_be_unaccepted": True}
            record(error_record)
            status, reason = failure_outcome(error)
            # Remeshing can change DOF count and histories. Never restore an old vector
            # into a new mesh or output an unmeasured failed state as accepted.
    flat_passed = False
    if flat and status == "reached_stop" and latest is not None:
        flat_passed = (latest["step"] >= 5
            and flat_maxima["flat_interface_displacement"] <= 1e-8
            and flat_maxima["flat_maximum_bulk_speed"] <= 1e-8
            and flat_maxima["flat_maximum_relative_pressure_error"] <= 1e-7
            and flat_maxima["liquid_volume_error_relative"] <= 1e-8
            and flat_maxima["gas_volume_balance_relative"] <= 1e-8)
        if not flat_passed:
            status, reason = "verification_failed", "hydrostatic_flat_error_limit"
    return {"status": status, "reason": reason,
            **final_event_record(status, event_verified, detached_volume),
            "verification_gate": verification_context.manifest_record()
                if verification_context is not None else None,
            "verification_operator": "hydrostatic_flat" if flat else None,
            "verification_status": ("verification_passed" if flat_passed else "verification_failed")
                if flat else None, "flat_verification_maxima": flat_maxima if flat else None,
            "model": physics["model"],
            "initial": baseline, "final": latest, "error": error_record,
            "initial_geometry_reference": initial_geometry_reference,
            "topology_reports": template.topology_reports,
            "final_field_output": final_output_state, "numerics": numerics,
            "limits": "finite two-fluid cavity; gas detachment is reported at a finite numerical "
                      "cutoff only when native verification and current-event gates pass; "
                      "no post-pinch dynamics or physical validation"}
