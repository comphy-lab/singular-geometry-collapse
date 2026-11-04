"""One-phase inviscid free-surface evolution while the interface remains a graph.

The initial potential is released, rather than maintained by prescribed flux.
Gravity, capillarity, viscosity, gas dynamics and topology continuation are absent.
"""

from __future__ import annotations

import math
import hashlib
import os
from pathlib import Path
import time

from .initial_flow import mesh_radii
from .preparation import Cavity


def plug_reference(t: float) -> tuple[float, float, float]:
    """Exact speed, height and Eulerian potential offset of an accelerating plug."""
    return 1 + t, 1 + t + t*t/2, -1.5*t - t*t - t*t*t/3


class NormRefusal(ValueError):
    """An exact-reference norm is undefined or inconsistent with quadrature roundoff."""


def relative_error_from_integrals(error: float, reference: float) -> float:
    """Normalise a squared-error integral, distinguishing roundoff from invalid norms."""
    if not (math.isfinite(error) and math.isfinite(reference) and reference > 0):
        raise NormRefusal(f"undefined exact-plug error norm: squared_error={error!r}, reference={reference!r}")
    if error < -64*math.ulp(reference):
        raise NormRefusal(f"negative exact-plug squared-error integral exceeds roundoff: squared_error={error!r}, reference={reference!r}")
    ratio = max(0., error)/reference
    if not math.isfinite(ratio):
        raise NormRefusal(f"undefined exact-plug error norm: squared_error={error!r}, reference={reference!r}")
    return math.sqrt(ratio)


def evaluate_plug_norms(evaluate, record, *, step, now):
    """Write JSON-safe raw values before any refusal, then validate both norms."""
    raw = {name: {"squared_error": float(evaluate(name+"_error_sq")),
                  "squared_reference": float(evaluate("reference_"+name+"_sq"))}
           for name in ("gradient", "potential")}
    record({"event": "exact_plug_norm_integrals", "step": step, "time": now,
            "raw": {name: {key: repr(value) for key, value in values.items()}
                    for name, values in raw.items()}})
    errors = {}
    for name, values in raw.items():
        try:
            errors[name] = relative_error_from_integrals(values["squared_error"], values["squared_reference"])
        except NormRefusal as error:
            raise NormRefusal(f"{name}: {error}") from error
    return raw, errors


def read_verified_vtu(source: Path, expected_sha256: str, output: Path):
    """Parse exactly verified bytes through the path-only reader in pinned meshio."""
    import meshio

    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_sha256:
        raise ValueError("source VTU differs from the admitted immutable snapshot")
    copy = output / "initial-potential-source.vtu"
    with copy.open("xb") as stream:
        stream.write(raw)
        stream.flush()
        os.fsync(stream.fileno())
    mesh = meshio.read(copy)
    if hashlib.sha256(copy.read_bytes()).hexdigest() != expected_sha256:
        raise ValueError("verified source copy changed while parsing")
    return mesh


def solve_evolution(case: dict, output: Path, record) -> dict:
    """Evolve one admitted case, recording every accepted time step and stop guard."""
    import numpy as np
    from scipy.spatial import cKDTree
    from pyoomph import (Problem, GmshTemplate, MeshFileOutput, InitialCondition,
                         DirichletBC, IntegralObservables, LocalExpressions)
    from pyoomph.equations.ALE import LaplaceSmoothedMesh
    from pyoomph.equations.potential_flow import (PotentialFlow, PotentialFlowFreeInterface,
                                                PotentialFlowNormalVelocity)
    from pyoomph.expressions import axisymmetric, var, grad, dot, CustomMathExpression, subexpression
    from .evolution_geometry import QuadraticGeometry, quadratic_signature

    numerics = case["numerics"]
    initial = case["physics"]["initial_kind"]
    plug = initial == "accelerating_plug"
    shape = case["geometry"]["shape"]
    cavity = None if plug else Cavity(**shape)
    radius = shape["radius"] if plug else cavity.domain_radius
    bottom = 0 if plug else cavity.bottom_z
    source = case["physics"]["source"]
    source_mesh = read_verified_vtu(Path(source["vtu_file"]), source["vtu_sha256"], output) if source else None
    source_tree = cKDTree(source_mesh.points[:, :2]) if source_mesh is not None else None
    source_phi = np.asarray(source_mesh.point_data["phi"]).reshape(-1) if source else None
    coordinate_tolerance = 1e-10 * max(radius, abs(bottom), 1.)

    class SnapshotPotential(CustomMathExpression):
        def eval(self, arguments):
            distance, index = source_tree.query(np.asarray(arguments, dtype=float))
            if distance > coordinate_tolerance:
                raise ValueError("initialisation node is absent from the immutable source mesh")
            return float(source_phi[index])

    # The same construction and name as the stationary preparation retain its mesh.
    class CavityMesh(GmshTemplate):
        def __init__(self):
            super().__init__()
            self.default_resolution = numerics["mesh_size"]
            self.mesh_mode = "tris"

        def define_geometry(self):
            radii = [radius * i/16 for i in range(17)] if plug else mesh_radii(cavity, numerics["apex_size"])
            points = [self.point(r, 1 if plug else cavity.height(r),
                                 size=numerics["mesh_size"] if plug else
                                 min(numerics["mesh_size"], numerics["apex_size"] + .15*r))
                      for r in radii]
            self.spline(points, name="surface")
            lower_right = self.point(radius, bottom)
            lower_axis = self.point(0, bottom)
            self.create_lines(points[-1], "wall", lower_right, "bottom", lower_axis,
                              "axis", points[0])
            self.plane_surface("surface", "wall", "bottom", "axis", name="liquid")

    class EvolutionProblem(Problem):
        def __init__(self):
            super().__init__()
            self.ignore_command_line = True

        def define_problem(self):
            self.set_coordinate_system(axisymmetric)
            self.set_scaling(spatial=1, temporal=1, velocity=1)
            self.set_c_compiler("system")
            self.set_linear_solver("superlu")
            self.set_num_threads(numerics["threads"])
            self.add_mesh(CavityMesh())
            phi = var("phi")
            velocity = grad(phi)
            equations = PotentialFlow(space="C2", scale=1, mass_density=1,
                                      pressure_projection=False)
            equations += LaplaceSmoothedMesh()
            equations += DirichletBC(mesh_x=True)
            equations += DirichletBC(mesh_y=True) @ "bottom"
            equations += PotentialFlowNormalVelocity(0) @ "wall"
            equations += PotentialFlowNormalVelocity(0) @ "axis"
            equations += PotentialFlowNormalVelocity(-(1+var("time")) if plug else 0) @ "bottom"
            equations += PotentialFlowFreeInterface(additional_pressure=0, surface_tension=None) @ "surface"
            # No AverageConstraint: Bernoulli fixes the evolving time gauge.
            if plug:
                t = var("time")
                speed, height, offset = plug_reference(t)
                equations += InitialCondition(mesh_y=var("lagrangian_y")*height,
                                              phi=speed*var("lagrangian_y")*height+offset)
            else:
                phi0 = SnapshotPotential()(var("coordinate_x"), var("coordinate_y")) if source else 0
                equations += InitialCondition(phi=phi0)
            integrals = {"volume": 1, "kinetic_energy": dot(velocity, velocity)/2}
            if plug:
                t = var("time")
                speed, _, offset = plug_reference(t)
                exact = speed*var("coordinate_y")+offset
                integrals.update(potential_error_sq=subexpression(phi-exact)**2,
                                 reference_potential_sq=exact**2,
                                 gradient_error_sq=velocity[0]**2+subexpression(velocity[1]-(1+t))**2,
                                 reference_gradient_sq=(1+t)**2)
            equations += IntegralObservables(**integrals)
            equations += LocalExpressions(velocity_r=velocity[0], velocity_z=velocity[1])
            equations += MeshFileOutput()
            self.add_equations(equations @ "liquid")

    started = time.monotonic()
    with EvolutionProblem() as problem:
        problem.set_output_directory(str(output))
        problem.initialise()
        problem.initialise_dt(numerics["dt"])
        problem.set_initial_condition()
        if time.monotonic()-started >= numerics["max_wall_s"]:
            return {"status": "safety_failure", "reason": "wall_budget_during_setup",
                    "elapsed_wall_s": time.monotonic()-started}
        cache = problem.get_cached_mesh_data("liquid", nondimensional=True, tesselate_tri=False)
        points = cache.get_coordinates().T.copy()
        cells = np.asarray(cache.elem_indices)
        if np.any(cache.elem_types != 9) or cells.shape[1] != 6:
            raise ValueError("evolution requires only quadratic triangle6 elements")
        geometry = QuadraticGeometry(points, cells, radius=radius, bottom=bottom)
        transfer = None
        if source_mesh is not None:
            if len(source_mesh.cells) != 1 or source_mesh.cells[0].type != "triangle6":
                raise ValueError("source must be one quadratic triangle6 mesh")
            distances, mapping = source_tree.query(points)
            if (len(points) != len(source_mesh.points) or len(np.unique(mapping)) != len(points)
                    or float(np.max(distances)) > coordinate_tolerance):
                raise ValueError("source and evolution nodes are not coincident and bijective")
            mapped = quadratic_signature(mapping[cells])
            expected = quadratic_signature(source_mesh.cells[0].data)
            if mapped != expected:
                raise ValueError("source and evolution quadratic topology differs")
            coefficient_error = float(np.max(np.abs(cache.get_data("phi")-source_phi[mapping])))
            if coefficient_error > 1e-12 * max(1., float(np.max(np.abs(source_phi)))):
                raise ValueError("initial scalar potential differs from the source")
            transfer = {"max_coordinate_error": float(np.max(distances)),
                        "max_potential_coefficient_error": coefficient_error,
                        "coordinate_bijection": True, "quadratic_incidence_equal": True,
                        "gradient_agreement": "same quadratic geometry, incidence and scalar coefficients",
                        "verified_vtu_copy_sha256": source["vtu_sha256"],
                        "source_bindings": source}
            record({"event": "initial_transfer", **transfer})

        def measure(step):
            data = problem.get_cached_mesh_data("liquid", nondimensional=True, tesselate_tri=False)
            now = float(problem.get_current_time())
            values = geometry.measure(data.get_coordinates().T, data.get_data("phi"))
            mesh = problem.get_mesh("liquid")
            values.update(event="step", step=step, time=now, degrees_of_freedom=problem.ndof(),
                          volume=float(mesh.evaluate_observable("volume")),
                          kinetic_energy=float(mesh.evaluate_observable("kinetic_energy")),
                          elapsed_wall_s=time.monotonic()-started)
            if plug:
                speed, height, _ = plug_reference(now)
                values["height_error"] = abs(values["apex_z"]-height)
                values["volume_error"] = abs(values["volume"]/(math.pi*radius**2*height)-1)
                values["energy_error"] = abs(values["kinetic_energy"]/(math.pi*radius**2*height*speed**2/2)-1)
                raw_norms, errors = evaluate_plug_norms(mesh.evaluate_observable, record, step=step, now=now)
                values["raw_error_integrals"] = raw_norms
                values["reference_relative_errors"] = errors
            if not all(math.isfinite(v) for v in values.values() if isinstance(v, (int, float))):
                raise ValueError("nonfinite evolution diagnostic")
            return values

        baseline = measure(0)
        if baseline["minimum_surface_nz"] < .05:
            raise ValueError("initial free surface is too steep for the admitted graph formulation")
        if source:
            allowed = .03 if numerics["mesh_size"] > .2 else .01
            if baseline["axis_velocity_ratio"] >= allowed:
                raise ValueError("initial direct-P2 axis defect exceeds the admitted mesh gate")
            if baseline["apex_radius_over_local_edge"] is None or baseline["apex_radius_over_local_edge"] < 4:
                raise ValueError("initial apex is below the four-edge resolution cutoff")
        problem.output()
        record(baseline)
        status, reason = "reached_stop", "declared_time"
        latest = baseline
        for step in range(1, numerics["max_steps"]+1):
            if time.monotonic()-started >= numerics["max_wall_s"]:
                status, reason = "safety_failure", "wall_budget"
                break
            remaining = numerics["t_end"]-latest["time"]
            if remaining <= 1e-10:
                break
            dt = min(numerics["dt"], remaining)
            if source:
                # Resolve motion by a tenth of the smallest current surface segment.
                dt = min(dt, .1*latest["minimum_surface_spacing"] /
                         max(latest["maximum_surface_speed"], 1e-12))
            if dt < 1e-10:
                status, reason = "safety_failure", "minimum_timestep"
                break
            # A failed step may have changed the mesh and shifted histories. Restore
            # current fields for terminal output only; this is not a restart state.
            accepted_dofs, _ = problem.get_current_dofs()
            accepted_dofs = np.array(accepted_dofs, copy=True)
            accepted_pinned = np.array(problem.get_current_pinned_values(True), copy=True)
            accepted_time = latest["time"]
            try:
                problem.solve(timestep=dt, do_not_set_IC=True,
                              max_newton_iterations=15, newton_solver_tolerance=1e-9)
                latest = measure(step)
            except (RuntimeError, ValueError) as error:
                problem.set_all_values_at_current_time(accepted_dofs, accepted_pinned, True)
                problem.set_current_time(accepted_time)
                problem.invalidate_cached_mesh_data()
                record({"event": "step_failure", "step": step, "time": accepted_time,
                        "error_type": type(error).__name__, "error": str(error),
                        "restoration": "last accepted current fields only;not restart history"})
                status, reason = (("verification_failed", "exact_plug_norm_refusal")
                                  if isinstance(error, NormRefusal) else
                                  ("safety_failure", "solver_or_mesh_failure"))
                break
            latest["dt"] = dt
            latest["volume_drift_relative"] = abs(latest["volume"]/baseline["volume"]-1)
            latest["volume_drift_over_flux_time"] = abs(latest["volume"]-baseline["volume"])/numerics["t_end"]
            latest["energy_drift_relative"] = (abs(latest["kinetic_energy"]/baseline["kinetic_energy"]-1)
                                                if baseline["kinetic_energy"] > 0 else 0.)
            record(latest)
            if step % numerics["output_every"] == 0:
                problem.output()
            if latest["minimum_relative_jacobian"] < .15 or latest["minimum_surface_nz"] < .05:
                status, reason = "safety_failure", "mesh_or_graph_limit"
                break
            if source:
                if (latest["axis_velocity_ratio"] > .05 or latest["volume_drift_over_flux_time"] > .001
                        or latest["energy_drift_relative"] > .01):
                    status, reason = "safety_failure", "axis_or_balance_limit"
                    break
                if (latest["apex_radius_over_local_edge"] is not None and
                        latest["apex_radius_over_local_edge"] < 4):
                    status, reason = "resolved_cutoff", "apex_resolution_limit"
                    break
            elif not plug and (abs(latest["apex_z"]-baseline["apex_z"]) > 1e-9
                               or latest["maximum_surface_speed"] > 1e-9):
                status, reason = "safety_failure", "rest_state_moved"
                break
        else:
            status, reason = "safety_failure", "step_budget"
        if reason == "step_budget" and latest["time"] >= numerics["t_end"]-1e-10:
            status, reason = "reached_stop", "declared_time"
        problem.output()
        if plug and status == "reached_stop" and (latest["height_error"] > .001 or latest["volume_error"] > .001
                     or latest["energy_error"] > .001
                     or any(v > .001 for v in latest["reference_relative_errors"].values())):
            status, reason = "verification_failed", "exact_plug_error_limit"
        return {"status": status, "reason": reason, "model": "nonlinear_inviscid_graph_free_surface",
                "initial_kind": initial, "initial_transfer": transfer,
                "initial": baseline, "final": latest,
                "numerics": numerics, "surface_tension": 0., "gravity": 0.,
                "limits": "graph-only inviscid pilot;no topology continuation or physical validation"}
