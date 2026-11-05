"""Native fixtures for one explicitly selected two-fluid operator check."""

from __future__ import annotations

import math
import hashlib
from pathlib import Path
import time

from reference import ShearReference, reservoir_neck_profile, revolved_polyline_volume


def _budget(problem, case, started):
    if time.monotonic()-started > case["numerics"]["max_wall_s"]:
        raise RuntimeError("verification wall budget exceeded")
    if problem.ndof() > case["numerics"]["max_dofs"]:
        raise RuntimeError("verification DOF budget exceeded")


def _cache(problem, name):
    return problem.get_cached_mesh_data(name, nondimensional=True, tesselate_tri=False)


def _quadratic_determinants(points):
    """Sample a triangle6 mapping without importing a native dependency."""
    result = []
    for x, y in ((0, 0), (1, 0), (0, 1), (.5, 0), (.5, .5), (0, .5), (1/3, 1/3)):
        bary, dbary = (1-x-y, x, y), ((-1, -1), (1, 0), (0, 1))
        derivatives = [tuple((4*bary[i]-1)*v for v in dbary[i]) for i in range(3)]
        derivatives += [tuple(4*(bary[a]*dbary[b][j]+bary[b]*dbary[a][j]) for j in range(2))
                        for a, b in ((0, 1), (1, 2), (2, 0))]
        jacobian = [[sum(points[k][i]*derivatives[k][j] for k in range(6))
                     for j in range(2)] for i in range(2)]
        result.append(jacobian[0][0]*jacobian[1][1]-jacobian[0][1]*jacobian[1][0])
    return result


def _triangle_quality(coordinates, cells, phase, *, record=None, source_mesh=None, stage=None):
    """Keep the existing sign criterion and retain the worst element on refusal."""
    corner_areas = []
    for cell in cells:
        if len(cell) != 6:
            raise ValueError("require quadratic-triangle verification meshes")
        a, b, c = [[float(v) for v in coordinates[int(node)]] for node in cell[:3]]
        corner_areas.append((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
    positive = sum(area > 0 for area in corner_areas)
    negative = sum(area < 0 for area in corner_areas)
    reference_sign = 1 if positive > negative else -1 if negative > positive else 0
    minimum_quality = math.inf
    worst = None
    invalid = 0
    for index, cell in enumerate(cells):
        if len(cell) != 6:
            raise ValueError("require quadratic-triangle verification meshes")
        points = [[float(v) for v in coordinates[int(node)]] for node in cell]
        if any(len(point) != 2 or not all(math.isfinite(v) for v in point) for point in points):
            raise ValueError(f"nonfinite verification mesh in {phase}")
        determinants = _quadratic_determinants(points)
        oriented = min(reference_sign*d for d in determinants)
        if worst is None or oriented < worst[0]:
            worst = (oriented, index, [int(node) for node in cell], points, determinants)
        if oriented <= 0:
            invalid += 1
        denominator = sum((points[a][j]-points[b][j])**2
                          for a, b in ((0, 1), (1, 2), (2, 0)) for j in range(2))
        if denominator > 0:
            minimum_quality = min(minimum_quality,
                                  2*math.sqrt(3)*min(abs(d) for d in determinants)/denominator)
    if worst is None:
        raise ValueError(f"empty verification mesh in {phase}")
    evidence = {"event": "mesh_validity", "stage": stage, "phase": phase,
                "source_mesh": source_mesh, "elements": len(cells), "reference_sign": reference_sign,
                "source_mesh_role": "gmsh_input_provenance_only",
                "coordinate_state": "after_macro_element_mapping",
                "index_space": "pyoomph_mesh_cache",
                "orientation_method": "majority_signed_corner_area",
                "orientation_votes": {"positive": positive, "negative": negative,
                                      "degenerate": len(corner_areas)-positive-negative},
                "orientation_ambiguous": reference_sign == 0,
                "invalid_elements": invalid if reference_sign else None,
                "minimum_sampled_scaled_jacobian": minimum_quality
                    if math.isfinite(minimum_quality) else None}
    if invalid and reference_sign:
        evidence["offending_element"] = {"index": worst[1], "node_indices": worst[2],
            "coordinates": worst[3], "sampled_determinants": worst[4],
            "minimum_oriented_determinant": worst[0]}
    if record is not None:
        record(evidence)
    if not reference_sign:
        raise ValueError(f"ambiguous verification mesh orientation in {phase}")
    if invalid:
        raise ValueError(f"folded verification mesh in {phase}: cache_element={worst[1]}, "
                         f"mapped_determinants={worst[4]!r}, gmsh_input={source_mesh!r}")
    return minimum_quality


def _mesh_source(template):
    """Identify the Gmsh input, not the subsequent mapped cache coordinates."""
    path = Path(template._meshfile).resolve()
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"path": str(path), "sha256": digest}


def _initial_mesh_validity(problem, template, record):
    source = _mesh_source(template)
    for phase in ("liquid", "gas"):
        data = _cache(problem, phase)
        if any(int(kind) != 9 for kind in data.elem_types):
            raise ValueError("require quadratic-triangle verification meshes")
        _triangle_quality(data.get_coordinates().T, data.elem_indices, phase,
                          record=record, source_mesh=source, stage="initial_before_projection")


def _surgery_mesh_sizing(template, interfaces, axes, bulk_size, neck_radius):
    """Refine curved interfaces and nearby axis spans, keeping the bulk cap."""
    template.gmsh_options["Mesh.MeshSizeMin"] = min(bulk_size, neck_radius)/256
    template.gmsh_options["Mesh.MeshSizeMax"] = bulk_size
    template.gmsh_options["Mesh.MeshSizeFromCurvature"] = 96
    at_interface = template.add_mesh_size_field("MathEval", F=f"Min({bulk_size},x/8)")
    interface = template.add_mesh_size_field("Restrict", InField=at_interface, CurvesList=interfaces)
    distance = template.add_mesh_size_field("Distance", CurvesList=interfaces, Sampling=400)
    at_axis = template.add_mesh_size_field("MathEval", F=f"F{distance}/6")
    axis = template.add_mesh_size_field("Restrict", InField=at_axis, CurvesList=axes)
    combined = template.add_mesh_size_field("Min", FieldsList=[interface, axis])
    template.set_mesh_size_background_field(combined)


def _bubble_mesh_sizing(template, bulk_size, radius):
    """Resolve the polynomial curved trace locally, with the same bulk cap."""
    template.gmsh_options.update({"Mesh.MeshSizeFromPoints": 0,
        "Mesh.MeshSizeExtendFromBoundary": 0, "Mesh.MeshSizeMin": bulk_size/2,
        "Mesh.MeshSizeMax": bulk_size})
    field = template.add_mesh_size_field("MathEval", F=(
        f"Min({bulk_size},{bulk_size/2}+0.25*Abs(Sqrt(x*x+y*y)-{radius}))"))
    template.set_mesh_size_background_field(field)


def _bubble_discretisation(problem, template, bulk_size):
    """Report actual P2 element chords, rather than whole connected polylines."""
    data = _cache(problem, "gas/interface")
    points = data.get_coordinates().T
    chords = []
    for cell in data.elem_indices:
        if len(cell) != 3:
            raise ValueError("bubble interface requires quadratic line elements")
        chords.append(math.dist(points[int(cell[0])], points[int(cell[-1])]))
    if not chords or any(not math.isfinite(length) or length <= 0 for length in chords):
        raise ValueError("bubble interface has an empty or degenerate discretisation")
    return {"event": "initial_discretisation", "degrees_of_freedom": problem.ndof(),
            "bulk_mesh_size": bulk_size, "interface_mesh_size_target": bulk_size/2,
            "interface_elements": len(chords), "minimum_interface_chord_length": min(chords),
            "maximum_interface_chord_length": max(chords), "source_mesh": _mesh_source(template),
            "geometry": "quadratic ALE interpolation of initially circular nodes"}


def _reconnected_interfaces(template, boundaries, bulk_size):
    """Keep plan sizes; the extra fixture-only quality remesh uses the bulk cap."""
    size = None if boundaries.has_plan else bulk_size
    curves = [template.spline_from_chain(chain, "interface", size=size)
              for chain in boundaries.interface_chains]
    template._interface_size_request = {"has_plan": bool(boundaries.has_plan),
                                        "size_argument": size, "bulk_cap": bulk_size}
    template._interface_sizing_points = {point for curve in curves for point in curve.points}
    return curves


def _sizing_record(template, tag, bulk_size):
    """Record actual cached input point sizes, before mesh size fields apply."""
    request = getattr(template, "_interface_size_request", None)
    policy = ("initial_profile_points" if request is None else
              "surgery_plan_suggested" if request["has_plan"] and request["size_argument"] is None
              else "ordinary_bulk_cap" if not request["has_plan"] and request["size_argument"] == bulk_size
              else "unexpected_request")
    points = getattr(template, "_interface_sizing_points", set())
    expected = bulk_size*template.mesh_size_factor
    exceptions = sum(template._point_size_hash[p] != expected for p in points)
    return {"point_size_policy": policy, "bulk_cap": bulk_size,
            "snapshot_tag": tag, "actual_request": request,
            "interface_control_points": len(points),
            "ordinary_point_size_exceptions": exceptions if policy == "ordinary_bulk_cap" else None,
            "ordinary_point_sizes_match_bulk": (policy == "ordinary_bulk_cap"
                and bool(points) and exceptions == 0),
            "mesh_size_factor": template.mesh_size_factor,
            "maximum_mesh_size": template.gmsh_options["Mesh.MeshSizeMax"],
            "coordinate_space": "gmsh_input_control_points",
            "point_sizes_before_curvature_and_background_fields": [
                {"coordinates": [float(x) for x in point.x],
                 "mesh_size": None if size is None else float(size)}
                for point, size in template._point_size_hash.items()]}


def _phase(problem, name, *, triangles=True, record=None, source_mesh=None, stage=None):
    import numpy as np

    data = _cache(problem, name)
    coords = np.asarray(data.get_coordinates().T)
    values = {field: np.asarray(data.get_data(field)) for field in
              ("velocity_x", "velocity_y", "pressure")}
    if not np.all(np.isfinite(coords)) or any(not np.all(np.isfinite(v)) for v in values.values()):
        raise ValueError("nonfinite verification fields")
    cells = np.asarray(data.elem_indices, dtype=int)
    quality = None
    if triangles:
        if cells.shape[1] != 6 or np.any(data.elem_types != 9):
            raise ValueError("require quadratic-triangle verification meshes")
        quality = _triangle_quality(coords, cells, name, record=record,
                                    source_mesh=source_mesh, stage=stage)
    speed = np.sqrt(values["velocity_x"]**2+values["velocity_y"]**2)
    mesh = problem.get_mesh(name)
    return {"volume": float(mesh.evaluate_observable("volume")),
            "pressure_integral": float(mesh.evaluate_observable("pressure_integral")),
            "maximum_nodal_speed": float(np.max(speed)), "minimum_sampled_scaled_jacobian": quality}


def _interface(problem, name):
    data = _cache(problem, name)
    coordinates = data.get_coordinates().T
    segments, _ = data.get_interface_line_segments()
    return data, coordinates, segments


def _conformity(problem):
    import numpy as np
    from scipy.spatial import cKDTree

    left = _interface(problem, "liquid/interface")[1]
    right = _interface(problem, "gas/interface")[1]
    if len(left) == 0 or len(left) != len(right):
        raise ValueError("interface node counts differ")
    distance = max(float(np.max(cKDTree(right).query(left)[0])),
                   float(np.max(cKDTree(left).query(right)[0])))
    return {"liquid_nodes": len(left), "gas_nodes": len(right), "maximum_distance": distance}


def _configure(problem, output):
    problem.ignore_command_line = True
    problem.set_output_directory(str(output))
    problem.set_linear_solver("superlu")
    problem.set_c_compiler("system")
    problem.set_num_threads(1)


def _shear_tractions(problem, phase, viscosity):
    """Differentiate each rectangular Q2 element touching the flat interface."""
    import numpy as np

    data = _cache(problem, phase)
    coords = data.get_coordinates().T
    ux, uy = data.get_data("velocity_x"), data.get_data("velocity_y")
    traces = []
    for cell in data.elem_indices:
        points = coords[cell]
        if len(points) != 9:
            raise ValueError("shear traction extraction requires Q2 rectangles")
        if np.min(abs(points[:, 1])) > 1e-8:
            continue
        center = (np.min(points, axis=0)+np.max(points, axis=0))/2
        half = (np.max(points, axis=0)-np.min(points, axis=0))/2
        if np.any(half <= 0):
            raise ValueError("collapsed shear rectangle")
        local = (points-center)/half
        if np.max(abs(local-np.round(local))) > 1e-6:
            raise ValueError("shear interface ceased to be rectangular")
        x, y = local[:, 0], local[:, 1]
        matrix = np.column_stack([x**i*y**j for i in range(3) for j in range(3)])
        cx, cy = np.linalg.solve(matrix, np.asarray(ux)[cell]), np.linalg.solve(matrix, np.asarray(uy)[cell])
        yy = -center[1]/half[1]
        # At the center of the interface edge, x=0.
        dux_dy = sum(j*cx[j]*yy**(j-1) for j in (1, 2))/half[1]
        duy_dx = sum(cy[3+j]*yy**j for j in range(3))/half[0]
        traces.append(float(viscosity*(dux_dy+duy_dx)))
    if not traces:
        raise ValueError("no shear traction traces extracted")
    return traces


def solve_shear(case: dict, output: Path, record) -> dict:
    import numpy as np
    from scipy.spatial import cKDTree
    from pyoomph import Problem, MeshFileOutput, InitialCondition, DirichletBC, IntegralObservables
    from pyoomph.meshes.simplemeshes import RectangularQuadMesh
    from pyoomph.equations.ALE import LaplaceSmoothedMesh, ConnectMeshAtInterface
    from pyoomph.equations.generic import PeriodicBC
    from pyoomph.equations.navier_stokes import (NavierStokesEquations, NavierStokesFreeSurface,
                                                ConnectVelocityAtInterface)
    from pyoomph.expressions import var, sin, exp, subexpression

    p, g, n = case["physics"], case["geometry"], case["numerics"]
    reference = ShearReference(p["rho_l"], p["rho_g"], p["mu_l"], p["mu_g"],
                               g["liquid_depth"], g["gas_depth"])
    rate = reference.decay_rate()
    dt, started = 1/(rate*n["decay_steps"]), time.monotonic()
    record({"event": "reference", "decay_rate": rate,
            "traction_root_residual": reference.traction_residual(rate), "target_lambda_t": 1.0})

    class ShearProblem(Problem):
        def define_problem(self):
            self.set_scaling(spatial=1, temporal=1, velocity=1, pressure=1, mass_density=1)
            count = math.ceil(1/n["mesh_size"])
            self.add_mesh(RectangularQuadMesh(N=[count, 2*count], size=[g["width"], 2],
                lower_left=[0, -1], name=lambda x, y: "liquid" if y < 0 else "gas",
                boundary_names={"gas_liquid": "interface"}))
            for phase, rho, mu in (("liquid", p["rho_l"], p["mu_l"]),
                                    ("gas", p["rho_g"], p["mu_g"])):
                ns = NavierStokesEquations(mass_density=rho, dynamic_viscosity=mu, mode="TH")
                eq = ns.with_pressure_fixation(nondim_p_value=0) if phase == "liquid" else ns
                eq += LaplaceSmoothedMesh() + MeshFileOutput() + DirichletBC(mesh_x=True)
                z, t = var("coordinate_y"), var("time")
                q = math.sqrt(rate*rho/mu)
                profile = sin(q*(z+1))/math.sin(q) if phase == "liquid" else sin(q*(1-z))/math.sin(q)
                exact = profile*exp(-rate*t)
                eq += InitialCondition(velocity_x=profile, velocity_y=0, pressure=0)
                eq += IntegralObservables(volume=1, pressure_integral=var("pressure"),
                    velocity_error_sq=subexpression(var("velocity_x")-exact)**2+var("velocity_y")**2,
                    exact_velocity_sq=exact**2)
                eq += PeriodicBC("right", offset=[g["width"], 0]) @ "left"
                wall = "bottom" if phase == "liquid" else "top"
                eq += DirichletBC(mesh_y=True, velocity_x=0, velocity_y=0) @ wall
                if phase == "liquid":
                    eq += (NavierStokesFreeSurface(surface_tension=p["surface_tension"], static_interface=False)
                           + ConnectVelocityAtInterface() + ConnectMeshAtInterface()) @ "interface"
                self.add_equations(eq @ phase)

    rows = []
    with ShearProblem() as problem:
        _configure(problem, output)
        problem.initialise()
        problem.initialise_dt(dt)
        problem.set_initial_condition()
        _budget(problem, case, started)
        problem.output()
        for step in range(1, n["decay_steps"]+1):
            problem.solve(timestep=dt, do_not_set_IC=True, newton_solver_tolerance=1e-10)
            _budget(problem, case, started)
            row = {"event": "step", "step": step, "time": float(problem.get_current_time()), "dt": dt}
            for phase in ("liquid", "gas"):
                mesh = problem.get_mesh(phase)
                raw = {key: float(mesh.evaluate_observable(key)) for key in
                       ("velocity_error_sq", "exact_velocity_sq")}
                if raw["velocity_error_sq"] < 0 or raw["exact_velocity_sq"] <= 0:
                    record({"event": "raw_norm_refusal", "phase": phase,
                            "raw": {k: repr(v) for k, v in raw.items()}})
                    raise ValueError("invalid shear norm integrals")
                row[phase] = raw | {"relative_l2": math.sqrt(raw["velocity_error_sq"]/raw["exact_velocity_sq"])}
            record(row)
            rows.append(row)
        problem.output()
        traces = {}
        for phase, mu in (("liquid", p["mu_l"]), ("gas", p["mu_g"])):
            traces[phase] = _shear_tractions(problem, phase, mu)
        ldata, lpoints, _ = _interface(problem, "liquid/interface")
        gdata, gpoints, _ = _interface(problem, "gas/interface")
        distances, mapping = cKDTree(gpoints).query(lpoints)
        if len(lpoints) != len(gpoints) or len(np.unique(mapping)) != len(mapping):
            raise ValueError("shear interface is not bijective")
        jump = max(float(np.max(abs(np.asarray(ldata.get_data(f))
                       - np.asarray(gdata.get_data(f))[mapping]))) for f in ("velocity_x", "velocity_y"))
        ql = math.sqrt(rate*p["rho_l"]/p["mu_l"])
        exact_traction = p["mu_l"]*ql/math.tan(ql)*math.exp(-1)
        traction_error = max(abs(v-exact_traction)/abs(exact_traction)
                             for values in traces.values() for v in values)
        passed = (all(rows[-1][phase]["relative_l2"] <= case["limits"]["relative_l2"]
                      for phase in ("liquid", "gas"))
                  and traction_error <= case["limits"]["interface_trace_relative"]
                  and jump <= case["limits"]["interface_trace_relative"]*math.exp(-1)
                  and float(np.max(distances)) <= 1e-9
                  and abs(rate*rows[-1]["time"]-1) <= 1e-10)
        return {"status": "verification_passed" if passed else "verification_failed",
                "operator": "viscous_decay", "decay_rate": rate, "final": rows[-1],
                "actual_steps": [r["dt"] for r in rows], "interface_velocity_jump": jump,
                "traction_traces": traces, "exact_interface_traction": exact_traction,
                "maximum_relative_traction_error": traction_error}


def solve_bubble(case: dict, output: Path, record) -> dict:
    import numpy as np
    from pyoomph import Problem, GmshTemplate, MeshFileOutput, InitialCondition, DirichletBC, IntegralObservables
    from pyoomph.equations.ALE import HyperelasticSmoothedMesh, ConnectMeshAtInterface
    from pyoomph.equations.generic import AxisymmetryBC
    from pyoomph.equations.navier_stokes import (NavierStokesEquations, NavierStokesFreeSurface,
                                                ConnectVelocityAtInterface)
    from pyoomph.expressions import var

    p, g, n = case["physics"], case["geometry"], case["numerics"]
    radius, outer, height = g["bubble_radius"], g["outer_radius"], g["half_height"]
    jump = 2*p["surface_tension"]/radius
    started = time.monotonic()

    class BubbleMesh(GmshTemplate):
        def define_geometry(self):
            self.mesh_mode = "tris"
            self.default_resolution = n["mesh_size"]
            self.gmsh_options["General.NumThreads"] = 1
            # ALE coordinates use polynomial geometry between the circle's nodes.
            # Resolve that curved trace locally without refining the whole bulk.
            _bubble_mesh_sizing(self, n["mesh_size"], radius)
            south, east, north = self.point(0, -radius), self.point(radius, 0), self.point(0, radius)
            center = self.point(0, 0)
            self.circle_arc(south, east, center=center, name="interface")
            self.circle_arc(east, north, center=center, name="interface")
            self.line(south, north, name="gas_axis")
            self.line(self.point(0, -height), south, name="liquid_axis")
            self.line(north, self.point(0, height), name="liquid_axis")
            self.create_lines(self.point(0, -height), "bottom", self.point(outer, -height),
                              "side", self.point(outer, height), "top", self.point(0, height))
            self.plane_surface("interface", "gas_axis", name="gas")
            self.plane_surface("interface", "liquid_axis", "bottom", "side", "top", name="liquid")

    template = BubbleMesh()

    class BubbleProblem(Problem):
        def define_problem(self):
            self.set_coordinate_system("axisymmetric")
            self.set_scaling(spatial=1, temporal=1, velocity=1, pressure=1, mass_density=1)
            self.add_mesh(template)
            for phase, rho, mu in (("liquid", p["rho_l"], p["mu_l"]),
                                    ("gas", p["rho_g"], p["mu_g"])):
                ns = NavierStokesEquations(mass_density=rho, dynamic_viscosity=mu, mode="TH")
                eq = ns.with_pressure_fixation(nondim_p_value=0) if phase == "liquid" else ns
                eq += HyperelasticSmoothedMesh() + MeshFileOutput()
                eq += InitialCondition(velocity_x=0, velocity_y=0, pressure=jump if phase == "gas" else 0)
                eq += IntegralObservables(volume=1, pressure_integral=var("pressure"))
                eq += AxisymmetryBC() @ (phase+"_axis")
                if phase == "liquid":
                    eq += DirichletBC(mesh_x=True, mesh_y=True, velocity_x=0) @ "side"
                    eq += DirichletBC(mesh_x=True, mesh_y=True, velocity_y=0) @ ["top", "bottom"]
                else:
                    eq += (NavierStokesFreeSurface(surface_tension=p["surface_tension"], static_interface=False)
                           + ConnectVelocityAtInterface() + ConnectMeshAtInterface()) @ "interface"
                self.add_equations(eq @ phase)

    rows = []
    with BubbleProblem() as problem:
        _configure(problem, output)
        problem.initialise()
        problem.initialise_dt(n["dt"])
        problem.set_initial_condition()
        discretisation = _bubble_discretisation(problem, template, n["mesh_size"])
        record(discretisation)
        baseline = {phase: _phase(problem, phase, record=record,
                    source_mesh=discretisation["source_mesh"], stage="initial_before_first_step")
                    for phase in ("liquid", "gas")}
        _budget(problem, case, started)
        problem.output()
        for step in range(1, n["steps"]+1):
            problem.solve(timestep=n["dt"], do_not_set_IC=True, newton_solver_tolerance=1e-10)
            _budget(problem, case, started)
            row = {"event": "step", "step": step, "time": float(problem.get_current_time()),
                   "dt": n["dt"], **{phase: _phase(problem, phase) for phase in ("liquid", "gas")}}
            actual_jump = row["gas"]["pressure_integral"]/row["gas"]["volume"] \
                          - row["liquid"]["pressure_integral"]/row["liquid"]["volume"]
            _, points, _ = _interface(problem, "gas/interface")
            row.update(pressure_jump=actual_jump, pressure_jump_relative_error=abs(actual_jump/jump-1),
                       maximum_radius_error=float(np.max(abs(np.linalg.norm(points, axis=1)-radius))),
                       gas_volume_drift_relative=abs(row["gas"]["volume"]/baseline["gas"]["volume"]-1),
                       conformity=_conformity(problem))
            record(row)
            rows.append(row)
            problem.output()
        passed = all(row["pressure_jump_relative_error"] <= case["limits"]["pressure_jump_relative"]
            and max(row[d]["maximum_nodal_speed"] for d in ("liquid", "gas")) <= case["limits"]["maximum_speed"]
            and row["gas_volume_drift_relative"] <= case["limits"]["gas_volume_drift_relative"]
            and row["conformity"]["maximum_distance"] <= 1e-9 for row in rows)
        return {"status": "verification_passed" if passed else "verification_failed",
                "operator": "laplace_bubble", "initial": baseline, "final": rows[-1],
                "exact_pressure_jump": jump, "exact_gas_volume": 4*math.pi*radius**3/3,
                "actual_steps": [row["dt"] for row in rows]}


def _axis_coverage(problem, lower, upper):
    spans = {}
    for phase in ("liquid", "gas"):
        _, points, segments = _interface(problem, phase+"/"+phase+"_axis")
        spans[phase] = sorted((float(min(points[s[0], 1], points[s[-1], 1])),
                                float(max(points[s[0], 1], points[s[-1], 1]))) for s in segments)
    ordered = sorted(spans["liquid"]+spans["gas"])
    if not ordered or abs(ordered[0][0]-lower) > 1e-9 or abs(ordered[-1][1]-upper) > 1e-9:
        raise ValueError("phase axes do not reach both outer ends")
    for previous, following in zip(ordered, ordered[1:]):
        if abs(previous[1]-following[0]) > 1e-9:
            raise ValueError("phase axis spans overlap or leave a gap")
    return spans


def solve_surgery(case: dict, output: Path, record) -> dict:
    from pyoomph import Problem, ElementSpace, Equations, MeshFileOutput, IntegralObservables
    from pyoomph.equations.generic import ProjectExpression
    from pyoomph.equations.topological_changes import TopologicalChangesGmshTemplate, AxisymmetricReconnection
    from pyoomph.meshes.zeta import AssignZetaCoordinatesByArclength
    from pyoomph.expressions import var

    g, n, p = case["geometry"], case["numerics"], case["physics"]
    profile = reservoir_neck_profile(g["prescribed_neck"])
    started = time.monotonic()

    class ReservoirMesh(TopologicalChangesGmshTemplate):
        def __init__(self):
            super().__init__()
            self.last_plan = None

        def define_geometry(self):
            self.mesh_mode = "tris"
            self.default_resolution = n["mesh_size"]
            self.gmsh_options["General.NumThreads"] = 1
            if self.is_first_time():
                interfaces = [self.spline([self.point(r, z) for r, z in profile], name="interface")]
                gas_axes = self.lines_from_axis_segments([((0, -4), (0, g["roof"]))], "gas_axis")
                liquid_axes = self.lines_from_axis_segments([((0, g["bottom"]), (0, -4))], "liquid_axis")
            else:
                rb = self.get_reconnected_boundaries("gas/interface", "gas/gas_axis", "liquid/liquid_axis")
                interfaces = _reconnected_interfaces(self, rb, n["mesh_size"])
                gas_axes = self.lines_from_axis_segments(rb.axis_segments, "gas_axis")
                liquid_axes = self.lines_from_axis_segments(rb.opposite_axis_segments, "liquid_axis")
                if rb.has_plan:
                    self.last_plan = {"events": [event.kind for event in rb.events],
                        "chain_end_types": [list(c.end_types) for c in rb.interface_chains],
                        "fragment_volumes": [float(v) for v in rb.fragment_volumes],
                        "independent_planned_gas_volume": sum(revolved_polyline_volume(
                            chain.points, reservoir_height=g["roof"] if "fixed" in chain.end_types else None)
                            for chain in rb.interface_chains)}
            contact = self.point(g["rim_radius"], 0)
            self.create_lines(contact, "gas_side", self.point(g["rim_radius"], g["roof"]),
                              "roof", self.point(0, g["roof"]))
            self.create_lines(contact, "liquid_side", self.point(g["rim_radius"], g["bottom"]),
                              "bottom", self.point(0, g["bottom"]))
            self.plane_surface("interface", "gas_axis", "gas_side", "roof", name="gas")
            self.plane_surface("interface", "liquid_axis", "liquid_side", "bottom", name="liquid")
            _surgery_mesh_sizing(self, interfaces, gas_axes+liquid_axes,
                                 n["mesh_size"], g["prescribed_neck"])

    template = ReservoirMesh()

    class SurgeryProblem(Problem):
        def define_problem(self):
            self.set_coordinate_system("axisymmetric")
            self.set_scaling(spatial=1, temporal=1, velocity=1, pressure=1, mass_density=1)
            self.add_mesh(template)
            for phase in ("liquid", "gas"):
                eq = ElementSpace("C2") + MeshFileOutput()
                # These are synthetic transfer fields, not a Navier--Stokes state.
                eq += ProjectExpression(velocity_x=0.1*var("coordinate_x"),
                                         velocity_y=0.05*var("coordinate_y"))
                eq += ProjectExpression(space="C1", pressure=1+0.1*var("coordinate_y"))
                eq += IntegralObservables(volume=1, pressure_integral=var("pressure"))
                eq += Equations() @ (phase+"_axis")
                eq += Equations() @ (phase+"_side")
                eq += Equations() @ ("roof" if phase == "gas" else "bottom")
                interface = AssignZetaCoordinatesByArclength(sort_along_axis="y+")
                if phase == "gas":
                    interface += AxisymmetricReconnection(rmin=p["topology_radius"], distmin=None,
                        reservoir_depth=g["roof"], allow_fragment_removal=p["fragment_removal"],
                        check_mesh_motion_direction=False)
                eq += interface @ "interface"
                self.add_equations(eq @ phase)

    def snapshot(problem, tag):
        source = _mesh_source(template)
        values = {"event": "geometry_state", "tag": tag,
                  "sizing": _sizing_record(template, tag, n["mesh_size"]),
                  **{phase: _phase(problem, phase, record=record, source_mesh=source, stage=tag)
                     for phase in ("liquid", "gas")},
                  "conformity": _conformity(problem),
                  "axis_spans": _axis_coverage(problem, g["bottom"], g["roof"])}
        _, points, chains = _interface(problem, "gas/interface")
        fragments = []
        for ids in chains:
            chain = points[ids].tolist()
            ends = ["axis" if abs(point[0]) <= 1e-8 else "fixed" for point in (chain[0], chain[-1])]
            volume = revolved_polyline_volume(chain,
                reservoir_height=g["roof"] if "fixed" in ends else None)
            fragments.append({"end_types": ends, "volume": volume,
                              "endpoint_coordinates": [chain[0], chain[-1]]})
        values["gas_fragments"] = fragments
        values["independent_gas_volume"] = sum(f["volume"] for f in fragments)
        record(values)
        return values

    with SurgeryProblem() as problem:
        _configure(problem, output)
        problem.initialise()
        _budget(problem, case, started)
        _initial_mesh_validity(problem, template, record)
        # Keep the projected solve and mesh transfer separate. Re-solving after
        # surgery would reproject the reference and conceal interpolation defects.
        problem.do_call_remeshing_when_necessary = False
        problem.solve(newton_solver_tolerance=1e-10)
        _budget(problem, case, started)
        if not template.has_pending_surgery_plan("gas/interface"):
            raise ValueError("prescribed gas neck produced no surgery plan")
        baseline = snapshot(problem, "before_surgery")
        if len(baseline["gas_fragments"]) != 1:
            raise ValueError("initial gas reservoir already disconnected")
        problem.output()
        problem.force_remesh({template})
        _budget(problem, case, started)
        after = snapshot(problem, "after_surgery_transfer")
        problem.output()
        plan = template.last_plan
        if plan is None:
            raise ValueError("mesh recreation did not consume a gas-side surgery plan")
        if template.has_pending_surgery_plan("gas/interface"):
            raise ValueError("surgery plan remained pending before the ordinary remesh")
        problem.force_remesh({template})
        _budget(problem, case, started)
        quality = snapshot(problem, "after_ordinary_quality_remesh")
        problem.output()
        free = [f for f in after["gas_fragments"] if f["end_types"] == ["axis", "axis"]]
        anchored = [f for f in after["gas_fragments"] if f["end_types"].count("fixed") == 1]
        geometric_error = abs(plan["independent_planned_gas_volume"]/baseline["independent_gas_volume"]-1)
        mesh_errors = {tag: {phase: abs(row[phase]["volume"]/baseline[phase]["volume"]-1)
                           for phase in ("liquid", "gas")}
                       for tag, row in (("after_surgery", after), ("after_quality", quality))}
        gas_reconstruction_errors = {tag: abs(row["gas"]["volume"]/row["independent_gas_volume"]-1)
            for tag, row in (("baseline", baseline), ("after_surgery", after), ("after_quality", quality))}
        quality_free = [f for f in quality["gas_fragments"] if f["end_types"] == ["axis", "axis"]]
        passed = (plan["events"] == ["pinch"] and len(after["gas_fragments"]) == 2
                  and quality["sizing"]["ordinary_point_sizes_match_bulk"]
                  and len(free) == len(anchored) == len(quality_free) == 1 and free[0]["volume"] > 0
                  and geometric_error <= case["limits"]["geometric_volume_relative"]
                  and all(value <= case["limits"]["mesh_volume_relative"]
                          for values in mesh_errors.values() for value in values.values())
                  and all(value <= case["limits"]["mesh_volume_relative"]
                          for value in gas_reconstruction_errors.values())
                  and all(row["conformity"]["maximum_distance"] <= case["limits"]["interface_conformity"]
                          for row in (baseline, after, quality)))
        return {"status": "verification_passed" if passed else "verification_failed",
                "operator": "gas_neck_surgery", "initial": baseline, "final": quality,
                "after_surgery": after, "plan": plan, "geometric_volume_relative_error": geometric_error,
                "phase_mesh_volume_relative_errors": mesh_errors,
                "gas_reconstruction_relative_errors": gas_reconstruction_errors,
                "measured_detached_gas_volume": free[0]["volume"] if len(free) == 1 else None,
                "ordinary_quality_remeshes": 1, "dynamic_steps_after_surgery": 0,
                "ordinary_remesh_point_size_policy": quality["sizing"]["point_size_policy"],
                "surgery_point_size_policy": after["sizing"]["point_size_policy"],
                "ordinary_remesh_scope": "extra fixture-only bulk-point check; does not verify "
                    "evolution's inherited-size ordinary remeshing or its unsteady accuracy",
                "field_transfer_claim": "finite synthetic C2 velocity and C1 pressure values; no time-history claim"}


def solve_operator(case: dict, output: Path, record) -> dict:
    from singular_geometry.operator_cases import validate_operator_case

    validate_operator_case(case)
    return {"viscous_decay": solve_shear, "laplace_bubble": solve_bubble,
            "gas_neck_surgery": solve_surgery}[case["physics"]["operator"]](case, output, record)
