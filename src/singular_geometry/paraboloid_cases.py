"""Input contract for two-fluid paraboloid release in capillary units."""

from __future__ import annotations

from copy import deepcopy
import math

from .cases import case_problems, _number
from .paraboloid import Paraboloid, capillary_parameters

PIN = "f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0"
SHAPE_FIELDS = {"kind", "aspect_ratio", "outer_radius", "bottom_clearance", "gas_height"}
PHYSICS_FIELDS = {"problem", "model", "initial_kind", "Oh", "Bo", "gas_density_ratio",
                  "gas_viscosity_ratio", "surface_tension", "gas_roof", "walls"}
NUMERIC_FIELDS = {"mesh_size", "interface_size", "min_mesh_size", "dt", "minimum_dt",
                  "t_end", "max_steps", "max_wall_s", "threads", "output_every",
                  "max_dofs", "topology_radius"}
LIMIT_FIELDS = {"phase_volume_relative", "energy_budget_relative", "min_scaled_jacobian",
                "min_neck_elements", "min_curvature_elements", "boundary_margin"}
CASE_FIELDS_USED = ["schema", "case_id", "geometry.kind", "geometry.coordinates",
                    "geometry.frame", "nondimensionalization"] + [
    "geometry.shape." + name for name in sorted(SHAPE_FIELDS)] + [
    "physics." + name for name in sorted(PHYSICS_FIELDS)] + [
    "numerics." + name for name in sorted(NUMERIC_FIELDS)] + [
    "limits." + name for name in sorted(LIMIT_FIELDS)]


def default_case(case_id: str, aspect_ratio: float, oh: float, bo: float,
                 *, refined: bool = False) -> dict:
    """Construct one explicit input; this neither admits nor launches a native case."""
    factor = 0.5 if refined else 1.0
    return {"schema": "pyoomph-case-v1", "case_id": case_id,
            "geometry": {"kind": "axisymmetric", "coordinates": ["r", "z"],
                         "frame": "laboratory", "shape": {
                             "kind": "paraboloid", "aspect_ratio": aspect_ratio,
                             "outer_radius": 4.0, "bottom_clearance": 4.0, "gas_height": 4.0}},
            "nondimensionalization": {"length": 1, "density": 1,
                                      "surface_tension": 1, "time": "sqrt(rho*R^3/sigma)"},
            "physics": {"problem": "paraboloid", "model": "two_fluid_navier_stokes",
                        "initial_kind": "release_from_rest", "Oh": oh, "Bo": bo,
                        "gas_density_ratio": 0.001, "gas_viscosity_ratio": 0.018,
                        "surface_tension": 1.0, "gas_roof": "ambient_traction",
                        "walls": "impermeable_free_slip"},
            "numerics": {"mesh_size": 0.15, "interface_size": 0.04*factor,
                         "min_mesh_size": 0.00125*factor, "dt": 0.001*factor,
                         "minimum_dt": 1e-8, "t_end": 2.0, "max_steps": 20000,
                         "max_wall_s": 1800, "threads": 1, "output_every": 20,
                         "max_dofs": 200000, "topology_radius": 0.02},
            "limits": {"phase_volume_relative": 1e-4, "energy_budget_relative": 0.01,
                       "min_scaled_jacobian": 0.02, "min_neck_elements": 8.0,
                       "min_curvature_elements": 8.0,
                       "boundary_margin": 0.02}}


def hydrostatic_flat_case(case_id: str = "verify-hydrostatic-flat") -> dict:
    """The fixed five-step rest protocol used by the native verification gate."""
    case = default_case(case_id, 0, 0.1, 1)
    case["geometry"]["shape"]["kind"] = "flat"
    case["numerics"].update(dt=0.01, t_end=0.05, max_steps=5,
                            max_wall_s=600, output_every=1)
    return case


def validate_hydrostatic_flat_case(case: dict) -> None:
    """Reject altered geometry, resolution, duration or limits in the rest gate."""
    validate_paraboloid_case(case)
    if case != hydrostatic_flat_case(case["case_id"]):
        raise ValueError("flat case differs from the fixed hydrostatic verification protocol")


def validate_paraboloid_case(case: dict) -> None:
    """Refuse unsupported physics and unbounded or ineffective numerical controls."""
    problems = case_problems(case, expected_problem="paraboloid")
    if problems:
        raise ValueError("invalid paraboloid case: " + "; ".join(problems))
    if set(case) != {"schema", "case_id", "geometry", "nondimensionalization",
                     "physics", "numerics", "limits"}:
        raise ValueError("case must contain exactly the documented fields")
    geometry = case["geometry"]
    if set(geometry) != {"kind", "coordinates", "frame", "shape"}:
        raise ValueError("geometry must contain exactly kind, coordinates, frame and shape")
    if geometry["frame"] != "laboratory":
        raise ValueError("geometry.frame must be laboratory")
    shape = geometry["shape"]
    if not isinstance(shape, dict) or set(shape) != SHAPE_FIELDS:
        raise ValueError("geometry.shape must contain exactly the documented shape fields")
    if shape["kind"] not in ("paraboloid", "flat"):
        raise ValueError("geometry.shape.kind must be paraboloid or flat")
    if shape["kind"] == "flat":
        if not _number(shape["aspect_ratio"]) or shape["aspect_ratio"] != 0:
            raise ValueError("flat geometry must have zero aspect_ratio")
        prepared = deepcopy(shape)
        prepared["aspect_ratio"] = 1.0
    else:
        prepared = shape
    Paraboloid(**{k: v for k, v in prepared.items() if k != "kind"})
    for key, lo, hi in (("aspect_ratio", 0, 4), ("outer_radius", 2, 4),
                         ("bottom_clearance", 2, 4), ("gas_height", 2, 4)):
        if not _number(shape[key]) or not lo <= shape[key] <= hi:
            raise ValueError(f"geometry.shape.{key} must lie in [{lo}, {hi}]")
    scales = {"length": 1, "density": 1, "surface_tension": 1,
              "time": "sqrt(rho*R^3/sigma)"}
    if case["nondimensionalization"] != scales:
        raise ValueError("nondimensionalization must use the documented capillary units")
    physics = case["physics"]
    if set(physics) != PHYSICS_FIELDS:
        raise ValueError("physics must contain exactly the documented physical fields")
    required = {"model": "two_fluid_navier_stokes", "initial_kind": "release_from_rest",
                "surface_tension": 1, "gas_roof": "ambient_traction",
                "walls": "impermeable_free_slip", "gas_density_ratio": 0.001,
                "gas_viscosity_ratio": 0.018}
    for key, expected in required.items():
        if physics[key] != expected or isinstance(physics[key], bool):
            raise ValueError(f"physics.{key} must be {expected!r}")
    capillary_parameters(physics["Oh"], physics["Bo"],
                         density_ratio=physics["gas_density_ratio"],
                         viscosity_ratio=physics["gas_viscosity_ratio"])
    if not 0.001 <= physics["Oh"] <= 1 or not 0 <= physics["Bo"] <= 10:
        raise ValueError("Oh or Bo is outside the supported finite range")
    numerics = case["numerics"]
    if not isinstance(numerics, dict) or set(numerics) != NUMERIC_FIELDS:
        raise ValueError("numerics must contain exactly the documented numerical fields")
    bounds = {"mesh_size": (0.05, 0.3), "interface_size": (0.005, 0.1),
              "min_mesh_size": (1e-4, 0.01), "dt": (1e-7, 0.01),
              "minimum_dt": (1e-10, 1e-6), "t_end": (1e-5, 2),
              "max_wall_s": (1, 1800), "topology_radius": (0.005, 0.05)}
    for key, (lo, hi) in bounds.items():
        if not _number(numerics[key]) or not lo <= numerics[key] <= hi:
            raise ValueError(f"numerics.{key} must lie in [{lo}, {hi}]")
    for key, hi in (("max_steps", 20000), ("threads", 1), ("output_every", 1000),
                    ("max_dofs", 200000)):
        if type(numerics[key]) is not int or not 1 <= numerics[key] <= hi:
            raise ValueError(f"numerics.{key} must be an integer in [1, {hi}]")
    if not numerics["min_mesh_size"] <= numerics["interface_size"] <= numerics["mesh_size"]:
        raise ValueError("mesh sizes must satisfy minimum <= interface <= bulk")
    if not numerics["minimum_dt"] <= numerics["dt"] <= numerics["t_end"]:
        raise ValueError("timesteps must satisfy minimum_dt <= dt <= t_end")
    if math.ceil(numerics["t_end"] / numerics["dt"] - 1e-10) > numerics["max_steps"]:
        raise ValueError("max_steps cannot reach t_end even at the timestep cap")
    limits = case["limits"]
    if not isinstance(limits, dict) or set(limits) != LIMIT_FIELDS:
        raise ValueError("limits must contain exactly the documented guard fields")
    fixed = {"phase_volume_relative": 1e-4, "energy_budget_relative": 0.01,
             "min_scaled_jacobian": 0.02, "min_neck_elements": 8.0,
             "min_curvature_elements": 8.0,
             "boundary_margin": 0.02}
    for key, expected in fixed.items():
        if not _number(limits[key]) or limits[key] != expected:
            raise ValueError(f"limits.{key} must equal the implementation guard {expected}")
    if numerics["topology_radius"] < limits["min_neck_elements"] * numerics["min_mesh_size"]:
        raise ValueError("topology_radius must span at least eight minimum-size elements")
