"""Case parsing for the fixed-boundary harmonic initial-flow problem."""

from __future__ import annotations

from .cases import _number, case_problems
from .preparation import Cavity, NormalFlow


SHAPE_FIELDS = {"kind", "depth", "width", "closure_width", "rounding", "beta0_deg",
                "domain_radius", "bottom_z"}
FLOW_FIELDS = {"kind", "flux", "core_length", "reference_beta_deg",
               "arclength_bounds", "compensation_radii"}
CASE_FIELDS_USED = ["schema", "case_id", "geometry.kind", "geometry.coordinates",
                    "geometry.frame", "geometry.shape", "nondimensionalization",
                    "physics.problem", "physics.model", "physics.flow"]


def parse_initial_flow_case(case: dict) -> tuple[Cavity, NormalFlow, bool]:
    problems = case_problems(case, expected_problem="initial_flow")
    if not isinstance(case, dict):
        raise ValueError("invalid initial-flow case: " + "; ".join(problems))
    geometry, physics = case.get("geometry", {}), case.get("physics", {})
    if not isinstance(geometry, dict) or not isinstance(physics, dict):
        raise ValueError("invalid initial-flow case: " + "; ".join(problems))
    if geometry.get("frame") != "laboratory":
        problems.append("initial-flow geometry.frame must be laboratory")
    if physics.get("problem") != "initial_flow":
        problems.append("physics.problem must be initial_flow for this runner")
    if not isinstance(physics.get("model"), str) or physics["model"] not in {"prescribed_normal", "point_source_verification"}:
        problems.append("physics.model must select prescribed_normal or point_source_verification")
    shape, flow_data = geometry.get("shape"), physics.get("flow")
    if not isinstance(shape, dict) or set(shape) != SHAPE_FIELDS:
        problems.append("geometry.shape must contain exactly the documented shape fields")
    if not isinstance(flow_data, dict) or set(flow_data) != FLOW_FIELDS:
        problems.append("physics.flow must contain exactly the documented flow fields")
    if problems:
        raise ValueError("invalid initial-flow case: " + "; ".join(problems))
    if not isinstance(shape["kind"], str) or shape["kind"] not in {"cone", "paraboloid"}:
        raise ValueError("geometry.shape.kind must be cone or paraboloid")
    if not isinstance(flow_data["kind"], str) or flow_data["kind"] not in {"cone_mode", "line_sink"}:
        raise ValueError("physics.flow.kind must be cone_mode or line_sink")
    for field in SHAPE_FIELDS - {"kind"}:
        value = shape[field]
        if not _number(value):
            raise ValueError(f"geometry.shape.{field} must be a finite number")
    for field in ["flux", "core_length", "reference_beta_deg"]:
        value = flow_data[field]
        if not _number(value):
            raise ValueError(f"physics.flow.{field} must be a finite number")
    for field in ["arclength_bounds", "compensation_radii"]:
        values = flow_data[field]
        if not isinstance(values, list) or len(values) != 2 or any(
                not _number(x) for x in values):
            raise ValueError(f"physics.flow.{field} must contain two finite numbers")
    cavity = Cavity(**shape)
    flow = NormalFlow(cavity, **flow_data)
    return cavity, flow, physics["model"] == "point_source_verification"
