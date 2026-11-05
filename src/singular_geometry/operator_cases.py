"""Finite native operator-verification inputs, separate from production cavities."""

from __future__ import annotations

from .cases import _number, case_problems

OPERATORS = {"viscous_decay", "laplace_bubble", "gas_neck_surgery"}


def operator_case(operator: str, case_id: str | None = None) -> dict:
    """Construct a single verification input; no solve or resource admission occurs."""
    if operator not in OPERATORS:
        raise ValueError("unsupported verification operator")
    kind = "planar" if operator == "viscous_decay" else "axisymmetric"
    case = {"schema": "pyoomph-case-v1", "case_id": case_id or "verify-"+operator.replace("_", "-"),
            "geometry": {"kind": kind, "coordinates": ["x", "y"] if kind == "planar" else ["r", "z"],
                         "frame": "laboratory"},
            "nondimensionalization": {"length": 1, "density": 1, "surface_tension": 1},
            "physics": {"problem": "paraboloid_operator", "operator": operator},
            "numerics": {"mesh_size": 0.04, "max_wall_s": 1800, "max_dofs": 200000, "threads": 1},
            "limits": {}}
    if operator == "viscous_decay":
        case["geometry"].update(width=1.0, liquid_depth=1.0, gas_depth=1.0)
        case["physics"].update(rho_l=1.0, rho_g=0.001, mu_l=0.1, mu_g=0.0018,
                               surface_tension=1.0)
        case["numerics"].update(decay_steps=100)
        case["limits"].update(relative_l2=1e-3, interface_trace_relative=1e-3)
    elif operator == "laplace_bubble":
        case["geometry"].update(bubble_radius=1.0, outer_radius=3.0, half_height=3.0)
        case["physics"].update(rho_l=1.0, rho_g=0.001, mu_l=0.1, mu_g=0.0018,
                               surface_tension=1.0)
        case["numerics"].update(dt=0.001, steps=5, max_dofs=250000)
        case["limits"].update(pressure_jump_relative=1e-3, maximum_speed=1e-6,
                              gas_volume_drift_relative=1e-6)
    else:
        case["geometry"].update(rim_radius=1.0, roof=3.0, bottom=-4.5,
                                 prescribed_neck=0.03)
        case["physics"].update(topology_radius=0.08, fragment_removal=False)
        case["limits"].update(interface_conformity=1e-9, geometric_volume_relative=1e-6,
                              mesh_volume_relative=1e-3)
    return case


def validate_operator_case(case: dict) -> None:
    """Accept only implemented finite protocols and their unchanged accuracy guards."""
    if not isinstance(case, dict) or not isinstance(case.get("physics"), dict):
        raise ValueError("operator case must contain physics")
    operator = case["physics"].get("operator")
    if not isinstance(operator, str) or operator not in OPERATORS:
        raise ValueError("unsupported verification operator")
    reference = operator_case(operator, case.get("case_id"))
    problems = case_problems(case, expected_problem="paraboloid_operator",
                             expected_geometry=reference["geometry"]["kind"])
    if problems:
        raise ValueError("invalid operator case: " + "; ".join(problems))
    if set(case) != set(reference):
        raise ValueError("operator input must contain exactly the documented fields")
    for section in ("geometry", "nondimensionalization", "physics", "limits"):
        if case[section] != reference[section]:
            raise ValueError(f"{section} differs from the fixed verification protocol")
        for key, value in case[section].items():
            if (isinstance(value, bool) or isinstance(reference[section][key], bool)) and \
                    type(value) is not type(reference[section][key]):
                raise ValueError("boolean is not a numeric parameter")
    numerics = case.get("numerics")
    if not isinstance(numerics, dict) or set(numerics) != set(reference["numerics"]):
        raise ValueError("numerics must contain exactly the operator's numerical fields")
    for key, value in numerics.items():
        if isinstance(value, bool) or not _number(value):
            raise ValueError(f"numerics.{key} must be finite and numeric")
        if key == "mesh_size":
            if operator == "laplace_bubble" and value != 0.04:
                raise ValueError("laplace_bubble mesh_size must be 0.04 for its bounded 250000-DOF protocol")
            if not 0.01 <= value <= 0.04:
                raise ValueError("mesh_size must lie in [0.01,0.04]")
        elif value != reference["numerics"][key]:
            raise ValueError(f"numerics.{key} differs from the fixed verification protocol")


def operator_fields_used(case: dict) -> list[str]:
    """Exact accepted fields consumed by the selected finite fixture."""
    validate_operator_case(case)
    return ["schema", "case_id"] + [section+"."+key
        for section in ("geometry", "nondimensionalization", "physics", "numerics", "limits")
        for key in sorted(case[section])]
