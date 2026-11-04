"""Validate the bounded inviscid graph-evolution cases without importing pyoomph."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import re

from .cases import _number, case_problems
from .initial_flow_cases import SHAPE_FIELDS, parse_initial_flow_case
from .preparation import Cavity


CASE_FIELDS_USED = ["schema", "case_id", "geometry.kind", "geometry.coordinates",
                    "geometry.frame", "geometry.shape", "nondimensionalization",
                    "physics.problem", "physics.model", "physics.density", "physics.gravity",
                    "physics.surface_tension", "physics.gas_pressure", "physics.initial_kind",
                    "physics.source", "numerics"]
NUMERIC_FIELDS = {"mesh_size", "apex_size", "dt", "t_end", "max_steps", "max_wall_s",
                  "threads", "output_every"}
SOURCE_FIELDS = {"case_file", "case_sha256", "manifest_file", "manifest_sha256",
                 "vtu_file", "vtu_sha256", "summary_file", "summary_sha256",
                 "component_commit", "pyoomph_commit"}
PIN = "f912ac10cdbb170e58aca3a337f0aa4ed13cf1e0"
SHA256 = re.compile(r"[0-9a-f]{64}")
COMMIT = re.compile(r"[0-9a-f]{40}")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_source(source: dict, name: str) -> tuple[Path, bytes]:
    path = Path(source[name + "_file"])
    if not path.is_absolute() or not path.is_file():
        raise ValueError(f"physics.source.{name}_file must name an existing absolute file")
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != source[name + "_sha256"]:
        raise ValueError(f"physics.source.{name}_sha256 does not match its file")
    return path.resolve(), data


def source_artifacts(case: dict) -> dict:
    """Current source bindings for the runner manifest; call after validation."""
    source = case["physics"]["source"]
    if source is None:
        return {}
    artifacts = {name: {"path": str(Path(source[name + "_file"]).resolve()),
                        "sha256": source[name + "_sha256"]}
                 for name in ("case", "manifest", "vtu", "summary")}
    return artifacts


def validate_evolution_case(case: dict, verify_source: bool = True) -> None:
    """Refuse unsupported physics, numerics or snapshot attribution before output."""
    problems = case_problems(case, expected_problem="evolution")
    if problems:
        raise ValueError("invalid evolution case: " + "; ".join(problems))
    geometry, physics = case["geometry"], case["physics"]
    if geometry["frame"] != "laboratory":
        raise ValueError("geometry.frame must be laboratory")
    if physics.get("model") != "inviscid_graph":
        raise ValueError("physics.model must be inviscid_graph")
    for key, expected in (("density", 1), ("gravity", 0), ("surface_tension", 0),
                          ("gas_pressure", 0)):
        if not _number(physics.get(key)) or physics[key] != expected:
            raise ValueError(f"physics.{key} must be {expected} for this inviscid pilot")
    kind = physics.get("initial_kind")
    if not isinstance(kind, str) or kind not in {"accelerating_plug", "rest", "stationary_snapshot"}:
        raise ValueError("physics.initial_kind must select accelerating_plug, rest or stationary_snapshot")
    shape = geometry.get("shape")
    if not isinstance(shape, dict):
        raise ValueError("geometry.shape must be an object")
    if kind == "accelerating_plug":
        if (set(shape) != {"kind", "radius", "height"} or shape.get("kind") != "cylinder"
                or not _number(shape.get("radius")) or shape["radius"] != 1
                or not _number(shape.get("height")) or shape["height"] != 1):
            raise ValueError("accelerating-plug geometry.shape must be a unit-radius, unit-height cylinder")
    else:
        if set(shape) != SHAPE_FIELDS or shape.get("kind") != "cone":
            raise ValueError("geometry.shape must contain the rounded-cone shape fields")
        for key in SHAPE_FIELDS - {"kind"}:
            if not _number(shape[key]):
                raise ValueError(f"geometry.shape.{key} must be a finite number")
        Cavity(**shape)
        if shape["domain_radius"] > 10 or abs(shape["bottom_z"]) > 12:
            raise ValueError("geometry.shape exceeds the bounded pilot domain")
    numerics = case.get("numerics")
    if not isinstance(numerics, dict) or set(numerics) != NUMERIC_FIELDS:
        raise ValueError("numerics must contain exactly the documented numerical fields")
    bounds = {"mesh_size": (0.1, 1), "apex_size": (1e-5, 1), "dt": (1e-7, 0.01),
              "t_end": (1e-7, 0.1), "max_wall_s": (1, 3600)}
    for key, (lower, upper) in bounds.items():
        value = numerics[key]
        if not _number(value) or not lower <= value <= upper:
            raise ValueError(f"numerics.{key} must lie in [{lower}, {upper}]")
    for key, upper in (("max_steps", 2000), ("threads", 2), ("output_every", 2000)):
        if type(numerics[key]) is not int or not 1 <= numerics[key] <= upper:
            raise ValueError(f"numerics.{key} must be an integer in [1, {upper}]")
    if numerics["apex_size"] > numerics["mesh_size"]:
        raise ValueError("numerics.apex_size must not exceed numerics.mesh_size")
    if numerics["dt"] > numerics["t_end"]:
        raise ValueError("numerics.dt must not exceed numerics.t_end")
    if math.ceil(numerics["t_end"] / numerics["dt"] - 1e-10) > numerics["max_steps"]:
        raise ValueError("numerics.max_steps cannot reach t_end at the declared dt")
    if kind != "accelerating_plug" and numerics["t_end"] > 0.05:
        raise ValueError("numerics.t_end must not exceed 0.05 for the cavity pilot")
    if kind != "accelerating_plug":
        count = max(128, math.ceil((shape["width"] + shape["closure_width"])
                                   / math.sqrt(numerics["apex_size"])))
        if count > 4096:
            raise ValueError("numerics.apex_size would exceed 4096 surface control points")
    source = physics.get("source")
    if "source" not in physics:
        raise ValueError("physics.source must be explicit, including null for analytic or rest data")
    if kind != "stationary_snapshot":
        if source is not None:
            raise ValueError("physics.source must be null for analytic or rest initial data")
        return
    if not isinstance(source, dict) or set(source) != SOURCE_FIELDS:
        raise ValueError("physics.source must contain exactly the snapshot binding fields")
    for key in ("case", "manifest", "vtu", "summary"):
        if not isinstance(source[key + "_file"], str) or not source[key + "_file"]:
            raise ValueError(f"physics.source.{key}_file must be a path string")
        if not isinstance(source[key + "_sha256"], str) or not SHA256.fullmatch(source[key + "_sha256"]):
            raise ValueError(f"physics.source.{key}_sha256 must be a full SHA-256")
    if (not isinstance(source["component_commit"], str)
            or not COMMIT.fullmatch(source["component_commit"])):
        raise ValueError("physics.source.component_commit must be a clean full Git commit")
    if source["pyoomph_commit"] != PIN:
        raise ValueError("physics.source.pyoomph_commit differs from the dependency pin")
    if not verify_source:
        return
    case_path, case_bytes = _read_source(source, "case")
    manifest_path, manifest_bytes = _read_source(source, "manifest")
    vtu_path, _ = _read_source(source, "vtu")
    summary_path, summary_bytes = _read_source(source, "summary")
    prepared = json.loads(case_bytes.decode("utf-8"))
    _, _, manufactured = parse_initial_flow_case(prepared)
    if manufactured or prepared["geometry"]["shape"] != shape:
        raise ValueError("physics.source case must be a matching non-manufactured cavity preparation")
    if prepared["physics"]["flow"]["flux"] != 1:
        raise ValueError("physics.source preparation flux must be one for this nondimensional pilot")
    manifest = json.loads(manifest_bytes.decode("utf-8"))
    if (not isinstance(manifest, dict) or manifest.get("schema") != "pyoomph-runner-manifest-v1"
            or manifest.get("case_sha256") != source["case_sha256"]
            or manifest.get("case_id") != prepared["case_id"]
            or manifest.get("component_commit") != source["component_commit"]
            or not isinstance(manifest.get("pyoomph"), dict)
            or manifest["pyoomph"].get("commit") != PIN):
        raise ValueError("physics.source.manifest does not bind the prepared case, source and dependency")
    if (not isinstance(manifest.get("case_file"), str)
            or vtu_path != manifest_path.parent / "liquid" / "liquid_000000.vtu"
            or summary_path != manifest_path.parent / "summary.json"
            or Path(manifest.get("case_file", "")).resolve() != case_path):
        raise ValueError("physics.source files do not belong to the same prepared run")
    summary = json.loads(summary_bytes.decode("utf-8"))
    if (not isinstance(summary, dict) or summary.get("status") != "reached_stop"
            or summary.get("manufactured") is not False):
        raise ValueError("physics.source summary is not a completed physical preparation")
    for key in ("mesh_size", "apex_size"):
        if not _number(summary.get(key)) or summary[key] != numerics[key]:
            raise ValueError(f"numerics.{key} must match the prepared snapshot mesh")
