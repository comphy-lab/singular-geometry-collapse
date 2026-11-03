"""Validate or solve one stationary axisymmetric initial-flow case."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from singular_geometry.initial_flow_cases import CASE_FIELDS_USED, parse_initial_flow_case
from singular_geometry.provenance import component_commit, create_run_manifest, pyoomph_revision


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="One stationary initial-flow solve; no free-surface evolution")
    parser.add_argument("case", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mesh-size", type=float, required=True)
    parser.add_argument("--apex-size", type=float, required=True)
    parser.add_argument("--solver", choices=["superlu"], default="superlu")
    parser.add_argument("--compiler", choices=["system", "tcc"], default="system")
    parser.add_argument("--max-reference-relative-error", type=float, default=0.1,
                        help="manufactured verification refusal threshold; does not establish convergence")
    parser.add_argument("--check", action="store_true")
    return parser


def imported_pyoomph_path() -> str:
    import pyoomph

    expected = Path(importlib.metadata.distribution("pyoomph").locate_file("pyoomph")).resolve()
    actual_file = getattr(pyoomph, "__file__", None)
    if not actual_file or not Path(actual_file).resolve().is_relative_to(expected):
        raise SystemExit("refused: imported pyoomph does not belong to the installed distribution")
    return str(Path(actual_file).resolve())


def finalise_summary(result: dict, manufactured: bool, limit: float) -> dict:
    invalid = []

    def sanitise(value, path=""):
        if isinstance(value, float) and not math.isfinite(value):
            invalid.append(path)
            return None
        if isinstance(value, dict):
            return {key: sanitise(item, path+"."+key if path else key) for key, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [sanitise(item, f"{path}[{index}]") for index, item in enumerate(value)]
        return value

    summary = sanitise(result)
    if invalid:
        summary["nonfinite_observables"] = invalid
        summary["status"] = "verification_failed" if manufactured else "nonfinite_observable"
    if manufactured:
        values = summary["integrals"]
        errors = {}
        for name in ["gradient", "potential"]:
            reference, error = values.get("reference_"+name+"_sq"), values.get(name+"_error_sq")
            valid = (isinstance(reference, (int, float)) and isinstance(error, (int, float))
                     and reference > 0 and error >= 0)
            ratio = error/reference if valid else None
            errors[name] = math.sqrt(ratio) if ratio is not None and math.isfinite(ratio) else None
        summary["reference_relative_errors"] = errors
        summary["reference_relative_error_limit"] = limit
        if any(value is None or not math.isfinite(value) or value > limit for value in errors.values()):
            summary["status"] = "verification_failed"
    return summary


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(raw)
    try:
        data = args.case.read_bytes()
        case = json.loads(data.decode("utf-8"))
        cavity, flow, manufactured = parse_initial_flow_case(case)
    except (OSError, ValueError, TypeError, RecursionError, ArithmeticError) as error:
        raise SystemExit(f"refused: {error}") from error
    if not (math.isfinite(args.mesh_size) and math.isfinite(args.apex_size)
            and 0 < args.apex_size <= args.mesh_size):
        raise SystemExit("refused: mesh sizes must be finite, positive and apex-size <= mesh-size")
    if not math.isfinite(args.max_reference_relative_error) or args.max_reference_relative_error <= 0:
        raise SystemExit("refused: reference-error threshold must be finite and positive")
    output = args.out.resolve()
    if output.is_relative_to(ROOT.resolve()):
        raise SystemExit("refused: output must be outside the component checkout")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise SystemExit("refused: output directory must be new or empty")
    case_hash = hashlib.sha256(data).hexdigest()
    if args.check:
        print(json.dumps({"check": "passed", "case_id": case["case_id"], "case_sha256": case_hash,
                          "model": "stationary_initial_potential", "manufactured": manufactured}))
        return 0
    commit = component_commit(ROOT)
    revision = pyoomph_revision()
    if commit == "unknown" or commit.endswith("-dirty"):
        raise SystemExit("refused: source must be clean and committed before native execution")
    import tomllib
    with (ROOT / "pyproject.toml").open("rb") as stream:
        pinned = tomllib.load(stream)["tool"]["uv"]["sources"]["pyoomph"]["rev"]
    if revision["commit"] != pinned:
        raise SystemExit("refused: installed pyoomph does not match the component's source pin")
    package_path = imported_pyoomph_path()
    from singular_geometry.initial_flow import solve_initial_flow
    output.mkdir(parents=True, exist_ok=True)
    manifest = {"schema": "pyoomph-runner-manifest-v1", "created_at": datetime.now(timezone.utc).isoformat(),
                "case_file": str(args.case.resolve()), "case_sha256": case_hash, "case_id": case["case_id"],
                "case_fields_used": CASE_FIELDS_USED, "units": "nondimensional as declared by case",
                "argv": [str(Path(__file__).resolve()), *raw], "component_commit": commit,
                "runner": {"path": str(Path(__file__).resolve()),
                           "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
                "pyoomph": revision, "pyoomph_module": package_path}
    create_run_manifest(output, manifest)
    progress = output / "progress.jsonl"
    with progress.open("a", encoding="utf-8") as stream:
        stream.write(json.dumps({"event": "start", "case_id": case["case_id"]}) + "\n")
        stream.flush()
    try:
        result = solve_initial_flow(cavity, flow, output, mesh_size=args.mesh_size,
                                    apex_size=args.apex_size, manufactured=manufactured,
                                    solver=args.solver, compiler=args.compiler)
        result = finalise_summary(result, manufactured, args.max_reference_relative_error)
        serialised = json.dumps(result, indent=2, allow_nan=False) + "\n"
        with (output / "summary.json").open("x", encoding="utf-8") as stream:
            stream.write(serialised)
            stream.flush()
            os.fsync(stream.fileno())
        with progress.open("a", encoding="utf-8") as stream:
            stream.write(json.dumps({"event": "end", "status": result["status"],
                                     "degrees_of_freedom": result["degrees_of_freedom"]}) + "\n")
    except Exception as error:
        with progress.open("a", encoding="utf-8") as stream:
            stream.write(json.dumps({"event": "failed", "error": str(error)}) + "\n")
        raise
    return 0 if result["status"] == "reached_stop" else 1


if __name__ == "__main__":
    raise SystemExit(main())
