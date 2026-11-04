"""Run one explicit two-fluid operator verification case into private output."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
import os
from pathlib import Path
import re
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"src"))

from singular_geometry.operator_cases import validate_operator_case, operator_fields_used  # noqa: E402
from singular_geometry.paraboloid_cases import PIN  # noqa: E402
from singular_geometry.provenance import component_commit, create_run_manifest, pyoomph_revision  # noqa: E402


def native_path():
    import pyoomph

    actual = Path(pyoomph.__file__).resolve()
    installed = Path(importlib.metadata.distribution("pyoomph").locate_file("pyoomph")).resolve()
    if not actual.is_relative_to(installed):
        raise SystemExit("refused: imported pyoomph is outside its installed distribution")
    return str(actual)


def solve_case(case, output, record):
    from operators import solve_operator

    return solve_operator(case, output, record)


def topology_version():
    if importlib.util.find_spec("shapely") is None:
        raise SystemExit("refused: gas surgery needs the recorded Shapely topology dependency")
    return importlib.metadata.version("shapely")


def main(argv=None):
    raw = list(sys.argv[1:] if argv is None else argv)
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("case", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(raw)
    try:
        payload = args.case.read_bytes()
        case = json.loads(payload.decode("utf-8"))
        validate_operator_case(case)
    except (OSError, ValueError, TypeError, ArithmeticError) as error:
        raise SystemExit(f"refused: {error}") from error
    output = args.out.resolve()
    if output.is_relative_to(ROOT):
        raise SystemExit("refused: verification output must be outside the component")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise SystemExit("refused: output must be new or empty")
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    if affinity is not None and case["numerics"]["threads"] > len(affinity):
        raise SystemExit("refused: thread count exceeds enforced affinity")
    digest = hashlib.sha256(payload).hexdigest()
    if args.check:
        print(json.dumps({"check": "passed", "case_id": case["case_id"],
                          "case_sha256": digest, "native_verified": False}))
        return 0
    commit = component_commit(ROOT)
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise SystemExit("refused: native verification requires clean committed source")
    with (ROOT/"pyproject.toml").open("rb") as stream:
        declared = tomllib.load(stream)["tool"]["uv"]["sources"]["pyoomph"]["rev"]
    revision = pyoomph_revision()
    if declared != PIN or revision.get("commit") != PIN:
        raise SystemExit("refused: native verification dependency pin mismatch")
    shapely = topology_version() if case["physics"]["operator"] == "gas_neck_surgery" else None
    imported_path = native_path()
    output.mkdir(parents=True, exist_ok=True)
    create_run_manifest(output, {"schema": "pyoomph-runner-manifest-v1",
        "created_at": datetime.now(timezone.utc).isoformat(), "case_id": case["case_id"],
        "case_file": str(args.case.resolve()), "case_sha256": digest,
        "case_fields_used": operator_fields_used(case), "component_commit": commit,
        "pyoomph": revision, "pyoomph_module": imported_path,
        "argv": [str(Path(__file__).resolve()), *raw], "units": "as declared in verification case",
        "runner": {"path": str(Path(__file__).resolve()),
                   "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
        "threads": case["numerics"]["threads"], "effective_cpu_affinity": affinity,
        "topology_dependency": {"shapely_version": shapely},
        "thread_environment": {key: os.environ.get(key) for key in
            ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")}})

    def record(value):
        text = json.dumps(value, allow_nan=False)+"\n"
        with (output/"progress.jsonl").open("a", encoding="utf-8") as stream:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())

    def summary(value):
        text = json.dumps(value, indent=2, allow_nan=False)+"\n"
        with (output/"summary.json").open("x", encoding="utf-8") as stream:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())

    record({"event": "start", "operator": case["physics"]["operator"], "component_commit": commit})
    try:
        result = solve_case(case, output, record)
        if not isinstance(result, dict) or result.get("status") not in ("verification_passed", "verification_failed"):
            raise ValueError("verification fixture must return an explicit verification verdict")
        summary(result)
        record({"event": "end", "status": result["status"]})
    except BaseException as error:
        status = "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed"
        failure = {"event": status, "error_type": type(error).__name__, "error": str(error)}
        record(failure)
        if not (output/"summary.json").exists():
            summary({"status": status, "operator": case["physics"]["operator"], "error": failure})
        raise
    return 0 if result["status"] == "verification_passed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
