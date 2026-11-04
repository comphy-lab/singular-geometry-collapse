"""Validate or evolve one two-fluid axisymmetric paraboloid release case."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from singular_geometry.paraboloid_cases import (  # noqa: E402
    CASE_FIELDS_USED, PIN, validate_paraboloid_case, validate_hydrostatic_flat_case)
from singular_geometry.provenance import (  # noqa: E402
    component_commit, create_run_manifest, pyoomph_revision)
from singular_geometry.verification_gate import read_verification_gate  # noqa: E402

SUCCESS_STATUSES = {"reached_stop", "topology_candidate", "resolution_stop", "entrainment_cutoff"}
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("case", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--check", action="store_true",
                        help="validate inputs and output ownership without native imports or writes")
    parser.add_argument("--verification-gate", type=Path,
                        help="external exact-source native verification gate; grants no resources")
    return parser


def imported_pyoomph_path() -> str:
    import pyoomph

    expected = Path(importlib.metadata.distribution("pyoomph").locate_file("pyoomph")).resolve()
    actual = getattr(pyoomph, "__file__", None)
    if not actual or not Path(actual).resolve().is_relative_to(expected):
        raise SystemExit("refused: imported pyoomph does not belong to the installed distribution")
    return str(Path(actual).resolve())


def require_topology_dependency() -> str:
    if importlib.util.find_spec("shapely") is None:
        raise SystemExit("refused: the recorded environment must include pyoomph's shapely topology extra")
    return importlib.metadata.version("shapely")


def solve_case(case: dict, output: Path, record, *, verification_context=None) -> dict:
    from singular_geometry.paraboloid_dynamics import solve_paraboloid

    return solve_paraboloid(case, output, record, verification_context=verification_context)


def finalise_summary(result: dict) -> dict:
    """Convert nonfinite diagnostics into a classified failure, retaining their paths."""
    invalid = []

    def clean(value, path=""):
        if isinstance(value, float) and not math.isfinite(value):
            invalid.append(path)
            return None
        if isinstance(value, dict):
            return {key: clean(item, path + "." + key if path else key)
                    for key, item in value.items()}
        if isinstance(value, (list, tuple)):
            return [clean(item, f"{path}[{index}]") for index, item in enumerate(value)]
        return value

    if not isinstance(result, dict) or not isinstance(result.get("status"), str):
        raise ValueError("native result must contain a status string")
    summary = clean(result)
    if invalid:
        summary.update(status="nonfinite_observable", classification="unresolved",
                       entrainment_confirmed=False, nonfinite_observables=invalid)
    return summary


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(raw)
    try:
        data = args.case.read_bytes()
        case = json.loads(data.decode("utf-8"))
        validate_paraboloid_case(case)
        if case["geometry"]["shape"]["kind"] == "flat":
            validate_hydrostatic_flat_case(case)
    except (OSError, ValueError, TypeError, RecursionError, ArithmeticError) as error:
        raise SystemExit(f"refused: {error}") from error
    output = args.out.resolve()
    if output.is_relative_to(ROOT.resolve()):
        raise SystemExit("refused: output must be outside the component checkout")
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise SystemExit("refused: output directory must be new or empty")
    cpus = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    if cpus is not None and case["numerics"]["threads"] > len(cpus):
        raise SystemExit("refused: numerics.threads exceeds the enforced CPU affinity")
    case_hash = hashlib.sha256(data).hexdigest()
    context = None
    if args.verification_gate is not None:
        try:
            context = read_verification_gate(args.verification_gate, source_commit=component_commit(ROOT))
        except (OSError, ValueError, TypeError) as error:
            raise SystemExit(f"refused: verification gate: {error}") from error
    if args.check:
        print(json.dumps({"check": "passed", "case_id": case["case_id"],
                          "case_sha256": case_hash, "model": case["physics"]["model"],
                          "native_verified": False, "resource_admission": "separate"}))
        return 0
    commit = component_commit(ROOT)
    if not re.fullmatch("[0-9a-f]{40}", commit):
        raise SystemExit("refused: source must be clean and committed before native execution")
    if case["geometry"]["shape"]["kind"] == "paraboloid" and context is None:
        raise SystemExit("refused: native cavity evolution requires the exact-source verification gate")
    revision = pyoomph_revision()
    with (ROOT / "pyproject.toml").open("rb") as stream:
        pin = tomllib.load(stream)["tool"]["uv"]["sources"]["pyoomph"]["rev"]
    if pin != PIN or revision["commit"] != pin:
        raise SystemExit("refused: installed pyoomph does not match the component's source pin")
    shapely_version = require_topology_dependency()
    package_path = imported_pyoomph_path()
    manifest = {"schema": "pyoomph-runner-manifest-v1",
                "created_at": datetime.now(timezone.utc).isoformat(),
                "case_file": str(args.case.resolve()), "case_sha256": case_hash,
                "case_id": case["case_id"], "case_fields_used": CASE_FIELDS_USED,
                "units": "capillary: liquid density=surface tension=cavity opening radius=1",
                "argv": [str(Path(__file__).resolve()), *raw], "component_commit": commit,
                "runner": {"path": str(Path(__file__).resolve()),
                           "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
                "pyoomph": revision, "pyoomph_module": package_path,
                "topology_dependency": {"shapely_version": shapely_version},
                "verification_gate": context.manifest_record() if context is not None else None,
                "threads": case["numerics"]["threads"], "effective_cpu_affinity": cpus,
                "thread_environment": {key: os.environ.get(key) for key in THREAD_VARIABLES}}
    output.mkdir(parents=True, exist_ok=True)
    create_run_manifest(output, manifest)
    progress = output / "progress.jsonl"

    def record(event):
        serialised = json.dumps(event, allow_nan=False) + "\n"
        with progress.open("a", encoding="utf-8") as stream:
            stream.write(serialised)
            stream.flush()
            os.fsync(stream.fileno())

    def write_summary(summary):
        serialised = json.dumps(summary, indent=2, allow_nan=False) + "\n"
        with (output / "summary.json").open("x", encoding="utf-8") as stream:
            stream.write(serialised)
            stream.flush()
            os.fsync(stream.fileno())

    record({"event": "start", "case_id": case["case_id"], "component_commit": commit})
    try:
        result = (solve_case(case, output, record, verification_context=context)
                  if context is not None else solve_case(case, output, record))
        summary = finalise_summary(result)
        write_summary(summary)
        record({"event": "end", "status": summary["status"]})
    except BaseException as error:
        status = "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed"
        failure = {"event": status, "error_type": type(error).__name__, "error": str(error)}
        record(failure)
        if not (output / "summary.json").exists():
            write_summary({"status": status, "classification": "unresolved",
                           "entrainment_confirmed": False, "error": failure,
                           "final": None, "final_field_output": "not certified after exception"})
        raise
    return 0 if summary["status"] in SUCCESS_STATUSES else 1


if __name__ == "__main__":
    raise SystemExit(main())
