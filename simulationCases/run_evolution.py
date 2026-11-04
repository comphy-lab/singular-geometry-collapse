"""Validate or evolve one inviscid axisymmetric free-surface graph case."""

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
import tomllib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from singular_geometry.evolution_cases import (  # noqa: E402
    CASE_FIELDS_USED, file_sha256, source_artifacts, validate_evolution_case)
from singular_geometry.provenance import (  # noqa: E402
    component_commit, create_run_manifest, pyoomph_revision)

SUCCESS_STATUSES = {"reached_stop", "resolved_cutoff"}
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0], allow_abbrev=False)
    parser.add_argument("case", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--check", action="store_true",
                        help="validate case, source bindings and output path without native imports")
    return parser


def imported_pyoomph_path() -> str:
    import pyoomph

    expected = Path(importlib.metadata.distribution("pyoomph").locate_file("pyoomph")).resolve()
    actual = getattr(pyoomph, "__file__", None)
    if not actual or not Path(actual).resolve().is_relative_to(expected):
        raise SystemExit("refused: imported pyoomph does not belong to the installed distribution")
    return str(Path(actual).resolve())


def solve_case(case: dict, output: Path, record) -> dict:
    from singular_geometry.evolution import solve_evolution

    return solve_evolution(case, output, record)


def finalise_summary(result: dict) -> dict:
    """Keep a complete failure summary when any native observable is nonfinite."""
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
        summary["status"] = "nonfinite_observable"
        summary["nonfinite_observables"] = invalid
    return summary


def main(argv: list[str] | None = None) -> int:
    raw = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(raw)
    try:
        data = args.case.read_bytes()
        case = json.loads(data.decode("utf-8"))
        validate_evolution_case(case)
        artifacts = source_artifacts(case)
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
    if args.check:
        print(json.dumps({"check": "passed", "case_id": case["case_id"], "case_sha256": case_hash,
                          "model": case["physics"]["model"], "source_artifacts": artifacts}))
        return 0
    commit = component_commit(ROOT)
    if commit == "unknown" or commit.endswith("-dirty"):
        raise SystemExit("refused: source must be clean and committed before native execution")
    revision = pyoomph_revision()
    with (ROOT / "pyproject.toml").open("rb") as stream:
        pin = tomllib.load(stream)["tool"]["uv"]["sources"]["pyoomph"]["rev"]
    if revision["commit"] != pin:
        raise SystemExit("refused: installed pyoomph does not match the component's source pin")
    package_path = imported_pyoomph_path()
    manifest = {"schema": "pyoomph-runner-manifest-v1",
                "created_at": datetime.now(timezone.utc).isoformat(),
                "case_file": str(args.case.resolve()), "case_sha256": case_hash,
                "case_id": case["case_id"], "case_fields_used": CASE_FIELDS_USED,
                "units": "nondimensional as declared by case",
                "argv": [str(Path(__file__).resolve()), *raw],
                "component_commit": commit,
                "runner": {"path": str(Path(__file__).resolve()),
                           "sha256": file_sha256(Path(__file__))},
                "pyoomph": revision, "pyoomph_module": package_path,
                "threads": case["numerics"]["threads"], "effective_cpu_affinity": cpus,
                "thread_environment": {key: os.environ.get(key) for key in THREAD_VARIABLES},
                "source_artifacts": artifacts}
    output.mkdir(parents=True, exist_ok=True)
    create_run_manifest(output, manifest)
    progress = output / "progress.jsonl"

    def record(event):
        serialised = json.dumps(event, allow_nan=False) + "\n"
        with progress.open("a", encoding="utf-8") as stream:
            stream.write(serialised)
            stream.flush()
            os.fsync(stream.fileno())

    record({"event": "start", "case_id": case["case_id"], "component_commit": commit})
    try:
        summary = finalise_summary(solve_case(case, output, record))
        serialised = json.dumps(summary, indent=2, allow_nan=False) + "\n"
        with (output / "summary.json").open("x", encoding="utf-8") as stream:
            stream.write(serialised)
            stream.flush()
            os.fsync(stream.fileno())
        record({"event": "end", "status": summary["status"]})
    except BaseException as error:
        record({"event": "interrupted" if isinstance(error, (KeyboardInterrupt, SystemExit)) else "failed",
                "error_type": type(error).__name__, "error": str(error)})
        raise
    return 0 if summary["status"] in SUCCESS_STATUSES else 1


if __name__ == "__main__":
    raise SystemExit(main())
