"""Hash-bound native verification evidence; this never grants compute admission."""

from __future__ import annotations

from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import re

from .paraboloid_cases import PIN

REQUIRED_CHECKS = {"hydrostatic_flat", "viscous_decay", "laplace_bubble", "gas_neck_surgery"}


@dataclass(frozen=True)
class VerificationContext:
    path: str
    sha256: str
    source_commit: str
    pyoomph_commit: str
    checks: tuple

    def manifest_record(self):
        return asdict(self)


def _read_bound(path_value, expected_hash):
    if not isinstance(path_value, str) or not Path(path_value).is_absolute():
        raise ValueError("verification artifacts must use absolute paths")
    raw = Path(path_value).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected_hash:
        raise ValueError("verification artifact hash changed")
    value = json.loads(raw.decode("utf-8"))
    if not isinstance(value, dict):
        raise ValueError("verification artifact must be an object")
    return value


def read_verification_gate(path: Path, *, source_commit: str,
                           expected_sha256: str | None = None) -> VerificationContext:
    """Rehash exact-source native summaries, manifests and their original case files."""
    path = path.resolve()
    if not isinstance(source_commit, str) or not re.fullmatch("[0-9a-f]{40}", source_commit):
        raise ValueError("native verification requires a clean immutable source commit")
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if expected_sha256 is not None and digest != expected_sha256:
        raise ValueError("verification gate changed after runner attribution")
    gate = json.loads(raw.decode("utf-8"))
    if not isinstance(gate, dict) or set(gate) != {"schema", "source_commit", "pyoomph_commit", "checks"}:
        raise ValueError("verification gate has unsupported fields")
    if gate["schema"] != "paraboloid-verification-gate-v1":
        raise ValueError("unsupported verification gate schema")
    if gate["source_commit"] != source_commit or gate["pyoomph_commit"] != PIN:
        raise ValueError("verification gate does not bind the current source and dependency")
    checks = gate["checks"]
    if not isinstance(checks, list) or len(checks) != len(REQUIRED_CHECKS):
        raise ValueError("verification gate requires exactly the four native operators")
    seen = set()
    for check in checks:
        if not isinstance(check, dict) or set(check) != {
                "operator", "summary_file", "summary_sha256", "manifest_file", "manifest_sha256"}:
            raise ValueError("malformed native verification binding")
        operator = check["operator"]
        if not isinstance(operator, str) or operator not in REQUIRED_CHECKS or operator in seen:
            raise ValueError("duplicate or unexpected native operator")
        seen.add(operator)
        summary = _read_bound(check["summary_file"], check["summary_sha256"])
        manifest = _read_bound(check["manifest_file"], check["manifest_sha256"])
        if (Path(check["summary_file"]).resolve().name != "summary.json"
                or Path(check["manifest_file"]).resolve().name != "run-manifest.json"
                or Path(check["summary_file"]).resolve().parent
                != Path(check["manifest_file"]).resolve().parent):
            raise ValueError("verification summary and manifest do not belong to one run")
        if (manifest.get("schema") != "pyoomph-runner-manifest-v1"
                or manifest.get("component_commit") != source_commit
                or not isinstance(manifest.get("pyoomph"), dict)
                or manifest["pyoomph"].get("commit") != PIN):
            raise ValueError("native verifier source or dependency differs")
        case = _read_bound(manifest.get("case_file"), manifest.get("case_sha256"))
        if case.get("case_id") != manifest.get("case_id"):
            raise ValueError("native verifier case identity differs")
        if operator == "hydrostatic_flat":
            from .paraboloid_cases import validate_hydrostatic_flat_case
            validate_hydrostatic_flat_case(case)
            if (case.get("geometry", {}).get("shape", {}).get("kind") != "flat"
                    or case["physics"]["Bo"] != 1 or case["physics"]["Oh"] != 0.1
                    or summary.get("verification_status") != "verification_passed"
                    or summary.get("verification_operator") != operator
                    or summary.get("status") != "reached_stop"):
                raise ValueError("flat native verification has not passed")
        else:
            from .operator_cases import validate_operator_case
            validate_operator_case(case)
            if (case.get("physics", {}).get("operator") != operator
                    or summary.get("operator") != operator
                    or summary.get("status") != "verification_passed"):
                raise ValueError("native operator verification has not passed")
    return VerificationContext(str(path), digest, source_commit, PIN, tuple(checks))
