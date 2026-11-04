"""Hash/source identity checks using synthetic artifacts, never native pass claims."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from singular_geometry.operator_cases import operator_case
from singular_geometry.paraboloid_cases import PIN, hydrostatic_flat_case
from singular_geometry.verification_gate import read_verification_gate


def write(path, value):
    path.write_text(json.dumps(value), encoding="utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def packet(root):
    checks = []
    source = "a"*40
    for operator in ("hydrostatic_flat", "viscous_decay", "laplace_bubble", "gas_neck_surgery"):
        directory = root/operator
        directory.mkdir()
        if operator == "hydrostatic_flat":
            case = hydrostatic_flat_case("flat")
            summary = {"status": "reached_stop", "verification_status": "verification_passed",
                       "verification_operator": operator}
        else:
            case = operator_case(operator)
            summary = {"status": "verification_passed", "operator": operator}
        case_file = directory/"case.json"
        case_hash = write(case_file, case)
        manifest = {"schema": "pyoomph-runner-manifest-v1", "component_commit": source,
                    "pyoomph": {"commit": PIN}, "case_file": str(case_file),
                    "case_sha256": case_hash, "case_id": case["case_id"]}
        summary_file, manifest_file = directory/"summary.json", directory/"run-manifest.json"
        checks.append({"operator": operator, "summary_file": str(summary_file),
                       "summary_sha256": write(summary_file, summary),
                       "manifest_file": str(manifest_file), "manifest_sha256": write(manifest_file, manifest)})
    value = {"schema": "paraboloid-verification-gate-v1", "source_commit": source,
             "pyoomph_commit": PIN, "checks": checks}
    gate = root/"gate.json"
    write(gate, value)
    return gate, value


class GateTests(unittest.TestCase):
    def test_rehashed_shortened_or_coarsened_flat_protocol_refused(self):
        for mutation in ("short", "coarse", "geometry"):
            with self.subTest(mutation=mutation), tempfile.TemporaryDirectory() as tmp:
                gate, value = packet(Path(tmp))
                check = value["checks"][0]
                manifest_path = Path(check["manifest_file"])
                manifest = json.loads(manifest_path.read_text())
                case_path = Path(manifest["case_file"])
                case = json.loads(case_path.read_text())
                if mutation == "short":
                    case["numerics"].update(t_end=1e-5, dt=2e-6)
                elif mutation == "coarse":
                    case["numerics"].update(mesh_size=0.3, interface_size=0.1)
                else:
                    case["geometry"]["shape"]["outer_radius"] = 3
                manifest["case_sha256"] = write(case_path, case)
                check["manifest_sha256"] = write(manifest_path, manifest)
                write(gate, value)
                with self.assertRaisesRegex(ValueError, "fixed hydrostatic"):
                    read_verification_gate(gate, source_commit="a"*40)

    def test_complete_hash_bound_packet_and_revalidation(self):
        with tempfile.TemporaryDirectory() as tmp:
            gate, value = packet(Path(tmp))
            context = read_verification_gate(gate, source_commit="a"*40)
            self.assertEqual(len(context.checks), 4)
            self.assertEqual(read_verification_gate(gate, source_commit="a"*40,
                             expected_sha256=context.sha256), context)
            value["source_commit"] = "b"*40
            write(gate, value)
            with self.assertRaisesRegex(ValueError, "changed"):
                read_verification_gate(gate, source_commit="a"*40, expected_sha256=context.sha256)

    def test_changed_summary_case_and_source_refuse(self):
        for artifact in ("summary", "case", "source"):
            with self.subTest(artifact=artifact), tempfile.TemporaryDirectory() as tmp:
                gate, value = packet(Path(tmp))
                check = value["checks"][1]
                if artifact == "summary":
                    Path(check["summary_file"]).write_text("{}")
                elif artifact == "case":
                    (Path(check["summary_file"]).parent/"case.json").write_text("{}")
                with self.assertRaises(ValueError):
                    read_verification_gate(gate, source_commit="b"*40 if artifact == "source" else "a"*40)

    def test_rehashed_failed_summary_and_duplicate_operator_refuse(self):
        for mutation in ("failed", "duplicate"):
            with self.subTest(mutation=mutation), tempfile.TemporaryDirectory() as tmp:
                gate, value = packet(Path(tmp))
                if mutation == "failed":
                    check = value["checks"][1]
                    check["summary_sha256"] = write(Path(check["summary_file"]),
                        {"status": "verification_failed", "operator": "viscous_decay"})
                else:
                    value["checks"][1] = value["checks"][0]
                write(gate, value)
                with self.assertRaises(ValueError):
                    read_verification_gate(gate, source_commit="a"*40)
