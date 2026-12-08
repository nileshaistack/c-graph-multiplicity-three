"""Tamper tests for the standalone C-graph verifier."""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERIFY = ROOT / "src" / "verify.py"
DATA = ROOT / "data"


def run_verifier(root: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(VERIFY), str(root)],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )


def make_root(tmp: str) -> Path:
    root = Path(tmp) / "repo"
    shutil.copytree(DATA, root / "data")
    return root


class VerifierTamperTests(unittest.TestCase):
    def test_clean_certificates_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = make_root(tmp)
            result = run_verifier(root)
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertIn("PASS", result.stdout)

    def test_altered_family_theta_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = make_root(tmp)
            path = root / "data" / "family.csv"
            with path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            fields = rows[0].keys()
            rows[0]["theta"] = str(int(rows[0]["theta"]) + 1)
            with path.open("w", newline="", encoding="utf-8") as fh:
                writer = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            result = run_verifier(root)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("FAIL", result.stdout)

    def test_missing_family_row_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = make_root(tmp)
            path = root / "data" / "family.csv"
            lines = path.read_text(encoding="utf-8").splitlines()
            del lines[1]
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            result = run_verifier(root)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("FAIL", result.stdout)

    def test_altered_null_vector_is_detected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = make_root(tmp)
            path = root / "data" / "seed.json"
            data = json.loads(path.read_text(encoding="utf-8"))
            data["null_vectors"][0][0] = str(int(data["null_vectors"][0][0]) + 1)
            path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n",
                            encoding="utf-8")
            result = run_verifier(root)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("FAIL", result.stdout)


if __name__ == "__main__":
    unittest.main()
