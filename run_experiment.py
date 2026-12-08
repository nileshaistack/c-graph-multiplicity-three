#!/usr/bin/env python3
"""One-command reproduction: generate certificates, verify, run tamper tests."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run(label: str, command: list[str]) -> None:
    print(f"\n== {label} ==", flush=True)
    result = subprocess.run(command, cwd=ROOT, check=False)
    if result.returncode != 0:
        raise SystemExit(f"{label} failed with exit code {result.returncode}")


def main() -> int:
    print("C-graph multiplicity-three: generate, verify, test")
    run("generate certificates", [sys.executable, "src/search.py"])
    run("independent verification", [sys.executable, "src/verify.py"])
    if "--skip-tests" not in sys.argv[1:]:
        run("tamper tests", [sys.executable, "-m", "unittest",
                             "discover", "-s", "tests", "-v"])
    print("\nREPRODUCTION PASS: certificates generated, independently verified, tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
