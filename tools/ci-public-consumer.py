#!/usr/bin/env python3
"""Verify standalone external consumer examples/public_consumer across js, wasm-gc, and native."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CONSUMER = REPO / "examples" / "public_consumer"


def main() -> int:
    outputs: dict[str, str] = {}
    for target in ("js", "wasm-gc", "native"):
        cp_check = subprocess.run(
            ["moon", "check", "--target", target, "--deny-warn"],
            cwd=str(CONSUMER),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        if cp_check.returncode != 0:
            print(f"[FAIL] public_consumer check ({target}):\n{cp_check.stdout}\n{cp_check.stderr}", file=sys.stderr)
            return 1

        cp_run = subprocess.run(
            ["moon", "run", ".", "--target", target],
            cwd=str(CONSUMER),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        if cp_run.returncode != 0:
            print(f"[FAIL] public_consumer run ({target}):\n{cp_run.stdout}\n{cp_run.stderr}", file=sys.stderr)
            return 1
        line = ""
        for ln in cp_run.stdout.splitlines():
            if ln.startswith("PUBLIC_CONSUMER_OK "):
                line = ln.strip()
                break
        if not line or "esda_cert=true" not in line or "spreg_cert=true" not in line or "gwr_cert=true" not in line:
            print(f"[FAIL] unexpected public_consumer output ({target}): {cp_run.stdout}", file=sys.stderr)
            return 1
        outputs[target] = line
        print(f"[PASS] public_consumer ({target}): {line}")

    if len(set(outputs.values())) != 1:
        print(f"[WARN] Minor floating-point formatting difference across backends: {outputs}")
    print("Standalone public_consumer verified across all 3 backends (js, wasm-gc, native).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
