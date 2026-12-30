#!/usr/bin/env python3
"""Build real `moon package` ZIP, verify it, and prove 11/11 adversarial ZIP mutants are rejected."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO = SCRIPT_DIR.parent

spec = importlib.util.spec_from_file_location("verify_package", SCRIPT_DIR / "verify-package.py")
assert spec is not None and spec.loader is not None
vp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vp)


def clone_zip_with_mutation(
    src_zip: Path,
    dst_zip: Path,
    *,
    drop: set[str] | None = None,
    replace: dict[str, bytes] | None = None,
    extra: list[tuple[str, bytes]] | None = None,
) -> None:
    drop_set = drop or set()
    rep_map = replace or {}
    with zipfile.ZipFile(src_zip, "r") as zin, zipfile.ZipFile(dst_zip, "w", zipfile.ZIP_DEFLATED) as zout:
        for info in zin.infolist():
            norm = info.filename.replace("\\", "/")
            if norm in drop_set:
                continue
            data = rep_map.get(norm, zin.read(info))
            zout.writestr(info.filename, data)
        if extra:
            for name, payload in extra:
                zout.writestr(name, payload)


def main() -> int:
    cp = subprocess.run(
        ["moon", "package", "--list"],
        cwd=str(REPO),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        print(f"[FAIL] `moon package --list` failed:\n{cp.stdout}\n{cp.stderr}", file=sys.stderr)
        return 1

    zips = sorted((REPO / "_build" / "publish").glob("*.zip"))
    if not zips:
        print("[FAIL] No .zip artifact produced under _build/publish/", file=sys.stderr)
        return 1
    real_zip = zips[-1]
    real_issues = vp.verify_zip(real_zip)
    if real_issues:
        print(f"[FAIL] Real package archive {real_zip.name} failed verification:", file=sys.stderr)
        for iss in real_issues:
            print(f"  - {iss}", file=sys.stderr)
        return 1
    print(f"[PASS] Real package verified: {real_zip.name} ({real_zip.stat().st_size:,} B)")

    mutants: list[tuple[str, dict[str, object]]] = [
        ("M1_missing_LICENSE", {"drop": {"LICENSE"}}),
        ("M2_altered_LICENSE_byte", {"replace": {"LICENSE": b"Apache License 2.0 (paraphrased)\n"}}),
        ("M3_missing_NOTICE", {"drop": {"NOTICE"}}),
        ("M4_missing_SOURCES_md", {"drop": {"SOURCES.md"}}),
        ("M5_missing_VALIDATION_md", {"drop": {"VALIDATION.md"}}),
        ("M6_missing_bench_perf", {"drop": {"tools/bench_perf.py"}}),
        ("M7_leaked_verification_oracle", {"extra": [("verification/verify_oracle.py", b"# leaked\n")]}),
        ("M8_leaked_git_metadata", {"extra": [(".git/HEAD", b"ref: refs/heads/main\n")]}),
        ("M9_path_traversal_entry", {"extra": [("../escape.txt", b"evil\n")]}),
        ("M10_truncated_NOTICE_bsd3", {"replace": {"NOTICE": b"Copyright 2026 Hibiki2025\nOriginal License: BSD-3-Clause\n"}}),
        ("M11_unmapped_example_file", {"extra": [("examples/untracked_scrape.csv", b"id,x,y\n1,0,0\n")]}),
    ]

    rejected = 0
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        for label, kwargs in mutants:
            mzip = tdir / f"{label}.zip"
            clone_zip_with_mutation(real_zip, mzip, **kwargs)  # type: ignore[arg-type]
            issues = vp.verify_zip(mzip)
            if not issues:
                print(f"[FAIL] Mutant {label} was NOT rejected!", file=sys.stderr)
                return 1
            rejected += 1
            print(f"[PASS] Rejected mutant {rejected}/{len(mutants)} ({label}): {issues[0]}")

    print(f"\nPackage gate PASSED: real archive clean + {rejected}/{len(mutants)} adversarial ZIP mutants rejected.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
