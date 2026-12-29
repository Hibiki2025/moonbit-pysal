#!/usr/bin/env python3
"""Verify integrity, OSI LICENSE SHA-256, required artifacts, and leak isolation of a moon package ZIP."""

from __future__ import annotations

import hashlib
import sys
import zipfile
from pathlib import Path

APACHE2_SHA256_LF = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
APACHE2_LEN_LF = 11358

REQUIRED_FILES = [
    "LICENSE",
    "NOTICE",
    "SOURCES.md",
    "VALIDATION.md",
    "PROPOSAL.md",
    "README.md",
    "README.mbt.md",
    "tools/bench_perf.py",
    "moon.mod",
    "moon.pkg",
    "pkg.generated.mbti",
]

FORBIDDEN_PREFIXES = (
    ".git/",
    ".github/",
    "_build/",
    "target/",
    ".mooncakes/",
    "verification/",
    "examples/public_consumer/",
    "node_modules/",
)


def verify_zip(zip_path: Path) -> list[str]:
    issues: list[str] = []
    if not zip_path.is_file():
        return [f"archive not found: {zip_path}"]
    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            infos = zf.infolist()
            seen: set[str] = set()
            norm_map: dict[str, zipfile.ZipInfo] = {}
            for info in infos:
                raw_name = info.filename
                if "\\" in raw_name:
                    # Normalize Windows separators while rejecting traversal / absolute paths
                    norm = raw_name.replace("\\", "/")
                else:
                    norm = raw_name
                if norm.startswith("/") or norm.startswith("../") or "/../" in norm or norm == "..":
                    issues.append(f"non-canonical / traversal archive entry: {raw_name!r}")
                    continue
                if norm in seen:
                    issues.append(f"duplicate archive entry: {norm!r}")
                    continue
                seen.add(norm)
                norm_map[norm] = info
                for pref in FORBIDDEN_PREFIXES:
                    if norm.startswith(pref):
                        issues.append(f"forbidden leaked path in package archive: {norm!r}")

            for req in REQUIRED_FILES:
                if req not in norm_map:
                    issues.append(f"missing required artifact in archive: {req!r}")

            if "LICENSE" in norm_map:
                lic_bytes = zf.read(norm_map["LICENSE"])
                lf_bytes = lic_bytes.replace(b"\r\n", b"\n")
                sha = hashlib.sha256(lf_bytes).hexdigest()
                if sha != APACHE2_SHA256_LF or len(lf_bytes) != APACHE2_LEN_LF:
                    issues.append(
                        f"LICENSE is not verbatim OSI Apache-2.0 (got {len(lf_bytes)} B, sha256={sha})"
                    )
    except zipfile.BadZipFile as exc:
        issues.append(f"corrupt zip archive: {exc}")
    return issues


def main() -> int:
    if len(sys.argv) != 2:
        print("Usage: python tools/verify-package.py <package.zip>", file=sys.stderr)
        return 2
    zip_path = Path(sys.argv[1])
    issues = verify_zip(zip_path)
    if issues:
        for item in issues:
            print(f"[FAIL] {item}", file=sys.stderr)
        return 1
    print(f"[PASS] Package archive verified cleanly: {zip_path.name} ({len(REQUIRED_FILES)} required artifacts + verbatim Apache-2.0 SHA-256)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
