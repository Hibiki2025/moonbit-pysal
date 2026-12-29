#!/usr/bin/env python3
"""Enforce minimum MoonBit compiler floor: moonc >= 1.0.0-rc1."""

from __future__ import annotations

import re
import subprocess
import sys


def parse_semver_prerelease(ver: str) -> tuple[int, int, int, int, int]:
    # Examples: 1.0.0-rc3+59b6157b9, 1.0.0-rc1, 1.0.0, 1.2.0
    m = re.search(r"(\d+)\.(\d+)\.(\d+)(?:-rc(\d+))?", ver)
    if not m:
        raise ValueError(f"Could not parse moonc version from: {ver!r}")
    major, minor, patch = int(m.group(1)), int(m.group(2)), int(m.group(3))
    if m.group(4) is not None:
        # Pre-release rcN sorts below final release (is_final=0)
        return (major, minor, patch, 0, int(m.group(4)))
    return (major, minor, patch, 1, 0)


def main() -> int:
    cp = subprocess.run(
        ["moon", "version", "--all"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        print(f"ERROR: `moon version --all` failed:\n{cp.stderr}", file=sys.stderr)
        return 1
    moonc_line = ""
    for line in cp.stdout.splitlines():
        if line.strip().startswith("moonc "):
            moonc_line = line.strip()
            break
    if not moonc_line:
        print(f"ERROR: could not locate moonc line in:\n{cp.stdout}", file=sys.stderr)
        return 1
    actual = parse_semver_prerelease(moonc_line)
    floor = parse_semver_prerelease("1.0.0-rc1")
    if actual < floor:
        print(
            f"FAIL: {moonc_line} is below required floor moonc >= 1.0.0-rc1",
            file=sys.stderr,
        )
        return 1
    print(f"PASS: {moonc_line} satisfies floor >= 1.0.0-rc1")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
