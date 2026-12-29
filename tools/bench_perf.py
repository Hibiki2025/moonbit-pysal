#!/usr/bin/env python3
"""5-run median Release benchmark across all 3 MoonBit backends (js, wasm-gc, native).

Benchmarks the full 7-fixture `cmd/audit_suite` workload (Columbus-49 ESDA/SAR/SEM,
km-vs-m unit twin, 4x4 GeoJSON Rook/Queen contiguity, 36-zone epidemic Gi*,
clustered vs regular Ripley K/L + Clark-Evans + 2D KDE, and 49-zone GWR AICc selection).
"""

from __future__ import annotations

import json
import statistics
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent


def find_artifact(target: str) -> list[str]:
    if target == "js":
        p = REPO / "_build" / "js" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.js"
        return ["node", str(p)]
    if target == "wasm-gc":
        p = REPO / "_build" / "wasm-gc" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.wasm"
        return ["moonrun", str(p)]
    if target == "native":
        base = REPO / "_build" / "native" / "release" / "build" / "cmd" / "audit_suite"
        for name in ("audit_suite.exe", "audit_suite"):
            cand = base / name
            if cand.is_file():
                return [str(cand)]
        return [str(base / "audit_suite.exe")]
    raise ValueError(f"Unsupported target: {target}")


def bench_target(target: str, runs: int = 5) -> dict[str, object]:
    cmd = find_artifact(target)
    if not Path(cmd[-1]).is_file():
        cp = subprocess.run(
            ["moon", "build", "--target", target, "--release", "--deny-warn"],
            cwd=str(REPO),
            capture_output=True,
            text=True,
        )
        if cp.returncode != 0:
            raise RuntimeError(f"Release build failed for {target}:\n{cp.stderr}")
        cmd = find_artifact(target)

    # 1 warmup run
    w = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True)
    if w.returncode != 0:
        raise RuntimeError(f"Warmup failed for {target}:\n{w.stderr}")
    payload = json.loads(w.stdout)
    if not payload.get("all_certified"):
        raise RuntimeError(f"Audit suite not certified on {target}")

    times_ms: list[float] = []
    for _ in range(runs):
        t0 = time.perf_counter()
        cp = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True)
        t1 = time.perf_counter()
        if cp.returncode != 0:
            raise RuntimeError(f"Run failed for {target}:\n{cp.stderr}")
        times_ms.append((t1 - t0) * 1000.0)

    return {
        "target": target,
        "runs": runs,
        "median_ms": round(statistics.median(times_ms), 2),
        "min_ms": round(min(times_ms), 2),
        "max_ms": round(max(times_ms), 2),
        "samples_ms": [round(x, 2) for x in times_ms],
        "artifact_bytes": Path(cmd[-1]).stat().st_size,
    }


def main() -> int:
    runs = 5
    results = []
    for target in ("native", "wasm-gc", "js"):
        res = bench_target(target, runs=runs)
        results.append(res)
        print(
            f"[BENCH] {target:8s} | median={res['median_ms']:7.2f} ms "
            f"(min={res['min_ms']:.2f}, max={res['max_ms']:.2f}) | "
            f"artifact={res['artifact_bytes']:,} B"
        )
    if "--json" in sys.argv:
        print(json.dumps({"workload": "cmd/audit_suite (7 fixtures, 999 perms)", "results": results}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
