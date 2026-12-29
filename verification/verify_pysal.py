#!/usr/bin/env python3
"""Optional live differential verifier against upstream PySAL (libpysal, esda, spreg).

Runs in CI when PySAL packages are installed; exits cleanly with a skip notice when
PySAL is absent locally. Strictly isolated offline in verification/ (never imported
into or packaged with Hibiki2025/pysal).
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
EX = REPO / "examples"


def load_csv_arrays(path: Path) -> tuple[list[tuple[float, float]], dict[str, list[float]]]:
    unit = "m"
    headers: list[str] = []
    rows: list[list[str]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            body = line[1:].strip()
            if ":" in body:
                k, v = body.split(":", 1)
                if k.strip().lower() == "coord_unit":
                    unit = v.strip().lower()
            continue
        if not headers:
            headers = [h.strip() for h in next(csv.reader([line]))]
        else:
            rows.append([c.strip() for c in next(csv.reader([line]))])
    scale = {"m": 1.0, "km": 1000.0, "ft": 0.3048}[unit]
    ix, iy = headers.index("x"), headers.index("y")
    pts = [(float(r[ix]) * scale, float(r[iy]) * scale) for r in rows]
    cols: dict[str, list[float]] = {}
    for c_idx, name in enumerate(headers):
        if name not in ("id", "x", "y"):
            cols[name] = [float(r[c_idx]) for r in rows]
    return pts, cols


def main() -> int:
    try:
        import numpy as np
        import libpysal
        import esda
        import spreg
    except ImportError as exc:
        print(f"[SKIP] Upstream PySAL packages not installed locally ({exc}); skipping live PySAL differential check.")
        return 0

    art = REPO / "_build" / "wasm-gc" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.wasm"
    cp = subprocess.run(["moonrun", str(art)], cwd=str(REPO), capture_output=True, text=True, check=True)
    mb = json.loads(cp.stdout)["columbus_49"]

    pts, cols = load_csv_arrays(EX / "columbus_49.csv")
    y = np.array(cols["crime"], dtype=float)
    X = np.column_stack([cols["income"], cols["housing"]])

    w = libpysal.weights.KNN.from_array(np.array(pts), k=4)
    w.transform = "r"

    mi = esda.Moran(y, w, permutations=0)
    gc = esda.Geary(y, w, permutations=0)
    ols = spreg.OLS(y[:, None], X, w=w, spat_diag=True, moran=True)
    sar = spreg.ML_Lag(y[:, None], X, w=w, method="full")
    sem = spreg.ML_Error(y[:, None], X, w=w, method="full")

    diffs = {
        "Moran.I": abs(mb["moran"]["I"] - float(mi.I)),
        "Moran.VI_norm": abs(mb["moran"]["VI_norm"] - float(mi.VI_norm)),
        "Moran.VI_rand": abs(mb["moran"]["VI_rand"] - float(mi.VI_rand)),
        "Geary.C": abs(mb["geary"]["C"] - float(gc.C)),
        "Geary.VC_norm": abs(mb["geary"]["VC_norm"] - float(gc.VC_norm)),
        "OLS.LM_error": abs(mb["lm"]["lm_error"] - float(ols.lm_error[0])),
        "OLS.LM_lag": abs(mb["lm"]["lm_lag"] - float(ols.lm_lag[0])),
        "OLS.RLM_error": abs(mb["lm"]["rlm_error"] - float(ols.rlm_error[0])),
        "OLS.RLM_lag": abs(mb["lm"]["rlm_lag"] - float(ols.rlm_lag[0])),
        "ML_Lag.rho": abs(mb["sar"]["rho"] - float(sar.rho)),
        "ML_Lag.logll": abs(mb["sar"]["log_lik"] - float(sar.logll)),
        "ML_Error.lam": abs(mb["sem"]["lambda"] - float(sem.lam)),
        "ML_Error.logll": abs(mb["sem"]["log_lik"] - float(sem.logll)),
    }
    for k, err in diffs.items():
        tol = 1e-6 if k.startswith("ML_") else 1e-10
        assert err <= tol, f"PySAL mismatch on {k}: err={err:.3e} > tol={tol:.1e}"
        print(f"[PASS] PySAL {k:16s} | abs_err = {err:.3e}")

    print("All live upstream PySAL (libpysal + esda + spreg) differential checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
