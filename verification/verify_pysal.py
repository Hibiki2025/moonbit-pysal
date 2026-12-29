#!/usr/bin/env python3
"""Live Tier-B authority differential verifier against official upstream PySAL (libpysal, esda, spreg).

Runs LIVE in GitHub Actions CI with `--require-pysal` (never silently skipped in CI!);
exits cleanly with a skip notice locally only when PySAL is absent and `--require-pysal`
is not set. Strictly isolated offline in verification/ (never imported into or packaged
with Hibiki2025/pysal).
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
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
    require_pysal = "--require-pysal" in sys.argv
    try:
        import numpy as np
        import libpysal
        import esda
        import spreg
    except ImportError as exc:
        if require_pysal:
            print(f"[FAIL] --require-pysal set but upstream PySAL import failed: {exc}", file=sys.stderr)
            return 1
        print(f"[SKIP] Upstream PySAL packages not installed locally ({exc}); skipping live PySAL differential check.")
        return 0

    print(
        f"Live upstream PySAL versions: libpysal={libpysal.__version__}, "
        f"esda={esda.__version__}, spreg={spreg.__version__}"
    )

    art = REPO / "_build" / "wasm-gc" / "release" / "build" / "cmd" / "audit_suite" / "audit_suite.wasm"
    cp = subprocess.run(["moonrun", str(art)], cwd=str(REPO), capture_output=True, text=True, check=True)
    full = json.loads(cp.stdout)
    mb = full["columbus_49"]

    pts, cols = load_csv_arrays(EX / "columbus_49.csv")
    y = np.array(cols["crime"], dtype=float)
    inc = np.array(cols["income"], dtype=float)
    X = np.column_stack([cols["income"], cols["housing"]])
    hc = np.array([1 if v >= 0.5 else 0 for v in cols["high_crime"]], dtype=int)

    # 1. libpysal KNN weights + binary & row-standardized transforms + GAL/GWT I/O interop
    w_b = libpysal.weights.KNN.from_array(np.array(pts), k=4)
    w_b.transform = "b"
    w_r = libpysal.weights.KNN.from_array(np.array(pts), k=4)
    w_r.transform = "r"

    assert mb["gal_roundtrip_nnz"] == w_b.nonzero, f"GAL nnz mismatch: {mb['gal_roundtrip_nnz']} vs {w_b.nonzero}"
    assert abs(mb["gwt_roundtrip_s0"] - float(w_r.s0)) < 1e-12, f"GWT S0 mismatch: {mb['gwt_roundtrip_s0']} vs {w_r.s0}"

    # Verify libpysal.weights.higher_order, w_union, w_intersection on 4x4 grid
    w_rook = libpysal.weights.lat2W(4, 4, rook=True)
    w_queen = libpysal.weights.lat2W(4, 4, rook=False)
    w_r2 = libpysal.weights.higher_order(w_rook, k=2)
    w_un = libpysal.weights.w_union(w_rook, w_queen)
    w_in = libpysal.weights.w_intersection(w_rook, w_queen)
    gp = full["grid_polygons"]
    assert gp["rook_diag"]["nnz"] == w_rook.nonzero
    assert gp["queen_diag"]["nnz"] == w_queen.nonzero
    assert gp["rook_order2_nnz"] == w_r2.nonzero
    assert gp["union_nnz"] == w_un.nonzero
    assert gp["inter_nnz"] == w_in.nonzero

    # Verify GAL round-trip via libpysal.io.open (GalIO uses explicit close())
    with tempfile.TemporaryDirectory() as td:
        gal_path = Path(td) / "rook4x4.gal"
        fh_w = libpysal.io.open(str(gal_path), "w")
        fh_w.write(w_rook)
        fh_w.close()
        fh_r = libpysal.io.open(str(gal_path), "r")
        w_read = fh_r.read()
        fh_r.close()
        assert w_read.nonzero == gp["rook_diag"]["nnz"]

    # 2. esda: Moran, Moran_BV, Moran_Local, Geary, G, G_Local, Join_Counts
    mi = esda.Moran(y, w_r, permutations=0)
    mbv = esda.Moran_BV(inc, y, w_r, permutations=0)
    ml = esda.Moran_Local(y, w_r, permutations=0)
    gc = esda.Geary(y, w_r, permutations=0)
    gg = esda.G(y, w_b, permutations=0)
    gl = esda.G_Local(y, w_b, transform="B", star=True, permutations=0)
    jc = esda.Join_Counts(hc, w_b, permutations=0)

    # 3. spreg: OLS (+ LM/RLM/SARMA), ML_Lag, ML_Error, and SDM (ML_Lag with WX)
    ols = spreg.OLS(y[:, None], X, w=w_r, spat_diag=True, moran=True)
    sar = spreg.ML_Lag(y[:, None], X, w=w_r, method="full")
    sem = spreg.ML_Error(y[:, None], X, w=w_r, method="full")
    W_dense = w_r.full()[0]
    X_sdm = np.column_stack([X, W_dense @ X])
    sdm = spreg.ML_Lag(y[:, None], X_sdm, w=w_r, method="full")

    def sc(v: object) -> float:
        return float(np.asarray(v, dtype=float).ravel()[0])

    # Note: Anselin (1995) / GeoDa / moonbit-pysal uses m2 = sum(z^2) / n so mean(I_i) == I_global;
    # PySAL esda.Moran_Local scales Is by (n - 1) / n (using m2 = sum(z^2) / (n - 1)).
    lisa_esda_rescaled = np.asarray(ml.Is, dtype=float) * (len(y) / (len(y) - 1.0))

    diffs = {
        "Moran.I": (abs(mb["moran"]["I"] - sc(mi.I)), 1e-12),
        "Moran.VI_norm": (abs(mb["moran"]["VI_norm"] - sc(mi.VI_norm)), 1e-12),
        "Moran.VI_rand": (abs(mb["moran"]["VI_rand"] - sc(mi.VI_rand)), 1e-12),
        "Moran_BV.I": (abs(mb["moran_bivariate"]["I"] - sc(mbv.I)), 1e-12),
        "Moran_Local.Is_max": (float(np.max(np.abs(np.array(mb["lisa"]["local_i"]) - lisa_esda_rescaled))), 1e-12),
        "Geary.C": (abs(mb["geary"]["C"] - sc(gc.C)), 1e-12),
        "Geary.VC_norm": (abs(mb["geary"]["VC_norm"] - sc(gc.VC_norm)), 1e-12),
        "Geary.VC_rand": (abs(mb["geary"]["VC_rand"] - sc(gc.VC_rand)), 1e-12),
        "GetisOrd.G": (abs(mb["getis_ord_g"]["G"] - sc(gg.G)), 1e-12),
        "G_Local.Zs_max": (float(np.max(np.abs(np.array(mb["local_g_star"]["z_scores"]) - np.asarray(gl.Zs, dtype=float)))), 1e-11),
        "JoinCounts.bb": (abs(mb["join_counts"]["bb"] - sc(jc.bb)), 1e-12),
        "JoinCounts.bw": (abs(mb["join_counts"]["bw"] - sc(jc.bw)), 1e-12),
        "OLS.LM_error": (abs(mb["lm"]["lm_error"] - sc(ols.lm_error[0])), 1e-10),
        "OLS.LM_lag": (abs(mb["lm"]["lm_lag"] - sc(ols.lm_lag[0])), 1e-10),
        "OLS.RLM_error": (abs(mb["lm"]["rlm_error"] - sc(ols.rlm_error[0])), 1e-10),
        "OLS.RLM_lag": (abs(mb["lm"]["rlm_lag"] - sc(ols.rlm_lag[0])), 1e-10),
        "OLS.SARMA": (abs(mb["lm"]["sarma"] - sc(ols.lm_sarma[0])), 1e-10),
        "ML_Lag.rho": (abs(mb["sar"]["rho"] - sc(sar.rho)), 1e-5),
        "ML_Lag.logll": (abs(mb["sar"]["log_lik"] - sc(sar.logll)), 1e-9),
        "ML_Error.lam": (abs(mb["sem"]["lambda"] - sc(sem.lam)), 1e-5),
        "ML_Error.logll": (abs(mb["sem"]["log_lik"] - sc(sem.logll)), 1e-9),
        "SDM.rho": (abs(mb["sdm"]["rho"] - sc(sdm.rho)), 1e-5),
        "SDM.logll": (abs(mb["sdm"]["log_lik"] - sc(sdm.logll)), 1e-9),
    }
    failures: list[str] = []
    for k, (err, tol) in diffs.items():
        status = "PASS" if err <= tol else "FAIL"
        print(f"[{status}] PySAL {k:19s} | abs_err = {err:.3e} (tol = {tol:.1e})")
        if err > tol:
            failures.append(f"{k}: err={err:.3e} > tol={tol:.1e}")
    if failures:
        raise AssertionError("PySAL differential failures: " + "; ".join(failures))

    print(f"\nAll {len(diffs)} live upstream PySAL (libpysal + esda + spreg) differential checks PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
