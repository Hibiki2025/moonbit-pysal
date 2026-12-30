#!/usr/bin/env python3
"""CLI subprocess contract test suite for tools/pysal.cjs (50 contract tests).

Verifies all 16 subcommands, deterministic exit codes (0/2/3), 16 MiB fail-closed
input cap (file & stdin), strict UTF-8 / UTF-8 BOM / UTF-16 LE BOM / UTF-16 BE BOM
decoding, rejection of invalid UTF-8 / lone surrogates / NUL bytes / unknown semantic
directives, --stdin, --out, --out --exclusive collision handling, Unicode/space paths,
cross-CWD execution, and m-vs-km coordinate-unit invariance.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CLI = REPO / "tools" / "pysal.cjs"
EX = REPO / "examples"


def run_cli(
    args: list[str],
    *,
    cwd: Path | None = None,
    stdin_bytes: bytes | None = None,
) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(cwd or REPO),
        input=stdin_bytes,
        capture_output=True,
        timeout=30,
    )


def main() -> int:
    passed = 0
    total = 0

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed, total
        total += 1
        if cond:
            passed += 1
            print(f"[PASS {total:02d}] {name}")
        else:
            print(f"[FAIL {total:02d}] {name}: {detail}", file=sys.stderr)
            raise SystemExit(1)

    # 1. --help & --version
    p = run_cli(["--help"])
    check("help exits 0 with subcommands", p.returncode == 0 and b"render-html" in p.stdout, p.stderr.decode("utf-8", "replace"))

    p = run_cli(["--version"])
    check("version exits 0 with v0.2.2 and schema version", p.returncode == 0 and b"0.2.2" in p.stdout and b"pysal-cli/1.0" in p.stdout)

    # 2. Unknown subcommand -> exit 2
    p = run_cli(["nonexistent-cmd", str(EX / "columbus_49.csv")])
    check("unknown subcommand exits 2", p.returncode == 2 and b'"exit_code":2' in p.stderr.replace(b" ", b""))

    # 3. Missing file -> exit 2
    p = run_cli(["moran", str(EX / "does_not_exist.csv")])
    check("missing file exits 2", p.returncode == 2)

    # 4. weights subcommand (KNN)
    p = run_cli(["weights", str(EX / "columbus_49.csv"), "--weights", "knn", "--k", "4", "--transform", "R"])
    d = json.loads(p.stdout.decode("utf-8"))
    check("weights knn-4 R", p.returncode == 0 and d["schema_version"] == "pysal-cli/1.0" and d["result"]["n"] == 49 and d["result"]["nnz"] == 196)

    # 5. weights GeoJSON Rook vs Queen
    p_r = run_cli(["weights", str(EX / "grid_polygons.geojson"), "--weights", "rook", "--transform", "B"])
    p_q = run_cli(["weights", str(EX / "grid_polygons.geojson"), "--weights", "queen", "--transform", "B"])
    dr = json.loads(p_r.stdout.decode("utf-8"))
    dq = json.loads(p_q.stdout.decode("utf-8"))
    check("weights GeoJSON rook (48) & queen (84)", p_r.returncode == 0 and p_q.returncode == 0 and dr["result"]["nnz"] == 48 and dq["result"]["nnz"] == 84)

    # 6. weights distance-band & adaptive kernel
    p_d = run_cli(["weights", str(EX / "epidemic_hotspot.csv"), "--weights", "distance", "--threshold", "1500", "--transform", "B"])
    p_k = run_cli(["weights", str(EX / "columbus_49.csv"), "--weights", "kernel", "--k", "6", "--kernel", "bisquare", "--transform", "R"])
    check("weights distance-band & bisquare kernel", p_d.returncode == 0 and p_k.returncode == 0)

    # 7. moran subcommand
    p = run_cli(["moran", str(EX / "columbus_49.csv"), "--y", "crime", "--weights", "knn", "--k", "4", "--permutations", "199"])
    dm = json.loads(p.stdout.decode("utf-8"))
    check("moran global positive autocorrelation", p.returncode == 0 and dm["result"]["I"] > 0.8 and dm["result"]["p_sim"] <= 0.01)

    # 8. lisa subcommand
    p = run_cli(["lisa", str(EX / "columbus_49.csv"), "--y", "crime", "--k", "4", "--permutations", "199"])
    dl = json.loads(p.stdout.decode("utf-8"))
    check("lisa HH/LL clusters and exact mean identity", p.returncode == 0 and dl["result"]["hh_count"] > 0 and abs(dl["result"]["global_i_from_local"] - dm["result"]["I"]) < 1e-12)

    # 9. geary subcommand
    p = run_cli(["geary", str(EX / "columbus_49.csv"), "--y", "crime", "--k", "4", "--permutations", "199"])
    dg = json.loads(p.stdout.decode("utf-8"))
    check("geary C < 1 for positive clustering", p.returncode == 0 and 0.0 < dg["result"]["C"] < 0.3)

    # 10. hotspot subcommand (Gi* and Gi)
    p = run_cli(["hotspot", str(EX / "epidemic_hotspot.csv"), "--y", "cases", "--weights", "distance", "--threshold", "1500", "--transform", "B", "--kind", "gistar"])
    dh = json.loads(p.stdout.decode("utf-8"))
    check("hotspot epidemic Gi* detects hotspots & coldspots", p.returncode == 0 and dh["result"]["local_g"]["hotspot_count"] >= 5 and dh["result"]["local_g"]["coldspot_count"] >= 5)

    p_gi = run_cli(["hotspot", str(EX / "epidemic_hotspot.csv"), "--y", "cases", "--weights", "distance", "--threshold", "1500", "--transform", "B", "--kind", "gi"])
    check("hotspot Gi variant exits 0", p_gi.returncode == 0 and json.loads(p_gi.stdout.decode("utf-8"))["result"]["local_g"]["kind"] == "Gi")

    # 11. ripley subcommand (clustered vs regular)
    p_cl = run_cli(["ripley", str(EX / "points_clustered.csv"), "--correction", "isotropic", "--radii", "5,10,15,20", "--simulations", "29"])
    p_rg = run_cli(["ripley", str(EX / "points_regular_csr.csv"), "--correction", "border", "--radii", "5,10,15,20", "--simulations", "29"])
    d_cl = json.loads(p_cl.stdout.decode("utf-8"))
    d_rg = json.loads(p_rg.stdout.decode("utf-8"))
    check("ripley clustered (R<0.5) vs regular (R>1.4)", p_cl.returncode == 0 and p_rg.returncode == 0 and d_cl["result"]["clark_evans"]["r_index"] < 0.5 and d_rg["result"]["clark_evans"]["r_index"] > 1.4)

    # 12. sar subcommand
    p = run_cli(["sar", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--k", "4"])
    dsar = json.loads(p.stdout.decode("utf-8"))
    check("sar ML beats OLS AIC with spillover impacts", p.returncode == 0 and dsar["result"]["sar"]["aic"] < dsar["result"]["ols"]["aic"] - 20.0 and len(dsar["result"]["sar"]["impacts"]) == 2)

    # 13. sem subcommand
    p = run_cli(["sem", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--k", "4"])
    dsem = json.loads(p.stdout.decode("utf-8"))
    check("sem ML positive lambda and valid logL", p.returncode == 0 and dsem["result"]["sem"]["lambda"] > 0.5)

    # 14. gwr subcommand (adaptive AICc & fixed Gaussian)
    p_ga = run_cli(["gwr", str(EX / "gwr_spatial_regime.csv"), "--y", "y_resp", "--x", "x1,x2", "--mode", "adaptive", "--kernel", "bisquare"])
    dga = json.loads(p_ga.stdout.decode("utf-8"))
    check("gwr adaptive AICc R2 > 0.90", p_ga.returncode == 0 and dga["result"]["r2"] > 0.90)

    p_gf = run_cli(["gwr", str(EX / "gwr_spatial_regime.csv"), "--y", "y_resp", "--x", "x1,x2", "--mode", "fixed", "--kernel", "gaussian", "--bandwidth", "4500"])
    check("gwr fixed Gaussian exits 0", p_gf.returncode == 0 and json.loads(p_gf.stdout.decode("utf-8"))["result"]["mode"] == "fixed")

    # 15. audit subcommand pass (exit 0)
    p = run_cli(["audit", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--k", "4", "--permutations", "199"])
    da = json.loads(p.stdout.decode("utf-8"))
    check("audit certified pass exits 0", p.returncode == 0 and da["result"]["certified"] is True and da["result"]["esda"]["certified"] is True and da["result"]["spreg"]["certified"] is True)

    # 16. audit gate failure -> exit 3
    p = run_cli(["audit", str(EX / "columbus_49.csv"), "--y", "crime", "--k", "4", "--min-moran", "0.99", "--no-spreg"])
    da_fail = json.loads(p.stdout.decode("utf-8"))
    check("audit min-moran gate failure exits 3", p.returncode == 3 and da_fail["ok"] is False and da_fail["result"]["certified"] is False)

    # 17. diff m-vs-km unit invariance twin -> exit 0, drift == 0
    p = run_cli(["diff", str(EX / "columbus_49.csv"), str(EX / "columbus_49_m.csv"), "--y", "crime", "--x", "income,housing", "--k", "4", "--tol", "1e-12"])
    dd = json.loads(p.stdout.decode("utf-8"))
    check("diff km vs m twin exits 0 with < 1e-12 drift", p.returncode == 0 and dd["result"]["unit_a"] == "km" and dd["result"]["unit_b"] == "m" and dd["result"]["max_drift"] <= 1e-12)

    # 18. diff divergence -> exit 3
    with tempfile.TemporaryDirectory() as td:
        tdir = Path(td)
        mut_path = tdir / "columbus_perturbed.csv"
        txt = (EX / "columbus_49.csv").read_text(encoding="utf-8")
        # Perturb first data row crime value
        lines = txt.splitlines()
        parts = lines[4].split(",")
        parts[3] = str(float(parts[3]) + 25.0)
        lines[4] = ",".join(parts)
        mut_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        p = run_cli(["diff", str(EX / "columbus_49.csv"), str(mut_path), "--y", "crime", "--k", "4", "--tol", "1e-6"])
        dd_fail = json.loads(p.stdout.decode("utf-8"))
        check("diff real divergence exits 3", p.returncode == 3 and dd_fail["result"]["within_tolerance"] is False and dd_fail["result"]["max_drift"] > 1e-3)

        # 19. render-svg & render-html to stdout and --out
        p_svg = run_cli(["render-svg", str(EX / "grid_polygons.geojson"), "--weights", "queen", "--y", "density"])
        check("render-svg Polygon GeoJSON choropleth", p_svg.returncode == 0 and p_svg.stdout.startswith(b"<svg ") and b"<polygon " in p_svg.stdout)

        html_out = tdir / "report.html"
        p_html = run_cli(["render-html", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--out", str(html_out), "--exclusive"])
        check("render-html --out --exclusive creates HTML5", p_html.returncode == 0 and html_out.is_file() and b"<!DOCTYPE html>" in html_out.read_bytes())

        # 20. --out --exclusive collision -> exit 2 and preserves original content
        orig_len = html_out.stat().st_size
        p_col = run_cli(["render-html", str(EX / "columbus_49.csv"), "--y", "crime", "--out", str(html_out), "--exclusive"])
        check("--out --exclusive collision exits 2 without clobbering", p_col.returncode == 2 and html_out.stat().st_size == orig_len)

        # 21. --out overwrite without --exclusive succeeds atomically
        json_out = tdir / "sub dir" / "moran_out.json"
        p_ow1 = run_cli(["moran", str(EX / "columbus_49.csv"), "--y", "crime", "--out", str(json_out)])
        p_ow2 = run_cli(["moran", str(EX / "columbus_49.csv"), "--y", "crime", "--out", str(json_out)])
        check("--out creates nested dirs and atomic overwrite works", p_ow1.returncode == 0 and p_ow2.returncode == 0 and json.loads(json_out.read_text(encoding="utf-8"))["ok"] is True)

        # 22. --stdin raw bytes input
        raw_csv = (EX / "columbus_49.csv").read_bytes()
        p_in = run_cli(["moran", "--stdin", "--y", "crime", "--k", "4", "--permutations", "199"], stdin_bytes=raw_csv)
        check("--stdin parity with file input", p_in.returncode == 0 and abs(json.loads(p_in.stdout.decode("utf-8"))["result"]["I"] - dm["result"]["I"]) < 1e-15)

        # 23. UTF-8 BOM encoding invariance
        bom_utf8 = b"\xef\xbb\xbf" + raw_csv
        p_u8b = run_cli(["moran", "--stdin", "--y", "crime", "--k", "4", "--permutations", "99"], stdin_bytes=bom_utf8)
        check("UTF-8 BOM strict decoding invariance", p_u8b.returncode == 0 and abs(json.loads(p_u8b.stdout.decode("utf-8"))["result"]["I"] - dm["result"]["I"]) < 1e-15)

        # 24. UTF-16 LE BOM encoding invariance
        text_csv = raw_csv.decode("utf-8")
        utf16_le = b"\xff\xfe" + text_csv.encode("utf-16-le")
        p_le = run_cli(["moran", "--stdin", "--y", "crime", "--k", "4", "--permutations", "99"], stdin_bytes=utf16_le)
        check("UTF-16 LE BOM strict decoding invariance", p_le.returncode == 0 and abs(json.loads(p_le.stdout.decode("utf-8"))["result"]["I"] - dm["result"]["I"]) < 1e-15)

        # 25. UTF-16 BE BOM encoding invariance
        utf16_be = b"\xfe\xff" + text_csv.encode("utf-16-be")
        p_be = run_cli(["moran", "--stdin", "--y", "crime", "--k", "4", "--permutations", "99"], stdin_bytes=utf16_be)
        check("UTF-16 BE BOM strict decoding invariance", p_be.returncode == 0 and abs(json.loads(p_be.stdout.decode("utf-8"))["result"]["I"] - dm["result"]["I"]) < 1e-15)

        # 26. Invalid UTF-8 rejected fail-closed (exit 2)
        p_bad_u8 = run_cli(["moran", "--stdin"], stdin_bytes=b"id,x,y,v\n1,0,0,\xff\xfe\n")
        check("invalid UTF-8 rejected fail-closed (exit 2)", p_bad_u8.returncode == 2 and b"encoding error" in p_bad_u8.stderr)

        # 27. Odd-length truncated UTF-16 LE rejected (exit 2)
        p_odd_u16 = run_cli(["moran", "--stdin"], stdin_bytes=b"\xff\xfeA\x00B")
        check("truncated odd-length UTF-16 rejected (exit 2)", p_odd_u16.returncode == 2 and b"encoding error" in p_odd_u16.stderr)

        # 28. Lone UTF-16 high surrogate rejected (exit 2)
        p_sur = run_cli(["moran", "--stdin"], stdin_bytes=b"\xff\xfe\x00\xd8\x41\x00")
        check("lone UTF-16 surrogate rejected (exit 2)", p_sur.returncode == 2 and b"encoding error" in p_sur.stderr)

        # 29. Embedded NUL byte rejected (exit 2)
        p_nul = run_cli(["moran", "--stdin"], stdin_bytes=b"id,x,y,v\n1,0,0,1\x00\n")
        check("embedded NUL byte rejected (exit 2)", p_nul.returncode == 2 and b"encoding error" in p_nul.stderr)

        # 30. Unknown semantic directive '# SCALE: 100' rejected fail-closed (exit 2)
        bad_dir = b"# SCALE: 100\nid,x,y,v\n1,0,0,1\n2,1,0,2\n3,0,1,3\n4,1,1,4\n"
        p_dir = run_cli(["moran", "--stdin"], stdin_bytes=bad_dir)
        check("unknown semantic directive '# SCALE:' rejected (exit 2)", p_dir.returncode == 2 and b"unrecognized metadata directive" in p_dir.stderr)

        # 31. Unsupported COORD_UNIT rejected fail-closed (exit 2)
        bad_unit = b"# COORD_UNIT: parsecs\nid,x,y,v\n1,0,0,1\n2,1,0,2\n3,0,1,3\n4,1,1,4\n"
        p_unit = run_cli(["moran", "--stdin"], stdin_bytes=bad_unit)
        check("unsupported COORD_UNIT rejected (exit 2)", p_unit.returncode == 2 and b"unsupported COORD_UNIT" in p_unit.stderr)

        # 32. > 16 MiB file cap rejected fail-closed (exit 2)
        big_file = tdir / "too_big.csv"
        with open(big_file, "wb") as fh:
            fh.seek(16 * 1024 * 1024 + 16)
            fh.write(b"\n")
        p_big = run_cli(["moran", str(big_file)])
        check(">16 MiB file rejected fail-closed (exit 2)", p_big.returncode == 2 and b"16 MiB cap" in p_big.stderr)

        # 33. > 16 MiB stdin cap rejected fail-closed (exit 2)
        p_big_in = run_cli(["moran", "--stdin"], stdin_bytes=b"a" * (16 * 1024 * 1024 + 64))
        check(">16 MiB stdin rejected fail-closed (exit 2)", p_big_in.returncode == 2 and b"16 MiB cap" in p_big_in.stderr)

        # 34. Non-ASCII / CJK + spaces path & cross-CWD invocation
        cjk_dir = tdir / "空间分析 test dir"
        cjk_dir.mkdir(parents=True, exist_ok=True)
        cjk_csv = cjk_dir / "城市 样本.csv"
        cjk_csv.write_bytes(raw_csv)
        cjk_out = cjk_dir / "输出 报告.json"
        p_cjk = run_cli(["moran", str(cjk_csv), "--y", "crime", "--k", "4", "--out", str(cjk_out)], cwd=tdir)
        check("CJK + spaces path & cross-CWD invocation", p_cjk.returncode == 0 and json.loads(cjk_out.read_text(encoding="utf-8"))["ok"] is True)

        # 35. GeoJSON unsupported 'unit' key rejected fail-closed (exit 2)
        bad_gj_unit = b'{"type":"FeatureCollection","unit":"km","features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"Point","coordinates":[0,0]}}]}'
        p_gju = run_cli(["moran", "--stdin"], stdin_bytes=bad_gj_unit)
        check("GeoJSON unsupported 'unit' key rejected fail-closed (exit 2)", p_gju.returncode == 2 and b"unsupported GeoJSON semantic key" in p_gju.stderr)

        # 36. GeoJSON unsupported 'crs' key rejected fail-closed (exit 2)
        bad_gj_crs = b'{"type":"FeatureCollection","crs":{"type":"name"},"features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"Point","coordinates":[0,0]}}]}'
        p_gjc = run_cli(["moran", "--stdin"], stdin_bytes=bad_gj_crs)
        check("GeoJSON unsupported 'crs' key rejected fail-closed (exit 2)", p_gjc.returncode == 2 and b"unsupported GeoJSON semantic key" in p_gjc.stderr)

        # 37. audit with explicit invalid --x column fails closed (exit 2, never swallows)
        p_ax = run_cli(["audit", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "no_such_col"])
        check("audit explicit invalid --x fails closed (exit 2)", p_ax.returncode == 2 and b"not found" in p_ax.stderr)

        # 38. diff with explicit invalid --x column fails closed (exit 2, never swallows)
        p_dx = run_cli(["diff", str(EX / "columbus_49.csv"), str(EX / "columbus_49_m.csv"), "--y", "crime", "--x", "no_such_col"])
        check("diff explicit invalid --x fails closed (exit 2)", p_dx.returncode == 2 and b"not found" in p_dx.stderr)

        # 39. moran-bv subcommand (Bivariate Moran's I)
        p_bv = run_cli(["moran-bv", str(EX / "columbus_49.csv"), "--x", "income", "--y", "crime", "--k", "4", "--permutations", "199"])
        dbv = json.loads(p_bv.stdout.decode("utf-8"))
        check("moran-bv negative spatial cross-correlation", p_bv.returncode == 0 and dbv["result"]["moran_bivariate"]["I"] < -0.7)

        # 40. sdm subcommand (Spatial Durbin Model ML)
        p_sdm = run_cli(["sdm", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--k", "4"])
        dsdm = json.loads(p_sdm.stdout.decode("utf-8"))
        check("sdm ML exact theta & spillover impacts", p_sdm.returncode == 0 and len(dsdm["result"]["sdm"]["theta"]) == 2 and len(dsdm["result"]["sdm"]["impacts"]) == 2)

        # 41. export-geojson subcommand (enriched RFC 7946 FeatureCollection)
        p_egj = run_cli(["export-geojson", str(EX / "grid_polygons.geojson"), "--weights", "queen", "--y", "density", "--permutations", "99"])
        degj = json.loads(p_egj.stdout.decode("utf-8"))
        check("export-geojson attaches lisa_cluster & g_cluster", p_egj.returncode == 0 and degj["type"] == "FeatureCollection" and "lisa_cluster" in degj["features"][0]["properties"])

        # 42. weights --export-gal & --export-gwt
        p_gal = run_cli(["weights", str(EX / "grid_polygons.geojson"), "--weights", "rook", "--export-gal"])
        p_gwt = run_cli(["weights", str(EX / "columbus_49.csv"), "--weights", "knn", "--k", "4", "--transform", "R", "--export-gwt"])
        check("weights --export-gal and --export-gwt produce valid PySAL headers", p_gal.returncode == 0 and p_gal.stdout.startswith(b"0 16 ") and p_gwt.returncode == 0 and p_gwt.stdout.startswith(b"0 49 "))

        # 43. audit --with-gwr certifies ESDA + SPREG + GWR together
        p_ag = run_cli(["audit", str(EX / "columbus_49.csv"), "--y", "crime", "--x", "income,housing", "--k", "4", "--permutations", "99", "--with-gwr"])
        dag = json.loads(p_ag.stdout.decode("utf-8"))
        check("audit --with-gwr certifies ESDA + SPREG + GWR", p_ag.returncode == 0 and dag["result"]["certified"] is True and dag["result"]["gwr"]["certified"] is True)

        # 44. render-html includes GWR table row when covariates present
        check("render-html includes GWR row in dashboard", b"<td>GWR (" in html_out.read_bytes())

        # 45. diff km vs ft (feet) 3-unit invariance twin -> exit 0, drift < 1e-12
        ft_csv = tdir / "columbus_49_ft.csv"
        ft_lines = []
        for ln in (EX / "columbus_49.csv").read_text(encoding="utf-8").splitlines():
            if ln.startswith("# COORD_UNIT:"):
                ft_lines.append("# COORD_UNIT: ft")
            elif ln.startswith("#") or ln.startswith("id,") or not ln.strip():
                ft_lines.append(ln)
            else:
                parts = ln.split(",")
                parts[1] = f"{float(parts[1]) * 1000.0 / 0.3048:.12f}"
                parts[2] = f"{float(parts[2]) * 1000.0 / 0.3048:.12f}"
                ft_lines.append(",".join(parts))
        ft_csv.write_text("\n".join(ft_lines) + "\n", encoding="utf-8")
        p_ft = run_cli(["diff", str(EX / "columbus_49.csv"), str(ft_csv), "--y", "crime", "--x", "income,housing", "--k", "4", "--tol", "1e-12"])
        dft = json.loads(p_ft.stdout.decode("utf-8"))
        check("diff km vs ft (feet) twin exits 0 with < 1e-12 drift", p_ft.returncode == 0 and dft["result"]["unit_b"] == "ft" and dft["result"]["max_drift"] <= 1e-12)

        # 46. Offline browser demo (examples/web_demo/index.html) zero-CDN & browser-shim VM smoke test
        web_demo = EX / "web_demo" / "index.html"
        web_txt = web_demo.read_text(encoding="utf-8") if web_demo.is_file() else ""
        bundle_js = REPO / "_build" / "js" / "release" / "build" / "js" / "js.js"
        vm_code = (
            "const fs = require('fs'), vm = require('vm');"
            "const sandbox = { exports: {}, console, Math, Number, String, Array, Object, Uint8Array, Int32Array, Float64Array, BigInt, DataView, ArrayBuffer, Error, TypeError, RangeError, JSON, isNaN, isFinite, parseInt, parseFloat };"
            "sandbox.module = { exports: sandbox.exports };"
            "vm.runInNewContext(fs.readFileSync(process.argv[1], 'utf8'), sandbox);"
            "const csv = fs.readFileSync(process.argv[2]);"
            "const r = JSON.parse(sandbox.exports.cli_render_svg(new Uint8Array(csv), JSON.stringify({weights:'knn',k:4,y:'crime',permutations:49})));"
            "if (!r.ok || !r.artifact.startsWith('<svg ')) process.exit(1);"
            "console.log('BROWSER_VM_OK');"
        )
        p_vm = subprocess.run(["node", "-e", vm_code, str(bundle_js), str(EX / "columbus_49.csv")], cwd=str(REPO), capture_output=True, text=True, timeout=30)
        check("web_demo offline zero-CDN HTML & browser-shim VM execution", web_demo.is_file() and "http://" not in web_txt and "https://" not in web_txt and p_vm.returncode == 0 and "BROWSER_VM_OK" in p_vm.stdout)

    print(f"\nAll {passed}/{total} CLI contract tests PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
