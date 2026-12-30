# moonbit-pysal (`Hibiki2025/pysal`)

Clean-room, pure MoonBit implementation of the core **PySAL** (`libpysal`, `esda`, `spreg`, `pointpats`, `mgwr`) spatial statistics and spatial econometrics stack — running with **zero third-party runtime dependencies** and **bit-identical numerical parity (`0.000e+00` drift)** across `js`, `wasm-gc`, and `native`.

> **Published on Mooncakes.io**: `Hibiki2025/pysal@0.2.3` is live at <https://mooncakes.io/docs/Hibiki2025/pysal> (`moon add Hibiki2025/pysal@0.2.3`, fresh external install verified) and verified green on GitHub Actions CI ([Run 52773368039](https://github.com/Hibiki2025/moonbit-pysal/actions/runs/52773368039), `moonc >= 1.0.0-rc3`, **3-backend debug + `--release` tests**, **23/23 live upstream `libpysal 4.15.1` / `esda 2.10.0` / `spreg 1.9.2` checks**, **11/11 package compliance mutants**, and **50/50 CLI & offline browser-demo contracts**).

---

## Installation

```bash
moon add Hibiki2025/pysal@0.2.3
```

---

## Feature Matrix

| PySAL Submodule / Layer | MoonBit Module(s) | Implemented Public Capabilities | Verified Oracle Parity |
|---|---|---|---|
| **`libpysal` Weights & I/O** | `weights.mbt`, `weights_io.mbt` | Sparse CSR `SpatialWeights`, Polygon/Grid `Queen` & `Rook`, KNN, Distance-Band ($d^{-\alpha}$), Adaptive Gaussian/Bisquare Kernels, Higher-Order BFS & Union/Intersection, `B/R/V/S` transforms, `.gal`/`.gwt` codecs | `0.000e+00` vs `libpysal` |
| **`esda` Spatial Autocorrelation** | `esda.mbt` | Global Moran's $I$, Bivariate Moran's $I$, Local LISA ($I_i$ + `HH/LL/HL/LH/NS` + $\frac{1}{n}\sum I_i = I$), Geary's $C$, Getis-Ord General $G$ & Local $G_i/G_i^*$, Binary Join Counts (`BB/WW/BW`), SplitMix64 permutations | `4.44e-16` – `1.60e-14` vs `esda` |
| **`pointpats` 2D Point Patterns** | `point_pattern.mbt` | Ripley's $K(r)$ & Besag's $L(r)-r$ (`None`/`Border`/`Isotropic`), CSR Monte Carlo envelopes, Nearest-Neighbor $G(r)$, Clark-Evans $R$, 2D Gaussian KDE (Scott/Silverman/Manual) | `0.000e+00` – `5.55e-17` vs NumPy/SciPy |
| **`spreg` Spatial Econometrics** | `spreg.mbt`, `linalg.mbt` | Householder QR OLS, `Moran_Res`, Anselin `LM/RLM/SARMA`, exact score-refined ML **SAR / SEM / SDM** (Francis QR eigenvalues + LU $\ln\lvert I-\rho W\rvert$ + exact score root `brent_root`), Fisher SEs, LeSage-Pace Direct/Indirect/Total impacts | `1.11e-16` ($\hat{\rho},\hat{\lambda}$) vs SciPy / `spreg` |
| **`mgwr` Local Regression** | `spreg.mbt` | Fixed & Adaptive-KNN Gaussian/Bisquare **GWR**, golden-section **AICc** optimal bandwidth selection, hat-matrix $\text{tr}(S)$ & $\text{tr}(S^T S)$, local $\hat{\beta}_i$ & local $R^2_i$ | `5.68e-14` vs NumPy/SciPy |
| **Fail-Closed I/O, Audit & Viz** | `text_decode.mbt`, `parser.mbt`, `audit.mbt`, `svg.mbt`, `report.mbt` | Strict UTF-8 / UTF-16 LE/BE BOM (16 MiB cap), fail-closed CSV & RFC 7946 GeoJSON (`m`/`km`/`ft` zero-drift), `export_enriched_geojson`, independent `audit_esda`/`audit_spreg`/`audit_gwr` (12 P0-5 tamper controls), offline 3-panel SVG, HTML5 dashboard, 16-cmd CLI & zero-CDN browser workbench | `0.000e+00` (`km` vs `m`/`ft` & 3-backend parity) |

---

## Key Capabilities

### 1. Spatial Weights Engine (`weights.mbt`, `weights_io.mbt`)
- **Sparse CSR `SpatialWeights`** (abstract invariant-enforced type with sorted rows, symmetry & island diagnostics, exact sparse spatial lag $W y$, and Cliff-Ord weight invariants $S_0, S_1, S_2$).
- **Builders**:
  - **Polygon `Queen` & `Rook` contiguity** directly from GeoJSON polygon linear rings (vertex/boundary sharing for Queen; exact positive-length collinear edge overlap for Rook, including T-junctions);
  - **Grid `Queen` & `Rook` contiguity** (`grid_queen_weights`, `grid_rook_weights`);
  - **$k$-Nearest Neighbors** (`knn_weights`) with deterministic ascending-index tie-breaking;
  - **Distance-Band** (`distance_band_weights`) supporting binary and inverse-distance power $d^{-\alpha}$;
  - **Adaptive Gaussian & Bisquare Kernel** weights (`adaptive_kernel_weights`);
  - **Higher-Order Contiguity & Weight Set Algebra** (`weights_higher_order` exact BFS $k$-hop lag, `weights_union`, `weights_intersection`);
  - **PySAL / GeoDa `.gal` & `.gwt` Codecs** (`parse_gal`/`to_gal`, `parse_gwt`/`to_gwt`, and strict `Bytes` entry points) interoperable with `libpysal.io.open`.
- **Standardization Transforms**: Binary (`"B"`), Row-Standardized (`"R"`), Tiefelsdorf Variance-Stabilizing (`"V"`, preserving $S_0 = n$), and Spectral-Radius normalization (`"S"`).

### 2. Exploratory Spatial Data Analysis (`esda.mbt`)
- **Global Moran's $I$** (`moran_global`) & **Bivariate Moran's $I$** (`moran_bivariate`, `esda.Moran_BV`): Exact $I$, expectation $E[I] = -1/(n-1)$, exact Normal (`VI_norm`) and Randomization (`VI_rand`) analytical variances, $z$-scores, exact `erfc` two-sided $p$-values, and deterministic SplitMix64 Monte Carlo permutation pseudo-$p$.
- **Local Moran's $I_i$ / LISA** (`moran_local`): Per-region $I_i$, conditional permutation pseudo-$p_i$, `HH / LL / HL / LH / NS` significant cluster classification, and exact algebraic identity $\frac{1}{S_0}\sum_i I_i = I_{\text{global}}$ (i.e. $\text{mean}(I_i) = I_{\text{global}}$ under island-free row-standardized weights).
- **Global Geary's $C$** (`geary_global`): Exact $C$, Normal & Randomization variances, $z$-scores, and permutation $p$.
- **Getis-Ord General $G$ & Local $G_i / G_i^*$** (`getis_ord_general_g`, `getis_ord_local`): Analytical variance for General $G$ and Ord-Getis local hotspot/coldspot $z$-scores & $p$-values (invariant between `"B"` and `"R"` uniform weights for $G_i^*$).
- **Binary Join Counts** (`join_counts`): Exact `BB / WW / BW` counts ($BB + WW + BW = S_0 / 2$), non-free sampling analytical expectation/variance, and SplitMix64 permutation inference.

### 3. 2D Point Pattern Statistics (`point_pattern.mbt`)
- **Ripley's $K(r)$ & Besag's $L(r) - r$** (`ripley_k_l`): Supports `NoneCorrection`, reduced-sample `Border`, and exact analytical circle-rectangle `Isotropic` edge correction, plus SplitMix64 CSR Monte Carlo envelopes.
- **Nearest-Neighbor $G(r)$ & Clark-Evans Aggregation Index $R$** (`g_function`, `clark_evans`): Observed vs CSR cumulative nearest-neighbor distributions and exact aggregation $z$-test ($R < 1$ clustered, $R \approx 1$ CSR, $R > 1$ dispersed).
- **2D Gaussian Kernel Density Estimation** (`kde_2d`): Automatic **Scott's rule**, IQR-robust **Silverman's rule**, or manual `(bw_x, bw_y)` bandwidths on regular grids with trapezoidal integral check.

### 4. Spatial Econometric Regression (`spreg.mbt`)
- **OLS + Spatial Specification Diagnostics** (`ols_fit`, `ols_spatial_diagnostics`): Numerically stable Householder QR OLS, Cliff-Ord Moran's $I$ of OLS residuals (`Moran_Res`), and Anselin et al. (1996) **`LM-Error`, `LM-Lag`, `RLM-Error`, `RLM-Lag`, and `SARMA`** specification tests.
- **Spatial Lag Model (`SAR`: $y = \rho W y + X\beta + \varepsilon$)** (`sar_ml`): Exact concentrated Maximum Likelihood using Hessenberg + Francis double-shift QR eigenvalues for exact feasible domain $(1/\lambda_{\min}, 1/\lambda_{\max})$, exact LU partial-pivoting $\ln|I - \rho W|$, Brent minimization polished to **machine precision (`1.11e-16`) via exact analytical score root-finding** $\ell_c'(\rho)=0$ (`brent_root`), exact Anselin (1988) Fisher Information standard errors, and **LeSage & Pace (2009) Average Direct, Indirect (Spillover), and Total impacts**.
- **Spatial Error Model (`SEM`: $y = X\beta + u,\; u = \lambda W u + \varepsilon$)** (`sem_ml`): Exact concentrated ML with spatially filtered GLS $\hat{\beta}(\lambda)$, exact $\ln|I - \lambda W|$, analytical score-root polishing (`1.11e-16`), and exact Fisher Information SEs.
- **Spatial Durbin Model (`SDM`: $y = \rho W y + \alpha + X\beta + W X \theta + \varepsilon$)** (`sdm_ml`): Exact score-refined ML (`5.55e-16`) with exact LeSage & Pace (2009) impacts $S_k(W) = (I - \rho W)^{-1}(I\beta_k + W\theta_k)$.
- **Geographically Weighted Regression (`GWR`)** (`gwr_fit`, `gwr_select_bandwidth`): Fixed-distance and Adaptive-KNN Gaussian & Bisquare kernels, golden-section optimal **AICc** bandwidth selection, hat-matrix effective degrees of freedom $\text{tr}(S)$ and $\text{tr}(S^T S)$, local $\hat{\beta}_i$, and local $R^2_i$.

### 5. Fail-Closed I/O, Audit Certificates & Offline Visualization
- **Strict Pure-MoonBit Bytes Decoder** (`text_decode.mbt`): Supports UTF-8, UTF-8 BOM, UTF-16 LE BOM, and UTF-16 BE BOM; enforces `MAX_INPUT_BYTES = 16 MiB`; rejects invalid/overlong UTF-8, surrogates in UTF-8, truncated/lone-surrogate UTF-16, and NUL bytes.
- **Fail-Closed CSV, GeoJSON & `.gal`/`.gwt` Codecs** (`parser.mbt`, `weights_io.mbt`): Parses `# COORD_UNIT: m | km | ft` (CSV) and `"coord_unit": "m" | "km" | "ft"` (GeoJSON `Point`, `Polygon`, `MultiPolygon` with area-weighted centroid and RFC 7946 ring closure), canonicalizing coordinates to meters while rejecting unrecognized semantic directives (`# CRS:`, `# SCALE:`, GeoJSON `"unit"`/`"crs"`), duplicate columns, mixed geometry types, and malformed numbers with 1-based line numbers; `export_enriched_geojson` exports LISA/Getis-Ord results directly for web GIS maps.
- **Independent Audit Certificates** (`audit.mbt`): `audit_esda`, `audit_spreg`, and `audit_gwr` independently recompute all 4 weight transforms, Normal + Randomization variances, LISA-to-Global identities, OLS/SAR/SEM/GWR residual orthogonality, Anselin SARMA duality, exact $(I - \hat{\rho} W)^{-1}$ LeSage-Pace impacts, and exact analytical ML score $|\ell_c'(\hat{\rho})| \le 10^{-6}$ (verified by **12 P0-5 tamper-detection negative-control tests**).
- **Offline Visualization** (`svg.mbt`, `report.mbt`): Self-contained 3-panel SVG (Moran scatterplot with slope $= I$, 2D LISA polygon choropleth / bubble map, and Ripley $L(r)-r$ envelope plot) and offline HTML5 analytics dashboard.

---

## Architecture & Repository Map

```text
moonbit-pysal/
├── moon.mod / moon.pkg / pkg.generated.mbti   # MoonBit 1.0 module manifest & frozen public API
├── types.mbt                                  # Public structs, enums, PysalError
├── text_decode.mbt                            # Pure-MoonBit strict UTF-8 / UTF-16 LE/BE bytes decoder (16 MiB cap)
├── linalg.mbt                                 # SplitMix64, erfc, betainc, LU, Householder QR, Francis QR eigenvalues, Brent/Golden-section
├── weights.mbt                                # Sparse CSR SpatialWeights, Polygon/Grid Queen & Rook, KNN, Distance-Band, Kernel, Higher-Order & Set Algebra
├── weights_io.mbt                             # Fail-closed PySAL/GeoDa .gal/.gwt codecs & enriched GeoJSON exporter
├── esda.mbt                                   # Global/Bivariate Moran's I, Local LISA, Geary's C, Getis-Ord G/Gi*, Binary Join Counts
├── point_pattern.mbt                          # Ripley's K/L (None/Border/Isotropic), G-function, Clark-Evans R, 2D Gaussian KDE
├── spreg.mbt                                  # OLS + LM/RLM/SARMA, exact score-refined ML SAR, SEM & SDM, GWR + AICc selector
├── parser.mbt                                 # Fail-closed CSV & GeoJSON FeatureCollection parser with unit canonicalization
├── audit.mbt                                  # Independent audit_esda, audit_spreg & audit_gwr certificates
├── svg.mbt / report.mbt                       # Offline SVG renderer, HTML5 dashboard, JSON serializers
├── pysal_test.mbt                             # 80 unit, integration, invariance & 12 P0-5 tamper-detection tests
├── README.mbt.md                              # 8 executable `mbt check` API doc-tests
├── js/                                        # MoonBit foreign_library JS/CJS exports (16 `#export_name` entry points)
├── cmd/                                       # 4 runnable 3-backend executables (main, audit_suite, render_svg, render_html)
├── examples/                                  # 7 original spatial fixtures, offline `web_demo/index.html`, & standalone `public_consumer/`
├── tools/                                     # Zero-dep `pysal.cjs` CLI (16 subcommands), 50 CLI/browser contract tests, 11-mutant package gate, Release benchmark
├── verification/                              # Offline Python NumPy/SciPy oracle (67 checks) & LIVE upstream PySAL verifier (23 checks)
└── .github/workflows/ci.yml                   # Complete 11-step CI workflow
```

---

## Quickstart (Clone, Test & Build)

Requires MoonBit `moonc >= 1.0.0-rc3` (tested on `moonc v1.0.0-rc3+59b6157b9`), Node.js `>= 20` (for the CJS CLI), and Python `>= 3.10` with `numpy`/`scipy` (for the offline oracle).

```bash
git clone https://github.com/Hibiki2025/moonbit-pysal.git
cd moonbit-pysal

# 1. Verify toolchain floor (>= 1.0.0-rc3), formatting, frozen .mbti, and strict type checking
python3 tools/check-moonc-version.py
moon fmt --check
moon check --target all --deny-warn

# 2. Run all 88 MoonBit tests (80 unit/P0-5 + 8 README.mbt.md doc-tests) across all 3 backends (debug + --release)
moon test --target js --deny-warn
moon test --target wasm-gc --deny-warn
moon test --target native --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn

# 3. Build Release artifacts across all 3 backends
moon build --target js --release --deny-warn
moon build --target wasm-gc --release --deny-warn
moon build --target native --release --deny-warn

# 4. Run showcase, SVG/HTML renderers, offline browser workbench, and independent verification gates
moon run cmd/main --target wasm-gc
# Open examples/web_demo/index.html directly in any browser (zero CDN, zero server)
python3 tools/ci-consumers.py          # 50 CLI & browser-demo contract tests
python3 tools/ci-public-consumer.py    # Standalone external consumer (js/wasm-gc/native)
python3 tools/ci-package.py            # Real moon package ZIP + 11/11 adversarial mutants
python3 verification/verify_oracle.py  # 67-check NumPy/SciPy oracle + 3-backend parity
python3 verification/verify_pysal.py   # 23-check LIVE upstream PySAL (libpysal/esda/spreg) verifier
python3 tools/bench_perf.py            # 5-run median Release benchmark
```

---

## MoonBit Library API Examples

All 8 executable doc-tests live in [`README.mbt.md`](README.mbt.md) and run under `moon test --deny-warn`.

### Global Moran's I, Local LISA & Audit Certificate

```moonbit
let ds = match @pysal.parse_spatial_csv(csv_text) {
  Ok(d) => d
  Err(e) => fail(e.message())
}
let crime = match ds.column("crime") {
  Ok(v) => v
  Err(e) => fail(e.message())
}
let w = match @pysal.knn_weights(ds.points, 4) {
  Ok(wr) => wr.transform_row_standardize()
  Err(e) => fail(e.message())
}
let moran = match @pysal.moran_global(crime, w, permutations=999, seed=42UL) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let lisa = match @pysal.moran_local(crime, w, permutations=999, seed=42UL) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let cert = @pysal.audit_esda(crime, w, moran, lisa)
assert_true(cert.certified)
```

### Spatial Econometrics: OLS + LM Diagnostics + SAR ML + SEM ML + GWR

```moonbit
let ols = match @pysal.ols_fit(crime, [income, housing], feature_names=["income", "housing"]) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let lm = match @pysal.ols_spatial_diagnostics(ols, [income, housing], w) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let sar = match @pysal.sar_ml(crime, [income, housing], w, feature_names=["income", "housing"]) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let sem = match @pysal.sem_ml(crime, [income, housing], w, feature_names=["income", "housing"]) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let gwr = match @pysal.gwr_select_bandwidth(
  crime, [income, housing], ds.points, kernel=Bisquare, mode=AdaptiveKnn,
) {
  Ok(r) => r
  Err(e) => fail(e.message())
}
let spreg_cert = @pysal.audit_spreg(crime, [income, housing], w, ols, lm, sar, sem)
assert_true(spreg_cert.certified)
```

---

## Command-Line Interface (`tools/pysal.cjs`)

`tools/pysal.cjs` is a zero-dependency Node.js CJS wrapper that delegates **100% of strict UTF-8/UTF-16 decoding, CSV/GeoJSON parsing, statistical modeling, auditing, diffing, and SVG/HTML generation** to the compiled MoonBit JS bundle (`_build/js/release/build/js/js.js`).

### Supported Subcommands (16)

| Subcommand | Description |
|---|---|
| `weights` | Build `knn`, `queen`, `rook`, `distance`, or `kernel` weights (`R/B/V/S`) and export diagnostics or `.gal`/`.gwt` (`--export-gal` / `--export-gwt`) |
| `moran` | Global Moran's $I$ (Normal, Randomization, SplitMix64 permutation) |
| `moran-bv` | Bivariate Global Moran's $I$ (`x_i` vs spatial lag of `y`) |
| `lisa` | Local Moran's $I_i$ (LISA) with `HH / LL / HL / LH / NS` cluster classification |
| `geary` | Global Geary's $C$ spatial autocorrelation |
| `hotspot` | Getis-Ord General $G$ and Local $G_i$ / $G_i^*$ hotspot & coldspot detection |
| `ripley` | 2D Ripley's $K(r)$, Besag's $L(r)-r$, nearest-neighbor $G(r)$, and Clark-Evans index $R$ |
| `sar` | OLS + Anselin LM/RLM/SARMA diagnostics + exact score-refined ML SAR + LeSage-Pace spillover impacts |
| `sem` | OLS + exact score-refined ML Spatial Error Model (SEM) |
| `sdm` | OLS + exact score-refined ML Spatial Durbin Model (SDM) + LeSage-Pace direct/indirect/total impacts |
| `gwr` | Geographically Weighted Regression (adaptive/fixed, Gaussian/Bisquare, AICc golden-section) |
| `audit` | Independent ESDA + SPREG (+ optional `--with-gwr`) audit certificates + `--min-moran` CI gate |
| `diff` | Compare two datasets (e.g. `km` vs `m` / `ft` invariance twin) against `--tol` |
| `export-geojson` | Export RFC 7946 `FeatureCollection` enriched with LISA & Getis-Ord $G_i^*$ cluster properties |
| `render-svg` | Render offline 3-panel SVG (Moran scatterplot + 2D LISA polygon/MultiPolygon choropleth or bubble map) |
| `render-html` | Render offline HTML5 spatial analytics & econometrics dashboard (OLS/SAR/SEM/GWR + audit badges) |

### Example Invocations

```bash
# Build JS release bundle once
moon build --target js --release --deny-warn

# Global Moran's I & LISA from CSV or stdin (UTF-8 / UTF-8 BOM / UTF-16 LE/BE BOM, max 16 MiB)
node tools/pysal.cjs moran examples/columbus_49.csv --y crime --weights knn --k 4 --permutations 999
cat examples/columbus_49.csv | node tools/pysal.cjs lisa --stdin --y crime --k 4

# Exact GeoJSON Polygon Rook vs Queen contiguity
node tools/pysal.cjs weights examples/grid_polygons.geojson --weights queen --transform B

# Spatial Lag Model (SAR) + LM diagnostics + LeSage-Pace spillover impacts
node tools/pysal.cjs sar examples/columbus_49.csv --y crime --x income,housing --k 4

# GWR AICc optimal bandwidth selection on non-stationary regime
node tools/pysal.cjs gwr examples/gwr_spatial_regime.csv --y y_resp --x x1,x2 --mode adaptive --kernel bisquare

# Verify coordinate-unit invariance (km vs m twin -> exit 0, max_drift = 0.0)
node tools/pysal.cjs diff examples/columbus_49.csv examples/columbus_49_m.csv --y crime --x income,housing --tol 1e-12

# CI audit gate & atomic exclusive HTML5 dashboard export
node tools/pysal.cjs audit examples/columbus_49.csv --y crime --x income,housing
node tools/pysal.cjs render-html examples/columbus_49.csv --y crime --x income,housing --out report.html --exclusive
```

### Versioned JSON Schema & Deterministic Exit Codes

Every JSON subcommand returns `"schema_version": "pysal-cli/1.0"` with deterministic exit codes:
- **`0`**: Success / audit certified / `diff` within `--tol`;
- **`2`**: Usage error, missing file, `> 16 MiB` input cap, invalid UTF-8/UTF-16/NUL encoding, malformed CSV/GeoJSON, unknown directive, or `--out --exclusive` file collision;
- **`3`**: `audit` certificate / `--min-moran` gate failure, or `diff` numerical drift exceeding `--tol`.

---

## Verified Accuracy & Release Performance

Full numerical validation details, all 67 NumPy/SciPy oracle checks, and 23 live upstream PySAL (`libpysal`/`esda`/`spreg`) checks are documented in [`VALIDATION.md`](VALIDATION.md).

### Key Oracle Parity Highlights (`verification/verify_oracle.py`)

| Statistical Model / Invariant | MoonBit Result | Max Abs Drift vs NumPy/SciPy |
|---|---:|---:|
| Coordinate Unit Invariance (`columbus_49.csv` `km` vs `m` & `ft`) | exact parity | `0.000e+00` |
| 3-Backend Parity (`js` vs `wasm-gc` vs `native`, all 7 fixtures) | bit-identical | `0.000e+00` |
| Global & Bivariate Moran's $I$ + $V_N[I], V_R[I]$ (`columbus_49.csv`) | `I=0.8687`, `I_BV=-0.8180` | `4.441e-16` |
| Local LISA (49 zones) & $\frac{1}{n}\sum I_i = I_{\text{global}}$ | `HH=11, LL=12` | `1.332e-15` |
| Global Geary's $C$ + $V_N[C], V_R[C]$ | `0.1219837780` | `8.327e-17` |
| Getis-Ord General $G$ & Local $G_i^*$ (49 + 36 zones) | `9 Hot / 8 Cold` | `1.599e-14` |
| Binary Join Counts (`BB`, `WW`, `BW`, analytical $z$) | exact identity | `0.000e+00` |
| Ripley Isotropic $K(r), L(r)-r$ & Clark-Evans $R$ | `R=0.269 vs 1.871` | `5.551e-17` |
| OLS + Moran_Res + Anselin `LM/RLM/SARMA` | `LM-Lag=29.785` | `2.665e-11` |
| Exact Score-Refined ML SAR (`rho`, `beta`, `log_lik`, spillovers) | `rho=0.6366, logL=-108.64` | `1.110e-16` (`rho`) / `1.421e-14` (`beta`) |
| Exact Score-Refined ML SEM (`lambda`, `beta`, `log_lik`) | `lam=0.9346, logL=-116.14` | `1.110e-16` (`lam`) / `4.263e-14` (`beta`) |
| Exact Score-Refined ML SDM (`rho`, `beta`, `theta`, spillovers) | exact nested ML | `5.551e-16` (`rho`) / `1.776e-15` (`impacts`) |
| Fixed Gaussian GWR (`tr(S)`, `AICc`, 49×3 local $\hat{\beta}_i$) + `audit_gwr` | `R²=0.966 vs OLS 0.283` | `5.684e-14` |

### 5-Run Median Release Benchmarks (`tools/bench_perf.py`)

Workload: full 7-fixture `cmd/audit_suite` pipeline (999 SplitMix64 permutations, Francis QR eigenvalues, score-refined LU log-det SAR/SEM/SDM ML, polygon Rook/Queen + higher-order/set algebra + `.gal`/`.gwt` round-trip, isotropic Ripley $K/L$, and AICc GWR + `audit_gwr`).

| Target | 5-Run Median | Min | Max | Artifact Size |
|---|---:|---:|---:|---:|
| **Native** | **81.98 ms** | 70.84 ms | 87.85 ms | 667,648 B |
| **Wasm-GC** | **142.26 ms** | 137.99 ms | 144.58 ms | 317,293 B |
| **JavaScript** | **407.15 ms** | 374.82 ms | 420.05 ms | 964,768 B |

---

## License, Attribution & Scope Boundaries

- **License**: Verbatim OSI [Apache License, Version 2.0](LICENSE) (`NOTICE` preserves the complete verbatim upstream PySAL BSD-3-Clause license text, non-endorsement notice, and public-domain numerical algorithm references).
- **Provenance**: See [`SOURCES.md`](SOURCES.md) for the complete 3-tier file-by-file fixture, web-demo, and literature distribution-rights ledger.
- **Explicit Out-of-Spec Non-Goals**: Binary GIS containers (Shapefile/GeoPackage/GeoParquet), PROJ/GDAL geodetic CRS reprojection, Bayesian MCMC large-$n$ SAR/SEM, multi-scale covariate-specific MGWR, and web tile map servers are intentionally outside `v0.2.3` scope (see [`VALIDATION.md`](VALIDATION.md) §6).
