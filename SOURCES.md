# Data Provenance, Clean-Room Isolation & Distribution-Rights Ledger (`SOURCES.md`)

`moonbit-pysal` (`Hibiki2025/pysal@0.2.3`) is an original, clean-room pure MoonBit implementation licensed under the verbatim OSI Apache License, Version 2.0 (`LICENSE`, 11,358 B LF, SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`).

No source code, compiled binaries, or third-party sample datasets from PySAL or any external library are copied into this repository or its published MoonBit package (`moon package --list` excludes `verification/` and `examples/public_consumer/` via `.moonignore` and is enforced by `tools/verify-package.py` + `tools/ci-package.py`).

---

## Three-Tier File-by-File Fixture, Example & Distribution-Rights Ledger

### Tier 1 — Original Synthetic Fixtures & Examples (Apache-2.0, Created Clean-Room for `moonbit-pysal`)

Every file under `examples/` is 100% original work created specifically for `moonbit-pysal` with zero copyrighted third-party spatial data, zero external CDN dependencies, and zero proprietary vendor catalogs:

| Path | Observations / Format | Coordinate Unit | Provenance, Mathematical Generating Process & Test Purpose | Distribution Scope | License |
|---|---|---|---|---|---|
| `examples/columbus_49.csv` | 49 urban zones (`CSV`) | `km` | **Original synthetic 7×7 jittered urban centroid lattice** (`{1,3,5,7,9,11,13} km`, max jitter `0.2135 km`, IDs `Z01..Z49`) with spatial lag process $y = (I - 0.52 W)^{-1}(55 - 1.15\,\text{income} - 0.25\,\text{housing} + \varepsilon)$ plus binary `high_crime`. **Not** copied from or derived from Anselin (1988) / PySAL's real Columbus, Ohio shapefile. Benchmarks ESDA, OLS/LM, SAR/SEM/SDM ML, Join Counts, and audit certificates. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/columbus_49_m.csv` | 49 urban zones (`CSV`) | `m` | Exact meter-scaled coordinate-unit invariance twin of `examples/columbus_49.csv` (`x_m = 1000 * x_km`, `y_m = 1000 * y_km`); verifies `0.000e+00` unit-canonicalization drift across weights, Moran's $I$, LISA, and SAR $\hat{\rho}$. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/grid_polygons.geojson` | 16 polygons (`GeoJSON`) | `km` | Synthetic 4×4 touching square `Polygon` `FeatureCollection` (`1 km × 1 km` tiles, `P01..P16`) with spatial gradient properties `density` and `income`; verifies exact Rook (`nnz = 48`) vs Queen (`nnz = 84`) polygon ring contiguity, higher-order/set algebra, and SVG choropleth rendering. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/epidemic_hotspot.csv` | 36 zones (`CSV`) | `m` | Synthetic 6×6 district grid (`500..5500 m`, `E01..E36`) with Gaussian hotspot peak centered at `(1500, 1500)` and coldspot trough at `(5000, 5000)`; verifies Local LISA `HH/LL` and Getis-Ord $G_i^*$ Hotspot/Coldspot detection. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/points_clustered.csv` | 40 2D points (`CSV`) | `m` | Synthetic 4-cluster Gaussian point process in `[0, 100] × [0, 100] m` (`C01..C40`); verifies Ripley's $L(r)-r > 0$, Clark-Evans $R \ll 1$, and 2D Gaussian KDE peaks. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/points_regular_csr.csv` | 36 2D points (`CSV`) | `m` | Synthetic jittered 6×6 dispersed lattice in `[0, 100] × [0, 100] m` (`R01..R36`); verifies Ripley's $L(r)-r < 0$ at short radii and Clark-Evans $R > 1.8$ contrasting clustered patterns. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/gwr_spatial_regime.csv` | 49 zones (`CSV`) | `km` | Synthetic 7×7 non-stationary regression dataset (`G01..G49`) where true slope $\beta_1(x,y)$ varies smoothly from `-2.5` (West) to `+2.5` (East); verifies GWR AICc optimal bandwidth selection outperforming global OLS (`R² = 0.966` vs `0.283`) and `audit_gwr`. | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/web_demo/index.html` | Offline HTML5 workbench (`HTML/CSS/JS`) | `m` / `km` / `ft` | Original zero-CDN, zero-external-font offline browser workbench invoking the compiled MoonBit JS bundle (`_build/js/release/build/js/js.js`). Embeds only a 16-row synthetic urban CSV (`SAMPLE_URBAN`) and a procedurally generated 3×3 polygon `FeatureCollection` (`makeSamplePolyGeoJson`). | Packaged (`moon package`) | Apache-2.0 (Original) |
| `examples/public_consumer/` | Standalone consumer module (`moon.mod`, `moon.pkg`, `moon.work`, `main.mbt`, `.mbti`) | `km` | Original standalone downstream MoonBit consumer demonstrating Scenario 3 (`Hibiki2025/pysal` imports, `.gal` round-trip, `moran_bivariate`, `sar_ml`, `sem_ml`, `sdm_ml`, `gwr_select_bandwidth`, `audit_esda`/`audit_spreg`/`audit_gwr`) across `js`/`wasm-gc`/`native`. | Excluded via `.moonignore` (repo-only consumer harness) | Apache-2.0 (Original) |

Embedded string fixtures inside `cmd/audit_suite/fixtures.mbt`, `cmd/main/fixtures.mbt`, `cmd/render_html/fixtures.mbt`, and `cmd/render_svg/fixtures.mbt` are verbatim inline copies of the Tier-1 original synthetic CSV/GeoJSON files listed above (zero external data).

### Tier 2 — Public Domain Data

None copied into this repository.

### Tier 3 — Published Mathematical Formulations & Public-Domain Numerical Algorithms

All core algorithms in `weights.mbt`, `weights_io.mbt`, `esda.mbt`, `point_pattern.mbt`, `spreg.mbt`, `audit.mbt`, and `linalg.mbt` were implemented clean-room in MoonBit directly from standard published peer-reviewed literature and public-domain numerical algorithms (zero proprietary or *Numerical Recipes* code):

1. **Spatial Weights, `.gal`/`.gwt` I/O & Variance-Stabilizing Transforms**:
   - Cliff, A. D., & Ord, J. K. (1981). *Spatial Processes: Models & Applications*. Pion.
   - Tiefelsdorf, M., Griffith, D. A., & Boots, B. (1999). *A variance-stabilizing coding scheme for spatial link matrices*. Environment and Planning A, 31(1), 165–180.
   - GeoDa / PySAL plain-text `.gal` and `.gwt` interchange format conventions.
2. **Exploratory Spatial Data Analysis (Moran's I, Bivariate Moran, LISA, Geary's C, Getis-Ord G/Gi*, Join Counts)**:
   - Moran, P. A. P. (1950). *Notes on continuous stochastic phenomena*. Biometrika, 37(1/2), 17–23.
   - Geary, R. C. (1954). *The contiguity ratio and statistical mapping*. The Incorporated Statistician, 5(3), 115–145.
   - Anselin, L. (1995). *Local Indicators of Spatial Association—LISA*. Geographical Analysis, 27(2), 93–115.
   - Getis, A., & Ord, J. K. (1992). *The analysis of spatial association by use of distance statistics*. Geographical Analysis, 24(3), 189–206.
   - Ord, J. K., & Getis, A. (1995). *Local spatial autocorrelation statistics: Distributional issues and an application*. Geographical Analysis, 27(4), 286–306.
3. **2D Point Pattern Analysis & Kernel Density**:
   - Clark, P. J., & Evans, F. C. (1954). *Distance to nearest neighbor as a measure of spatial relationships in populations*. Ecology, 35(4), 445–453.
   - Ripley, B. D. (1976). *The second-order analysis of stationary point processes*. Journal of Applied Probability, 2(2), 255–266.
   - Silverman, B. W. (1986). *Density Estimation for Statistics and Data Analysis*; Scott, D. W. (1992). *Multivariate Density Estimation*.
4. **Spatial Econometric Regression (OLS/LM, SAR, SEM, SDM) & GWR**:
   - Ord, K. (1975). *Estimation methods for models of spatial interaction*. Journal of the American Statistical Association, 70(349), 120–126.
   - Anselin, L. (1988). *Spatial Econometrics: Methods and Models*. Kluwer Academic Publishers.
   - Anselin, L., Bera, A. K., Florax, R., & Yoon, M. J. (1996). *Simple diagnostic tests for spatial dependence*. Regional Science and Urban Economics, 26(1), 77–104.
   - LeSage, J., & Pace, R. K. (2009). *Introduction to Spatial Econometrics*. CRC Press.
   - Hurvich, C. M., Simonoff, J. S., & Tsai, C.-L. (1998). *Smoothing parameter selection in nonparametric regression using an improved Akaike information criterion*. JRSS-B, 60(2), 271–293.
   - Fotheringham, A. S., Brunsdon, C., & Charlton, M. (2002). *Geographically Weighted Regression*. Wiley.
5. **Numerical Linear Algebra, Special Functions, PRNG & 1D Optimization (`linalg.mbt`)**:
   - **SplitMix64 PRNG**: Steele, G. L., Lea, D., & Flood, C. H. (2014), *Fast splittable pseudorandom number generators*, OOPSLA 2014; public-domain reference constants by Sebastiano Vigna (2015, CC0 1.0).
   - **Special Functions (`erfc`, `ln(Gamma)`, `I_x(a, b)`)**: NIST Digital Library of Mathematical Functions (DLMF §§7.6, 7.9, 8.17.22); Lanczos (1964) with Paul Godfrey (2001) `g=7` coefficients; Lentz (1976) & Thompson & Barnett (1986) modified continued-fraction evaluation.
   - **Linear Algebra & Eigenvalues**: Golub, G. H., & Van Loan, C. F. (2013), *Matrix Computations* (4th ed.) — Householder QR, LU with partial pivoting, Hessenberg reduction + Francis double-shift QR; Martin, R. S., Peters, G., & Wilkinson, J. H. (1970) / EISPACK `hqr` (Argonne National Laboratory, Public Domain).
   - **1D Minimization & Root-Finding**: Brent, R. P. (1973), *Algorithms for Minimization without Derivatives*, Ch. 4 (`zero`) & Ch. 5 (`localmin`), Prentice-Hall; Netlib Public Domain `zeroin` / `fmin`.

---

## Runtime Dependency & Offline Verification Isolation Boundary

| Layer | Components | License | Included in `mooncakes.io` Package? |
|---|---|---|---|
| **MoonBit Core Runtime** | `moonbitlang/core/{debug,double,json,math,string}` | Apache-2.0 | Referenced via standard toolchain only (zero third-party deps) |
| **Library, CLI & Web Demo** | `*.mbt`, `js/`, `cmd/`, `examples/*.csv`, `examples/grid_polygons.geojson`, `examples/web_demo/index.html`, `tools/pysal.cjs`, `tools/bench_perf.py`, `LICENSE`, `NOTICE`, `SOURCES.md`, `VALIDATION.md`, `PROPOSAL.md`, `README*.md` | Apache-2.0 (Original; `NOTICE` preserves verbatim upstream PySAL BSD-3-Clause) | **YES** (verified by `tools/verify-package.py` & 10-mutant `tools/ci-package.py`) |
| **Offline Differential Oracles & CI Harnesses** | `verification/verify_oracle.py` (`numpy`, `scipy` — BSD-3-Clause), `verification/verify_pysal.py` (`libpysal`, `esda`, `spreg` — BSD-3-Clause), `examples/public_consumer/`, `tools/ci-*.py`, `.github/` | BSD-3-Clause (external CI-installed Python packages) / Apache-2.0 (harness scripts) | **NO** — strictly excluded via `.moonignore` and verified absent from archive |

- **PySAL (`libpysal`, `esda`, `spreg`, `pointpats`, `mgwr`)**: `https://github.com/pysal/pysal`, Copyright (c) 2007– PySAL Developers, licensed under **BSD-3-Clause** (verbatim license text preserved in `NOTICE`). Used solely as API design reference and as an offline differential verifier in `verification/verify_pysal.py`.
- **NumPy / SciPy**: BSD-3-Clause; used strictly offline inside `verification/verify_oracle.py` as an independent Python numerical oracle. Zero GPL/LGPL/AGPL dependencies anywhere in runtime, build, or verification layers.
