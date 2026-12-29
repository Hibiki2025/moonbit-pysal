# Data Provenance, Clean-Room Isolation & Reference Sources (`SOURCES.md`)

`moonbit-pysal` (`Hibiki2025/pysal@0.1.0`) is an original, clean-room pure MoonBit implementation licensed under the verbatim OSI Apache License, Version 2.0 (`LICENSE`, LF SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`).

No source code, compiled binaries, or third-party sample datasets from PySAL or any external library are copied into this repository or its published MoonBit package (`moon package --list` excludes `verification/` and verifies clean archive isolation).

---

## Three-Tier Fixture & Benchmark Provenance Ledger

### Tier 1 — Original Synthetic Fixtures (Apache-2.0, Created Clean-Room for `moonbit-pysal`)

All 7 fixtures in `examples/` are 100% original synthetic datasets generated deterministically from closed-form mathematical processes (zero copyrighted third-party spatial data):

| Fixture Path | Observations / Format | Coordinate Unit | Mathematical Generating Process & Test Purpose | License |
|---|---|---|---|---|
| `examples/columbus_49.csv` | 49 urban zones (`CSV`) | `km` | Synthetic 7×7 jittered urban centroid layout with spatial lag process $y = (I - 0.52 W)^{-1}(55 - 1.15\,\text{income} - 0.25\,\text{housing} + \varepsilon)$ plus binary `high_crime`; benchmarks ESDA, OLS/LM, SAR ML, SEM ML, Join Counts, and audit certificates. | Apache-2.0 (Original) |
| `examples/columbus_49_m.csv` | 49 urban zones (`CSV`) | `m` | Exact meter-scaled coordinate-unit invariance twin of `columbus_49.csv` (`x_m = 1000 * x_km`, `y_m = 1000 * y_km`); verifies `0.000e+00` unit-canonicalization drift across weights, Moran's $I$, LISA, and SAR $\hat{\rho}$. | Apache-2.0 (Original) |
| `examples/grid_polygons.geojson` | 16 polygons (`GeoJSON`) | `km` | Synthetic 4×4 touching square `Polygon` `FeatureCollection` (`1 km × 1 km` tiles) with spatial gradient properties `density` and `income`; verifies exact Rook (`nnz = 48`) vs Queen (`nnz = 84`) polygon ring contiguity and SVG choropleth rendering. | Apache-2.0 (Original) |
| `examples/epidemic_hotspot.csv` | 36 zones (`CSV`) | `m` | Synthetic 6×6 district grid (`500..5500 m`) with Gaussian hotspot peak centered at `(1500, 1500)` and coldspot trough at `(5000, 5000)`; verifies Local LISA `HH/LL` and Getis-Ord $G_i^*$ Hotspot/Coldspot detection. | Apache-2.0 (Original) |
| `examples/points_clustered.csv` | 40 2D points (`CSV`) | `m` | Synthetic 4-cluster Gaussian point process in `[0, 100] × [0, 100] m`; verifies Ripley's $L(r)-r > 0$, Clark-Evans $R \ll 1$, and 2D Gaussian KDE peaks. | Apache-2.0 (Original) |
| `examples/points_regular_csr.csv` | 36 2D points (`CSV`) | `m` | Synthetic jittered 6×6 dispersed lattice in `[0, 100] × [0, 100] m`; verifies Ripley's $L(r)-r < 0$ at short radii and Clark-Evans $R > 1.8$ contrasting clustered patterns. | Apache-2.0 (Original) |
| `examples/gwr_spatial_regime.csv` | 49 zones (`CSV`) | `km` | Synthetic 7×7 non-stationary regression dataset where true slope $\beta_1(x,y)$ varies smoothly from `-2.5` (West) to `+2.5` (East); verifies GWR AICc optimal bandwidth selection outperforming global OLS (`R² = 0.966` vs `0.283`). | Apache-2.0 (Original) |

### Tier 2 — Public Domain Data

None copied into this repository.

### Tier 3 — Published Mathematical Formulations & Offline Reference Engines

All core algorithms in `weights.mbt`, `esda.mbt`, `point_pattern.mbt`, `spreg.mbt`, and `linalg.mbt` were implemented from scratch in MoonBit directly from standard published peer-reviewed spatial statistics and numerical analysis literature:

1. **Spatial Weights & Variance-Stabilizing Transforms**:
   - Cliff, A. D., & Ord, J. K. (1981). *Spatial Processes: Models & Applications*. Pion.
   - Tiefelsdorf, M., Griffith, D. A., & Boots, B. (1999). *A variance-stabilizing coding scheme for spatial link matrices*. Environment and Planning A, 31(1), 165–180.
2. **Exploratory Spatial Data Analysis (Moran's I, LISA, Geary's C, Getis-Ord G/Gi*, Join Counts)**:
   - Moran, P. A. P. (1950). *Notes on continuous stochastic phenomena*. Biometrika, 37(1/2), 17–23.
   - Geary, R. C. (1954). *The contiguity ratio and statistical mapping*. The Incorporated Statistician, 5(3), 115–145.
   - Anselin, L. (1995). *Local Indicators of Spatial Association—LISA*. Geographical Analysis, 27(2), 93–115.
   - Getis, A., & Ord, J. K. (1992). *The analysis of spatial association by use of distance statistics*. Geographical Analysis, 24(3), 189–206.
   - Ord, J. K., & Getis, A. (1995). *Local spatial autocorrelation statistics: Distributional issues and an application*. Geographical Analysis, 27(4), 286–306.
3. **2D Point Pattern Analysis & Kernel Density**:
   - Clark, P. J., & Evans, F. C. (1954). *Distance to nearest neighbor as a measure of spatial relationships in populations*. Ecology, 35(4), 445–453.
   - Ripley, B. D. (1976). *The second-order analysis of stationary point processes*. Journal of Applied Probability, 13(2), 255–266.
   - Silverman, B. W. (1986). *Density Estimation for Statistics and Data Analysis*; Scott, D. W. (1992). *Multivariate Density Estimation*.
4. **Spatial Econometric Regression & GWR**:
   - Ord, K. (1975). *Estimation methods for models of spatial interaction*. Journal of the American Statistical Association, 70(349), 120–126.
   - Anselin, L. (1988). *Spatial Econometrics: Methods and Models*. Kluwer Academic Publishers.
   - Anselin, L., Bera, A. K., Florax, R., & Yoon, M. J. (1996). *Simple diagnostic tests for spatial dependence*. Regional Science and Urban Economics, 26(1), 77–104.
   - LeSage, J., & Pace, R. K. (2009). *Introduction to Spatial Econometrics*. CRC Press.
   - Hurvich, C. M., Simonoff, J. S., & Tsai, C.-L. (1998). *Smoothing parameter selection in nonparametric regression using an improved Akaike information criterion*. JRSS-B, 60(2), 271–293.
   - Fotheringham, A. S., Brunsdon, C., & Charlton, M. (2002). *Geographically Weighted Regression*. Wiley.
5. **Numerical Linear Algebra & Optimization**:
   - Golub, G. H., & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.): Householder QR, LU with partial pivoting, Hessenberg reduction + Francis double-shift QR eigenvalues.
   - Brent, R. P. (1973). *Algorithms for Minimization without Derivatives*. Prentice-Hall.

### Offline Reference Engines & Upstream API Attribution

- **PySAL (`libpysal`, `esda`, `spreg`, `pointpats`, `mgwr`)**: `https://github.com/pysal/pysal`, Copyright (c) 2007–2026 PySAL Developers, licensed under **BSD-3-Clause** (see `NOTICE`). Used solely as API design inspiration and as an optional offline differential verifier in `verification/verify_pysal.py`.
- **NumPy / SciPy**: Used strictly offline inside `verification/verify_oracle.py` as an independent Python numerical oracle. Excluded from `moon package` via `.moonignore`.
