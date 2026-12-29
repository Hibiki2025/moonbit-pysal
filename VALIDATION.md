# Verification & Numerical Validation Report (`VALIDATION.md`)

All measurements below were collected directly on **`moonc v1.0.0-rc3+59b6157b9 (2026-12-22)`**, `moon 0.1.20261218`, `moonrun 0.1.20261218`, Node.js `v24.18.0`, Python `3.13.9`, NumPy `2.5.1`, and SciPy `1.18.1`.

---

## 1. Gate Summary & Toolchain Hygiene

| Gate | Command / Script | Result |
|---|---|---|
| Compiler Floor | `python tools/check-moonc-version.py` | **PASS** (`moonc v1.0.0-rc3+59b6157b9 >= 1.0.0-rc1`) |
| Verbatim OSI License | `verify_osi_license.py` + `verify_oracle.py` | **PASS** (`Apache-2.0`, 11,358 B LF, SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`) |
| Formatting & Frozen `.mbti` | `moon fmt --check` + `moon info --target wasm-gc` | **PASS** (zero diff, `// Generated file, DON'T EDIT IT`) |
| 3-Backend Static Check | `moon check --target all --deny-warn` | **PASS** (0 warnings, 0 errors) |
| 3-Backend Test Suite | `moon test --target {js,wasm-gc,native} --deny-warn` | **PASS** (**72/72 × 3 backends = 216 passing tests**, incl. 6 `README.mbt.md` `mbt check` doc-tests and 6 P0-5 tamper controls) |
| Static Safety Audit | Scan across all non-test `.mbt` files | **PASS** (**0** `.unwrap()`, **0** `panic()`, **0** `abort()`, **0** `todo()`, **0** `Err(_) => ()`, **0** `_ => ()`) |
| CLI Subprocess Contract | `python tools/ci-consumers.py` | **PASS** (**38/38** contract tests covering 13 subcommands, exit codes `0/2/3`, UTF-16 LE/BE, 16 MiB cap, `--stdin`, `--out --exclusive`, CJK/spaces, cross-CWD) |
| Standalone Public Consumer | `python tools/ci-public-consumer.py` | **PASS** (`examples/public_consumer/` verified bit-identically on `js`, `wasm-gc`, `native`) |
| Package Archive & Mutants | `python tools/ci-package.py` | **PASS** (real ZIP clean with all 8 required docs + **9/9** adversarial ZIP mutants rejected) |
| Independent NumPy/SciPy Oracle | `python verification/verify_oracle.py` | **PASS** (**55/55** checks passed; 3-backend drift `0.000e+00`) |
| Live Publication & CI | `mooncakes.io` + GitHub Actions (`Run 52555476846`) | **PASS** (`Hibiki2025/pysal@0.1.0` HTTP 200 at `https://mooncakes.io/docs/Hibiki2025/pysal`, all 17/17 CI steps green on Ubuntu Linux) |
| Optional PySAL Verifier | `python -m py_compile verification/verify_pysal.py` | **PASS** (syntax verified locally; wired in `.github/workflows/ci.yml`) |

---

## 2. Independent Python 3 + NumPy/SciPy Oracle Parity (55 Checks)

All 7 fixtures in `examples/` are independently solved from disk in Python 3 + NumPy/SciPy (`verification/verify_oracle.py`) and compared against the MoonBit `cmd/audit_suite` output across `js`, `wasm-gc`, and `native`.

| Domain | Metric / Statistic | Fixture | Max Abs Error vs NumPy/SciPy | Tolerance | Status |
|---|---|---|---:|---:|:---:|
| Unit Invariance | `columbus_49.csv` (`km`) vs `columbus_49_m.csv` (`m`) | Columbus-49 twin | `0.000e+00` | `1.0e-15` | PASS |
| ESDA — Moran's $I$ | Global `I` (`0.8687468568846385`) | `columbus_49.csv` | `4.441e-16` | `1.0e-12` | PASS |
| ESDA — Moran's $I$ | `VI_norm`, `VI_rand` | `columbus_49.csv` | `0.000e+00` | `1.0e-12` | PASS |
| ESDA — Moran's $I$ | `z_norm` (`9.56615`), `z_rand` | `columbus_49.csv` | `5.329e-15` | `1.0e-12` | PASS |
| ESDA — Moran's $I$ | `p_norm`, `p_rand` (exact `erfc`) | `columbus_49.csv` | `2.050e-34` | `1.0e-12` | PASS |
| ESDA — Local LISA | All 49 local $I_i$ values (max elementwise) | `columbus_49.csv` | `1.332e-15` | `1.0e-12` | PASS |
| ESDA — LISA Identity | $\frac{1}{n}\sum_i I_i == I_{\text{global}}$ | `columbus_49.csv` | `1.110e-16` | `1.0e-12` | PASS |
| ESDA — Geary's $C$ | Global `C` (`0.1219837780383284`) | `columbus_49.csv` | `8.327e-17` | `1.0e-12` | PASS |
| ESDA — Geary's $C$ | `VC_norm`, `VC_rand`, `z_norm`, `z_rand` | `columbus_49.csv` | `1.776e-15` | `1.0e-12` | PASS |
| ESDA — Getis-Ord | General `G`, `VG`, `z_norm` | `columbus_49.csv` | `1.599e-14` | `1.0e-12` | PASS |
| ESDA — Local $G_i^*$ | All 49 Columbus + 36 Epidemic $z$-scores | Columbus + Epidemic | `1.599e-14` | `1.0e-12` | PASS |
| ESDA — Join Counts | `BB`, `BW`, `z_bb`, `z_bw` | `columbus_49.csv` | `0.000e+00` | `1.0e-12` | PASS |
| Point Pattern | Ripley Isotropic $K(r)$ & $L(r)-r$ (5 radii) | Clustered + Regular | `0.000e+00` | `1.0e-11` | PASS |
| Point Pattern | Clark-Evans $R$ (`0.2688` vs `1.8713`) | Clustered + Regular | `5.551e-17` | `1.0e-12` | PASS |
| Econometrics — OLS | $\hat{\beta}$ (`max_err`), `AIC` (`272.4383`) | `columbus_49.csv` | `2.842e-14` | `1.0e-11` | PASS |
| Econometrics — LM | Moran_Res (`I`, `z`), `LM-Err`, `LM-Lag`, `RLM-Err`, `RLM-Lag`, `SARMA` | `columbus_49.csv` | `2.665e-11` | `1.0e-10` | PASS |
| Econometrics — SAR ML | $\hat{\rho}$ (`0.6366268023`), `SE(rho)` | `columbus_49.csv` | `5.684e-09` | `1.0e-07` | PASS |
| Econometrics — SAR ML | Maximized `log_lik` (`-108.64242651`) | `columbus_49.csv` | `1.421e-14` | `1.0e-11` | PASS |
| Econometrics — SAR ML | $\hat{\beta}$ (3 coeffs), Direct & Indirect spillovers | `columbus_49.csv` | `5.113e-07` | `1.0e-06` | PASS |
| Econometrics — SEM ML | $\hat{\lambda}$ (`0.9346094847`), `SE(lambda)` | `columbus_49.csv` | `1.723e-11` | `1.0e-06` | PASS |
| Econometrics — SEM ML | Maximized `log_lik` (`-116.13650817`) | `columbus_49.csv` | `1.421e-14` | `1.0e-11` | PASS |
| Econometrics — GWR | Fixed Gaussian: `tr(S)`, `tr(S^T S)`, `AICc`, `R²`, all 49×3 local $\hat{\beta}_i$ | `gwr_spatial_regime.csv` | `5.684e-14` | `1.0e-11` | PASS |

> **Note on 1D ML Argument Precision**: For any smooth concentrated log-likelihood $\ell_c(\rho)$ in IEEE-754 double precision ($\epsilon_{\text{mach}} \approx 2.22 \times 10^{-16}$), derivative-free 1D optimization (`brent_minimize`) hits the theoretical curvature precision floor $\sqrt{\epsilon_{\text{mach}}} \approx 1.5 \times 10^{-8}$ in the argument $\hat{\rho}$ (`5.68e-9` vs exact `brentq` analytical score root $\ell_c'(\rho)=0$) while matching the maximized log-likelihood $\ell_c(\hat{\rho})$ to `1.42e-14`.

---

## 3. 3-Backend Parity & 5-Run Median Release Benchmarks

Measured by `python tools/bench_perf.py` executing the full 7-fixture `cmd/audit_suite` Release binary (Columbus-49 ESDA/LM/SAR/SEM + `km`-vs-`m` twin + GeoJSON 4×4 Rook/Queen + Epidemic-36 $G_i^*$ + Clustered/Regular Ripley Isotropic & Clark-Evans & 2D KDE + 49-zone GWR AICc golden-section search, with 999 SplitMix64 permutations).

| Backend | 5-Run Median | Min | Max | Artifact Size | Max Drift vs Other Backends |
|---|---:|---:|---:|---:|---:|
| **Native** (`audit_suite.exe`) | **56.87 ms** | 55.29 ms | 58.91 ms | 591,872 B | `0.000e+00` |
| **Wasm-GC** (`audit_suite.wasm`) | **92.93 ms** | 92.50 ms | 95.22 ms | 278,922 B | `0.000e+00` |
| **JavaScript** (`audit_suite.js`) | **267.69 ms** | 263.79 ms | 269.58 ms | 814,401 B | `0.000e+00` |

---

## 4. P0-5 Negative-Control Tamper-Detection Matrix

To rule out any self-consistent audit illusion, `pysal_test.mbt` executes 6 dedicated negative-control tests injecting subtle numerical tampering into otherwise valid results and asserting that `audit_esda` / `audit_spreg` fail closed (`certified == false`):

| Negative Control | Injected Perturbation | Expected Audit Result | Verified Check Tripped |
|---|---|---|---|
| Control 1 (`audit_esda`) | `moran.i_stat += 1e-5` | `certified == false` | `moran_i_recomputation`, `lisa_to_global_identity` |
| Control 2 (`audit_esda`) | `lisa.local_i[0] += 1e-4` | `certified == false` | `lisa_to_global_identity`, `lisa_element_recomputation` |
| Control 3 (`audit_esda`) | `geary.c_stat += 1e-5` | `certified == false` | `geary_c_recomputation` |
| Control 4 (`audit_spreg`) | `sar.rho += 0.02` | `certified == false` | `sar_residuals_and_logdet`, `sar_ml_first_order_optimality` |
| Control 5 (`audit_spreg`) | `sar.impacts[0].indirect += 1e-4` | `certified == false` | `sar_spillover_conservation` |
| Control 6 (`audit_spreg`) | `sem.lambda -= 0.02` | `certified == false` | `sem_residuals_and_gls_orthogonality`, `sem_ml_first_order_optimality` |

---

## 5. Encoding Robustness & Coordinate-Unit Invariance

- **Supported Strict Text Encodings** (`decode_strict_text_bytes`): UTF-8, UTF-8 with BOM (`EF BB BF`), UTF-16 LE with BOM (`FF FE`, incl. supplementary surrogate pairs), UTF-16 BE with BOM (`FE FF`), CRLF and LF line endings.
- **Fail-Closed Rejections** (exit code `2` / `Err(EncodingError | InputTooLarge | ParseError)`): Inputs `> 16 MiB` (`16,777,216` bytes), overlong UTF-8 (`C0 AF`, `E0 80 AF`), UTF-8-encoded surrogates (`ED A0 80`), truncated odd-length UTF-16, lone UTF-16 high/low surrogates, embedded NUL (`0x00` / `U+0000`), unknown metadata directives (`# SCALE:`, `# MODE:`, etc.), unsupported `# COORD_UNIT` tokens, malformed/non-finite numeric cells, and ragged CSV rows.
- **Coordinate Unit Invariance**: `# COORD_UNIT: m | km | ft` (CSV) and `"coord_unit": "m" | "km" | "ft"` (GeoJSON) canonicalize all coordinates to meters (`1.0`, `1000.0`, `0.3048`), yielding `0.000e+00` drift between `columbus_49.csv` (`km`) and `columbus_49_m.csv` (`m`).

---

## 6. Out-of-Spec Non-Goals (Explicit Scope Boundary)

To maintain a clean, zero-FFI pure MoonBit core with unambiguous compatibility guarantees, the following external GIS/econometrics extensions are explicitly outside `v0.1.0` scope:

- Binary GIS container codecs (ESRI Shapefile `.shp/.dbf`, GeoPackage SQLite `.gpkg`, Parquet/GeoParquet);
- Geodetic CRS/datum reprojection engines (PROJ/GDAL ellipsoid transforms — inputs are assumed projected Cartesian coordinates in `m`, `km`, or `ft`);
- Bayesian MCMC / sparse Chebyshev-approximated large-$n$ ($n > 10^4$) SAR/SEM estimators (current exact LU log-det & Francis QR solver targets exact small-to-medium regional panels);
- Multi-scale GWR (`MGWR` back-fitting separate bandwidths per covariate) and spatial panel fixed-effects models;
- Interactive browser tile map servers or desktop GIS GUI plugins.
