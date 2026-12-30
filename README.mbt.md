# `Hibiki2025/pysal` Executable API Examples

- **Package Registry**: [`Hibiki2025/pysal` on mooncakes.io](https://mooncakes.io/docs/Hibiki2025/pysal)
- **Repository**: <https://github.com/Hibiki2025/moonbit-pysal>
- **Install**: `moon add Hibiki2025/pysal@0.2.3` (requires `moonc >= 1.0.0-rc3`, zero external runtime dependencies across `js`, `wasm-gc`, and `native`)

| Domain | Core Public APIs |
|---|---|
| **Spatial Weights & I/O** | `queen_contiguity`, `rook_contiguity`, `grid_queen_weights`, `grid_rook_weights`, `knn_weights`, `distance_band_weights`, `adaptive_kernel_weights`, `weights_higher_order`, `weights_union`, `weights_intersection`, `parse_gal`/`to_gal`, `parse_gwt`/`to_gwt` |
| **ESDA** | `moran_global`, `moran_bivariate`, `moran_local`, `geary_global`, `getis_ord_general_g`, `getis_ord_local`, `join_counts` |
| **Point Patterns** | `ripley_k_l`, `g_function`, `clark_evans`, `kde_2d` |
| **Spatial Econometrics & GWR** | `ols_fit`, `ols_spatial_diagnostics`, `sar_ml`, `sem_ml`, `sdm_ml`, `gwr_fit`, `gwr_select_bandwidth` |
| **Fail-Closed I/O, Audit & Viz** | `decode_strict_text_bytes`, `parse_spatial_csv`, `parse_geojson`, `export_enriched_geojson`, `audit_esda`, `audit_spreg`, `audit_gwr`, `render_spatial_svg`, `render_spatial_html` |

All 8 executable `mbt check` documentation tests below run under `moon test --target {js,wasm-gc,native} [--release] --deny-warn`.

## 1. Fail-Closed Spatial CSV Parsing & Coordinate Unit Invariance (`km` vs `m`)

```mbt check
///|
test "doc: csv parsing and km vs m coordinate unit invariance" {
  let csv_km =
    #|# COORD_UNIT: km
    #|id,x,y,val
    #|A,0.0,0.0,10.0
    #|B,1.0,0.0,11.0
    #|C,0.0,1.0,20.0
    #|D,1.0,1.0,21.0
  let csv_m =
    #|# COORD_UNIT: m
    #|id,x,y,val
    #|A,0.0,0.0,10.0
    #|B,1000.0,0.0,11.0
    #|C,0.0,1000.0,20.0
    #|D,1000.0,1000.0,21.0
  let ds_km = match @pysal.parse_spatial_csv(csv_km) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_m = match @pysal.parse_spatial_csv(csv_m) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(ds_km.len(), 4)
  assert_true((ds_km.points[3].x - ds_m.points[3].x).abs() < 1.0e-12)
  let w_km = match @pysal.distance_band_weights(ds_km.points, 1100.0) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let w_m = match @pysal.distance_band_weights(ds_m.points, 1100.0) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y = match ds_km.column("val") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let m1 = match @pysal.moran_global(y, w_km, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let m2 = match @pysal.moran_global(y, w_m, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true((m1.i_stat - m2.i_stat).abs() < 1.0e-14)
}
```

## 2. Global Moran's I, Local LISA, Geary's C & ESDA Audit Certificate

```mbt check
///|
test "doc: global moran, local lisa identity, geary c, and audit_esda" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y = Array::makei(16, fn(i) { 40.0 - (i / 4 + i % 4).to_double() * 5.0 })
  let moran = match @pysal.moran_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let geary = match @pysal.geary_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(moran.i_stat > 0.65)
  assert_true(geary.c_stat < 0.4)
  assert_true((lisa.global_i_from_local - moran.i_stat).abs() < 1.0e-12)
  let cert = @pysal.audit_esda(y, w, moran, lisa, geary=Some(geary))
  assert_true(cert.certified)
}
```

## 3. Polygon GeoJSON Queen vs Rook Contiguity & Getis-Ord Gi* Hotspots

```mbt check
///|
test "doc: geojson polygon contiguity and getis-ord gi* hotspots" {
  let polys : Array[@pysal.Polygon2D] = []
  let y : Array[Double] = []
  for r = 0; r < 3; r = r + 1 {
    for c = 0; c < 3; c = c + 1 {
      let x0 = c.to_double()
      let y0 = r.to_double()
      polys.push({
        id: "C" + (r * 3 + c).to_string(),
        rings: [
          [
            { x: x0, y: y0, },
            { x: x0 + 1.0, y: y0, },
            { x: x0 + 1.0, y: y0 + 1.0, },
            { x: x0, y: y0 + 1.0, },
            { x: x0, y: y0, },
          ],
        ],
      })
      y.push(
        if r == 0 && c == 0 {
          95.0
        } else if r <= 1 && c <= 1 {
          70.0
        } else {
          10.0
        },
      )
    }
  }
  let wr = match @pysal.rook_contiguity(polys) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wq = match @pysal.queen_contiguity(polys) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wr.nnz(), 24)
  assert_eq(wq.nnz(), 40)
  let gstar = match @pysal.getis_ord_local(y, wq, kind=GiStar) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(gstar.z_scores[0] > 1.5)
}
```

## 4. Binary Join Counts & 2D Point Pattern Statistics (Ripley K/L, Clark-Evans R, KDE)

```mbt check
///|
test "doc: join counts, ripley k/l, clark-evans, and 2d kde" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let bin = Array::makei(16, fn(i) { if i < 8 { 1 } else { 0 } })
  let jc = match @pysal.join_counts(bin, w, permutations=99, seed=7UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true((jc.bb + jc.ww + jc.bw - jc.total_joins).abs() < 1.0e-12)
  let pts : Array[@pysal.Point2D] = []
  for c = 0; c < 4; c = c + 1 {
    let bx = if c % 2 == 0 { 20.0 } else { 80.0 }
    let by = if c / 2 == 0 { 20.0 } else { 80.0 }
    for j = 0; j < 4; j = j + 1 {
      pts.push({
        x: bx + (j % 2).to_double() * 2.0,
        y: by + (j / 2).to_double() * 2.0,
      })
    }
  }
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let rip = match
    @pysal.ripley_k_l(
      pts,
      bbox,
      [5.0, 10.0],
      correction=Isotropic,
      simulations=19,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ce = match @pysal.clark_evans(pts, bbox) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let kde = match @pysal.kde_2d(pts, bbox, 15, 15, rule=Scott) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(
    rip.l_minus_r[0] > 0.0 && ce.r_index < 0.5 && kde.max_density > 0.0,
  )
}
```

## 5. Spatial Econometrics: OLS + LM Diagnostics + SAR ML + SEM ML + SPREG Audit

```mbt check
///|
test "doc: ols, lm diagnostics, sar ml, sem ml, and audit_spreg" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let x : Array[Double] = [
    12.0, 14.5, 18.0, 22.0, 13.5, 15.0, 20.5, 25.0, 17.0, 19.5, 24.0, 29.0, 21.0,
    25.5, 30.0, 34.0,
  ]
  let y : Array[Double] = [
    48.0, 45.0, 39.0, 31.0, 46.0, 43.0, 35.0, 27.0, 38.0, 34.0, 25.0, 19.0, 30.0,
    24.0, 18.0, 14.0,
  ]
  let ols = match @pysal.ols_fit(y, [x], feature_names=["income"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [x], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [x], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [x], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let cert = @pysal.audit_spreg(y, [x], w, ols, lm, sar, sem)
  assert_true(cert.certified)
  assert_true(sar.rho > 0.2 && sar.impacts.length() == 1)
}
```

## 6. Geographically Weighted Regression (GWR) AICc Selection & Offline SVG Rendering

```mbt check
///|
test "doc: gwr aicc bandwidth selection and offline svg rendering" {
  let pts : Array[@pysal.Point2D] = []
  let x1 : Array[Double] = []
  let y : Array[Double] = []
  for r = 0; r < 5; r = r + 1 {
    for c = 0; c < 5; c = c + 1 {
      let idx = r * 5 + c
      pts.push({ x: c.to_double() * 1000.0, y: r.to_double() * 1000.0, })
      let xv = ((idx * 5 + 1) % 9).to_double() - 4.0
      x1.push(xv)
      y.push(10.0 + (-2.0 + c.to_double()) * xv)
    }
  }
  let gwr = match
    @pysal.gwr_select_bandwidth(y, [x1], pts, kernel=Bisquare, mode=AdaptiveKnn) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(gwr.r2 > 0.90)
  let w = match @pysal.knn_weights(pts, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ds : @pysal.SpatialDataset = {
    ids: Array::makei(25, fn(i) { "Z" + i.to_string() }),
    points: pts,
    polygons: [],
    unit: Meters,
    column_names: ["y"],
    columns: Map([("y", y)]),
  }
  let svg = @pysal.render_spatial_svg("GWR Spatial Regime", ds, moran, lisa)
  assert_true(svg.has_prefix("<svg ") && svg.contains("</svg>"))
}
```

## 7. PySAL `.gal`/`.gwt` Codecs, Higher-Order Contiguity & Bivariate Moran's I

```mbt check
///|
test "doc: gal/gwt weights round-trip, higher_order contiguity, and moran_bivariate" {
  let wr = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wr2 = match @pysal.weights_higher_order(wr, 2) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wr2.row_neighbors(0), [2, 5, 8])
  let gal = match @pysal.to_gal(wr) {
    Ok(s) => s
    Err(e) => fail(e.message())
  }
  let (_, wr_rt) = match @pysal.parse_gal(gal) {
    Ok(p) => p
    Err(e) => fail(e.message())
  }
  assert_eq(wr_rt.nnz(), wr.nnz())
  let w = wr_rt.transform_row_standardize()
  let x = Array::makei(16, fn(i) { (i % 4 + i / 4).to_double() * 3.0 })
  let y = Array::makei(16, fn(i) { 40.0 - (i % 4 + i / 4).to_double() * 5.0 })
  let bv = match @pysal.moran_bivariate(x, y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(bv.i_stat < -0.6)
}
```

## 8. Spatial Durbin Model (SDM), GWR Audit Certificate & Enriched GeoJSON Export

```mbt check
///|
test "doc: sdm_ml spillover, audit_gwr, and enriched geojson export" {
  let pts : Array[@pysal.Point2D] = []
  let x1 : Array[Double] = []
  let y : Array[Double] = []
  for r = 0; r < 4; r = r + 1 {
    for c = 0; c < 4; c = c + 1 {
      let idx = r * 4 + c
      pts.push({ x: c.to_double() * 1000.0, y: r.to_double() * 1000.0, })
      let xv = 10.0 + (c * 3 + r * 2).to_double()
      x1.push(xv)
      y.push(60.0 - 1.5 * xv + (idx % 3).to_double())
    }
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let sdm = match @pysal.sdm_ml(y, [x1], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(sdm.impacts.length() == 1)
  let gwr = match
    @pysal.gwr_fit(y, [x1], pts, 2500.0, kernel=Gaussian, mode=FixedDistance) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(@pysal.audit_gwr(y, [x1], pts, gwr).certified)
  let lisa = match @pysal.moran_local(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ds : @pysal.SpatialDataset = {
    ids: Array::makei(16, fn(i) { "Z" + i.to_string() }),
    points: pts,
    polygons: [],
    unit: Meters,
    column_names: ["y"],
    columns: Map([("y", y)]),
  }
  let gj = match @pysal.export_enriched_geojson(ds, lisa=Some(lisa)) {
    Ok(s) => s
    Err(e) => fail(e.message())
  }
  assert_true(gj.contains("\"lisa_cluster\""))
}
```
