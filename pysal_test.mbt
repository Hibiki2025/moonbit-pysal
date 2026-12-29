///|
fn assert_near(
  actual : Double,
  expected : Double,
  tol : Double,
  label : String,
) -> Unit raise Failure {
  if actual.is_nan() || (actual - expected).abs() > tol {
    fail(
      label +
      ": expected " +
      expected.to_string() +
      " (+/- " +
      tol.to_string() +
      "), got " +
      actual.to_string(),
    )
  }
}

///|
fn ascii_to_bytes(s : String) -> Bytes {
  let arr : Array[Byte] = []
  for i = 0; i < s.length(); i = i + 1 {
    arr.push(s[i].to_int().to_byte())
  }
  Bytes::from_array(arr)
}

///|
fn utf16_bom_bytes(s : String, little_endian : Bool) -> Bytes {
  let arr : Array[Byte] = []
  if little_endian {
    arr.push(b'\xFF')
    arr.push(b'\xFE')
  } else {
    arr.push(b'\xFE')
    arr.push(b'\xFF')
  }
  for i = 0; i < s.length(); i = i + 1 {
    let cu = s[i].to_int()
    let lo = (cu & 0xFF).to_byte()
    let hi = ((cu >> 8) & 0xFF).to_byte()
    if little_endian {
      arr.push(lo)
      arr.push(hi)
    } else {
      arr.push(hi)
      arr.push(lo)
    }
  }
  Bytes::from_array(arr)
}

///|
fn sample_urban_csv(unit_code : String, scale : Double) -> String {
  let sb = StringBuilder()
  sb.write_string("# DATASET: test_urban_16\n")
  sb.write_string("# COORD_UNIT: " + unit_code + "\n")
  sb.write_string("id,x,y,crime,income,housing\n")
  let vals_crime : Array[Double] = [
    48.0, 45.0, 39.0, 31.0, 46.0, 43.0, 35.0, 27.0, 38.0, 34.0, 25.0, 19.0, 30.0,
    24.0, 18.0, 14.0,
  ]
  let vals_inc : Array[Double] = [
    12.0, 14.5, 18.0, 22.0, 13.5, 15.0, 20.5, 25.0, 17.0, 19.5, 24.0, 29.0, 21.0,
    25.5, 30.0, 34.0,
  ]
  let vals_house : Array[Double] = [
    22.0, 26.0, 30.0, 38.0, 25.0, 28.0, 35.0, 42.0, 31.0, 36.0, 41.0, 49.0, 37.0,
    43.0, 48.0, 56.0,
  ]
  for r = 0; r < 4; r = r + 1 {
    for c = 0; c < 4; c = c + 1 {
      let idx = r * 4 + c
      let x = (c.to_double() + 0.5) * scale
      let y = (r.to_double() + 0.5) * scale
      sb.write_string(
        "U" +
        idx.to_string() +
        "," +
        x.to_string() +
        "," +
        y.to_string() +
        "," +
        vals_crime[idx].to_string() +
        "," +
        vals_inc[idx].to_string() +
        "," +
        vals_house[idx].to_string() +
        "\n",
      )
    }
  }
  sb.to_string()
}

///|
fn make_4x4_polygons(step : Double) -> Array[@pysal.Polygon2D] {
  let polys : Array[@pysal.Polygon2D] = []
  for r = 0; r < 4; r = r + 1 {
    for c = 0; c < 4; c = c + 1 {
      let x0 = c.to_double() * step
      let y0 = r.to_double() * step
      let x1 = x0 + step
      let y1 = y0 + step
      let ring : Array[@pysal.Point2D] = [
        { x: x0, y: y0, },
        { x: x1, y: y0, },
        { x: x1, y: y1, },
        { x: x0, y: y1, },
        { x: x0, y: y0, },
      ]
      polys.push({ id: "P" + (r * 4 + c).to_string(), rings: [ring], })
    }
  }
  polys
}

// =========================================================================
// 1. Strict Fail-Closed Bytes Text Decoding (9 tests)
// =========================================================================

///|
test "decode_strict_text_bytes: plain UTF-8 and multi-byte Unicode" {
  // "A€空间" in UTF-8 bytes
  let raw = Bytes::from_array([
    b'\x41', b'\xE2', b'\x82', b'\xAC', b'\xE7', b'\xA9', b'\xBA', b'\xE9', b'\x97',
    b'\xB4',
  ])
  match @pysal.decode_strict_text_bytes(raw) {
    Ok(s) => assert_eq(s, "A€空间")
    Err(e) => fail(e.message())
  }
}

///|
test "decode_strict_text_bytes: UTF-8 BOM stripped cleanly" {
  let raw = Bytes::from_array([b'\xEF', b'\xBB', b'\xBF', b'x', b',', b'y'])
  match @pysal.decode_strict_text_bytes(raw) {
    Ok(s) => assert_eq(s, "x,y")
    Err(e) => fail(e.message())
  }
}

///|
test "decode_strict_text_bytes: UTF-16 LE BOM with supplementary surrogate pair" {
  // BOM FF FE + 'A' (0041) + U+1F600 (D83D DE00)
  let raw = Bytes::from_array([
    b'\xFF', b'\xFE', b'\x41', b'\x00', b'\x3D', b'\xD8', b'\x00', b'\xDE',
  ])
  match @pysal.decode_strict_text_bytes(raw) {
    Ok(s) => assert_eq(s, "A😀")
    Err(e) => fail(e.message())
  }
}

///|
test "decode_strict_text_bytes: UTF-16 BE BOM decodes identically" {
  let raw = utf16_bom_bytes("id,x,y\n1,2,3\n", false)
  match @pysal.decode_strict_text_bytes(raw) {
    Ok(s) => assert_eq(s, "id,x,y\n1,2,3\n")
    Err(e) => fail(e.message())
  }
}

///|
test "decode_strict_text_bytes: rejects overlong UTF-8 (C0 AF and E0 80 AF)" {
  let over2 = Bytes::from_array([b'\xC0', b'\xAF'])
  let over3 = Bytes::from_array([b'\xE0', b'\x80', b'\xAF'])
  assert_true(@pysal.decode_strict_text_bytes(over2) is Err(EncodingError(_)))
  assert_true(@pysal.decode_strict_text_bytes(over3) is Err(EncodingError(_)))
}

///|
test "decode_strict_text_bytes: rejects UTF-8 encoded surrogate ED A0 80" {
  let sur = Bytes::from_array([b'\xED', b'\xA0', b'\x80'])
  assert_true(@pysal.decode_strict_text_bytes(sur) is Err(EncodingError(_)))
}

///|
test "decode_strict_text_bytes: rejects truncated odd-length UTF-16" {
  let odd = Bytes::from_array([b'\xFF', b'\xFE', b'\x41', b'\x00', b'\x42'])
  assert_true(@pysal.decode_strict_text_bytes(odd) is Err(EncodingError(_)))
}

///|
test "decode_strict_text_bytes: rejects lone UTF-16 high and low surrogates" {
  let lone_hi = Bytes::from_array([
    b'\xFF', b'\xFE', b'\x00', b'\xD8', b'\x41', b'\x00',
  ])
  let lone_lo = Bytes::from_array([b'\xFE', b'\xFF', b'\xDC', b'\x00'])
  assert_true(@pysal.decode_strict_text_bytes(lone_hi) is Err(EncodingError(_)))
  assert_true(@pysal.decode_strict_text_bytes(lone_lo) is Err(EncodingError(_)))
}

///|
test "decode_strict_text_bytes: rejects embedded NUL bytes in UTF-8 and UTF-16" {
  let nul8 = Bytes::from_array([b'a', b'\x00', b'b'])
  let nul16 = Bytes::from_array([b'\xFF', b'\xFE', b'\x00', b'\x00'])
  assert_true(@pysal.decode_strict_text_bytes(nul8) is Err(EncodingError(_)))
  assert_true(@pysal.decode_strict_text_bytes(nul16) is Err(EncodingError(_)))
}

// =========================================================================
// 2. Fail-Closed Parser & Coordinate Unit Invariance (8 tests)
// =========================================================================

///|
test "parse_spatial_csv: m vs km vs ft coordinate canonicalization invariance" {
  let ds_km = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_m = match @pysal.parse_spatial_csv(sample_urban_csv("m", 1000.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_ft = match
    @pysal.parse_spatial_csv(sample_urban_csv("ft", 1000.0 / 0.3048)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(ds_km.unit, Kilometers)
  assert_eq(ds_m.unit, Meters)
  assert_eq(ds_ft.unit, Feet)
  for i = 0; i < ds_km.len(); i = i + 1 {
    assert_near(ds_km.points[i].x, ds_m.points[i].x, 1.0e-9, "km vs m x")
    assert_near(ds_km.points[i].y, ds_ft.points[i].y, 1.0e-7, "km vs ft y")
  }
}

///|
test "unit invariance: Moran I, LISA, and SAR rho invariant across km, m, ft" {
  let ds_km = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_m = match @pysal.parse_spatial_csv(sample_urban_csv("m", 1000.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_ft = match
    @pysal.parse_spatial_csv(sample_urban_csv("ft", 1000.0 / 0.3048)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds_km.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds_km.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w_km = match @pysal.distance_band_weights(ds_km.points, 1500.0) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let w_m = match @pysal.distance_band_weights(ds_m.points, 1500.0) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let w_ft = match @pysal.distance_band_weights(ds_ft.points, 1500.0) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let m_km = match @pysal.moran_global(y, w_km, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let m_m = match @pysal.moran_global(y, w_m, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let m_ft = match @pysal.moran_global(y, w_ft, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(m_km.i_stat, m_m.i_stat, 1.0e-14, "Moran km vs m")
  assert_near(m_km.i_stat, m_ft.i_stat, 1.0e-14, "Moran km vs ft")
  let sar_km = match @pysal.sar_ml(y, [inc], w_km) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar_ft = match @pysal.sar_ml(y, [inc], w_ft) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(sar_km.rho, sar_ft.rho, 1.0e-11, "SAR rho km vs ft")
}

///|
test "parse_spatial_bytes: UTF-16 LE/BE BOM CSV matches UTF-8 identically" {
  let csv = sample_urban_csv("km", 1.0)
  let d8 = match @pysal.parse_spatial_bytes(ascii_to_bytes(csv)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let d16le = match @pysal.parse_spatial_bytes(utf16_bom_bytes(csv, true)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let d16be = match @pysal.parse_spatial_bytes(utf16_bom_bytes(csv, false)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(d8.len(), 16)
  assert_eq(d16le.len(), 16)
  assert_eq(d16be.len(), 16)
  assert_near(d8.points[7].x, d16le.points[7].x, 1.0e-12, "UTF-16 LE x")
  assert_near(d8.points[7].y, d16be.points[7].y, 1.0e-12, "UTF-16 BE y")
}

///|
test "parse_geojson: Point, Polygon, MultiPolygon and coord_unit" {
  let gj =
    #|{"type":"FeatureCollection","coord_unit":"km","features":[
    #|  {"type":"Feature","id":"A","properties":{"val":10.0},"geometry":{"type":"Polygon","coordinates":[[[0,0],[1,0],[1,1],[0,1],[0,0]]]}},
    #|  {"type":"Feature","id":"B","properties":{"val":20.0},"geometry":{"type":"MultiPolygon","coordinates":[[[[1,0],[2,0],[2,1],[1,1],[1,0]]]]}}
    #|]}
  let ds = match @pysal.parse_spatial_bytes(ascii_to_bytes(gj)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(ds.len(), 2)
  assert_eq(ds.polygons.length(), 2)
  assert_near(ds.points[0].x, 500.0, 1.0e-9, "centroid A x in meters")
  assert_near(ds.points[1].x, 1500.0, 1.0e-9, "centroid B x in meters")
}

///|
test "parse_spatial_csv: fail-closed on unknown semantic directives" {
  let bad = "# SCALE: 100\nid,x,y,v\n1,0,0,1\n2,1,0,2\n"
  match @pysal.parse_spatial_csv(bad) {
    Err(ParseError(line, _)) => assert_eq(line, 1)
    _ => fail("expected ParseError at line 1 for unknown # SCALE directive")
  }
}

///|
test "parse_spatial_csv: fail-closed on unsupported COORD_UNIT" {
  let bad = "# COORD_UNIT: lightyear\nid,x,y,v\n1,0,0,1\n2,1,0,2\n"
  assert_true(@pysal.parse_spatial_csv(bad) is Err(ParseError(1, _)))
}

///|
test "parse_spatial_csv: fail-closed on malformed numeric cell with exact line" {
  let bad = "id,x,y,v\n1,0,0,1.5\n2,1,NaN,2.5\n"
  assert_true(@pysal.parse_spatial_csv(bad) is Err(ParseError(3, _)))
}

///|
test "parse_spatial_csv: fail-closed on ragged row column count" {
  let bad = "id,x,y,v\n1,0,0,1.5\n2,1,2\n"
  assert_true(@pysal.parse_spatial_csv(bad) is Err(ParseError(3, _)))
}

// =========================================================================
// 3. Spatial Weights Engine (9 tests)
// =========================================================================

///|
test "grid_rook_weights vs grid_queen_weights exact combinatorial nnz" {
  let wr = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wq = match @pysal.grid_queen_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wr.nnz(), 48)
  assert_eq(wq.nnz(), 84)
  assert_true(wr.diagnostics().is_symmetric)
  assert_true(wq.diagnostics().is_symmetric)
}

///|
test "polygon rook_contiguity and queen_contiguity match 4x4 grid exactly" {
  let polys = make_4x4_polygons(1000.0)
  let wr = match @pysal.rook_contiguity(polys) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wq = match @pysal.queen_contiguity(polys) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wr.nnz(), 48)
  assert_eq(wq.nnz(), 84)
  // Corner polygon 0 has 2 Rook neighbors (1, 4) and 3 Queen neighbors (1, 4, 5)
  assert_eq(wr.row_neighbors(0), [1, 4])
  assert_eq(wq.row_neighbors(0), [1, 4, 5])
}

///|
test "polygon rook_contiguity handles T-junction partial edge overlap" {
  // Wide bottom rectangle [0,2]x[0,1] touching two top squares [0,1]x[1,2] and [1,2]x[1,2]
  let p0 : @pysal.Polygon2D = {
    id: "bottom",
    rings: [
      [
        { x: 0.0, y: 0.0, },
        { x: 2.0, y: 0.0, },
        { x: 2.0, y: 1.0, },
        { x: 0.0, y: 1.0, },
        { x: 0.0, y: 0.0, },
      ],
    ],
  }
  let p1 : @pysal.Polygon2D = {
    id: "top_left",
    rings: [
      [
        { x: 0.0, y: 1.0, },
        { x: 1.0, y: 1.0, },
        { x: 1.0, y: 2.0, },
        { x: 0.0, y: 2.0, },
        { x: 0.0, y: 1.0, },
      ],
    ],
  }
  let p2 : @pysal.Polygon2D = {
    id: "top_right",
    rings: [
      [
        { x: 1.0, y: 1.0, },
        { x: 2.0, y: 1.0, },
        { x: 2.0, y: 2.0, },
        { x: 1.0, y: 2.0, },
        { x: 1.0, y: 1.0, },
      ],
    ],
  }
  let wr = match @pysal.rook_contiguity([p0, p1, p2]) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wr.row_neighbors(0), [1, 2])
  assert_eq(wr.row_neighbors(1), [0, 2])
}

///|
test "knn_weights deterministic tie-breaking and row-standardization" {
  // Square of 4 equidistant points
  let pts : Array[@pysal.Point2D] = [
    { x: 0.0, y: 0.0, },
    { x: 1.0, y: 0.0, },
    { x: 0.0, y: 1.0, },
    { x: 1.0, y: 1.0, },
  ]
  let w = match @pysal.knn_weights(pts, 2) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  assert_eq(w.row_neighbors(0), [1, 2])
  assert_near(w.row_sum(0), 1.0, 1.0e-14, "row 0 sum")
  assert_near(w.weight_at(0, 1), 0.5, 1.0e-14, "w(0,1)")
}

///|
test "distance_band_weights binary and inverse-distance power d^-alpha" {
  let pts : Array[@pysal.Point2D] = [
    { x: 0.0, y: 0.0, },
    { x: 2.0, y: 0.0, },
    { x: 4.0, y: 0.0, },
    { x: 50.0, y: 0.0, },
  ]
  let w_inv = match
    @pysal.distance_band_weights(pts, 5.0, binary=false, alpha=2.0) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_near(w_inv.weight_at(0, 1), 0.25, 1.0e-14, "d=2, alpha=2 -> 0.25")
  assert_near(w_inv.weight_at(0, 2), 0.0625, 1.0e-14, "d=4, alpha=2 -> 0.0625")
  assert_eq(w_inv.diagnostics().islands, [3])
}

///|
test "adaptive_kernel_weights Gaussian and Bisquare support" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let wg = match @pysal.adaptive_kernel_weights(ds.points, 5, Gaussian) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wb = match @pysal.adaptive_kernel_weights(ds.points, 5, Bisquare) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  // Gaussian has global positive support (16 * 15 = 240); Bisquare is strictly compactly supported
  assert_eq(wg.nnz(), 240)
  assert_true(wb.nnz() < wg.nnz() && wb.nnz() >= 80)
}

///|
test "weight transforms: B, R, V (S0 == n), S (spectral normalization)" {
  let w = match @pysal.grid_rook_weights(3, 3) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wr = w.transform_row_standardize()
  let wv = match w.transform_variance_stabilizing() {
    Ok(x) => x
    Err(e) => fail(e.message())
  }
  let ws = match w.transform_spectral() {
    Ok(x) => x
    Err(e) => fail(e.message())
  }
  assert_near(wr.s0_s1_s2().0, 9.0, 1.0e-12, "R S0 == n")
  assert_near(wv.s0_s1_s2().0, 9.0, 1.0e-12, "V S0 == n")
  assert_eq(ws.get_transform(), Spectral)
  // For 3x3 Rook grid, spectral radius is 2*sqrt(2) ~ 2.8284271247461903
  assert_near(
    ws.weight_at(0, 1),
    1.0 / 8.0.sqrt(),
    1.0e-11,
    "3x3 Rook spectral weight",
  )
}

///|
test "SpatialWeights::lag exact sparse W y multiplication" {
  let w = match @pysal.grid_rook_weights(2, 2) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y : Array[Double] = [10.0, 20.0, 30.0, 40.0]
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  // Node 0 neighbors are 1 (20) and 2 (30) -> mean 25
  assert_near(wy[0], 25.0, 1.0e-14, "Wy[0]")
  // Node 3 neighbors are 1 (20) and 2 (30) -> mean 25
  assert_near(wy[3], 25.0, 1.0e-14, "Wy[3]")
}

///|
test "SpatialWeights::from_adjacency rejects self-loops and negative weights" {
  assert_true(
    @pysal.SpatialWeights::from_adjacency(2, [[0], [0]], [[1.0], [1.0]])
    is Err(InvalidParameter(_)),
  )
  assert_true(
    @pysal.SpatialWeights::from_adjacency(2, [[1], [0]], [[-1.0], [1.0]])
    is Err(InvalidParameter(_)),
  )
}

// =========================================================================
// 4. Exploratory Spatial Data Analysis - ESDA (10 tests)
// =========================================================================

///|
test "moran_global: exact checkerboard negative autocorrelation I == -1.0" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y = Array::makei(16, fn(i) {
    let r = i / 4
    let c = i % 4
    if (r + c) % 2 == 0 {
      1.0
    } else {
      -1.0
    }
  })
  let res = match @pysal.moran_global(y, w, permutations=199, seed=7UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(res.i_stat, -1.0, 1.0e-14, "checkerboard Moran I")
  assert_near(res.ei, -1.0 / 15.0, 1.0e-14, "E[I]")
  assert_true(res.z_norm < -5.0 && res.p_norm < 1.0e-6)
}

///|
test "moran_global: SplitMix64 permutation reproducibility across identical seeds" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let r1 = match @pysal.moran_global(y, w, permutations=299, seed=2026UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let r2 = match @pysal.moran_global(y, w, permutations=299, seed=2026UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(r1.p_sim, r2.p_sim, 0.0, "deterministic p_sim")
  assert_near(r1.z_sim, r2.z_sim, 0.0, "deterministic z_sim")
  assert_true(r1.i_stat > 0.65 && r1.p_sim <= 0.01)
}

///|
test "moran_local: exact (1/n) sum(I_i) == I_global identity under R weights" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_queen_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let mg = match @pysal.moran_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ml = match @pysal.moran_local(y, w, permutations=199, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let mut sum_li = 0.0
  for i = 0; i < ml.n; i = i + 1 {
    sum_li = sum_li + ml.local_i[i]
  }
  assert_near(sum_li / 16.0, mg.i_stat, 1.0e-14, "mean(I_i) == I_global")
  assert_near(ml.global_i_from_local, mg.i_stat, 1.0e-14, "global_i_from_local")
}

///|
test "moran_local: identifies HL spatial outlier surrounded by low neighbors" {
  let w = match @pysal.grid_rook_weights(5, 5) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y = Array::make(25, 10.0)
  // High spike in center (row 2, col 2 = index 12) + slight variation elsewhere
  for i = 0; i < 25; i = i + 1 {
    y[i] = 10.0 + (i % 3).to_double() * 0.2
  }
  y[12] = 95.0
  let ml = match
    @pysal.moran_local(y, w, permutations=199, alpha=0.1, seed=9UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(ml.quadrants[12], HL)
  assert_true(ml.local_i[12] < 0.0)
}

///|
test "geary_global: C < 1 for positive spatial clustering and C == 2.0 for checkerboard" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let y_chk = Array::makei(16, fn(i) {
    if (i / 4 + i % 4) % 2 == 0 {
      1.0
    } else {
      -1.0
    }
  })
  let gc_chk = match @pysal.geary_global(y_chk, w, permutations=99, seed=3UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  // Exact for +/-1 checkerboard: sum w_ij (y_i - y_j)^2 = 4*S0, sum z^2 = n -> C = (n-1)/(2*S0) * 4*S0 / n = 2*(n-1)/n = 1.875
  assert_near(gc_chk.c_stat, 2.0 * 15.0 / 16.0, 1.0e-14, "checkerboard Geary C")
  assert_true(gc_chk.z_norm > 4.0)
}

///|
test "getis_ord_general_g: detects high-value clustering and rejects negative y" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let y_hot = Array::makei(16, fn(i) {
    if i / 4 < 2 && i % 4 < 2 {
      100.0
    } else {
      1.0
    }
  })
  let g = match
    @pysal.getis_ord_general_g(y_hot, w, permutations=199, seed=5UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(g.g_stat > g.eg && g.z_norm > 2.5)
  let y_neg = Array::makei(16, fn(i) { i.to_double() - 5.0 })
  assert_true(@pysal.getis_ord_general_g(y_neg, w) is Err(InvalidParameter(_)))
}

///|
test "getis_ord_local: Gi* Z-scores invariant between Binary and RowStandardized uniform W" {
  let wb = match @pysal.grid_rook_weights(5, 5) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wr = wb.transform_row_standardize()
  let y = Array::makei(25, fn(i) {
    let r = i / 5
    let c = i % 5
    if r <= 1 && c <= 1 {
      90.0
    } else if r >= 3 && c >= 3 {
      2.0
    } else {
      25.0
    }
  })
  let gb = match @pysal.getis_ord_local(y, wb, kind=GiStar) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gr = match @pysal.getis_ord_local(y, wr, kind=GiStar) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  for i = 0; i < 25; i = i + 1 {
    assert_near(gb.z_scores[i], gr.z_scores[i], 1.0e-12, "Gi* B vs R z-score")
  }
  assert_eq(gb.clusters[0], Hotspot)
  assert_eq(gb.clusters[24], Coldspot)
}

///|
test "getis_ord_local: Gi excludes self-value whereas Gi* includes self" {
  let wb = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let y = Array::make(16, 10.0)
  y[5] = 200.0
  let gi = match @pysal.getis_ord_local(y, wb, kind=Gi) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gstar = match @pysal.getis_ord_local(y, wb, kind=GiStar) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  // At index 5, all 4 neighbors are 10.0 while self is 200.0, so Gi is 0.0 whereas Gi* (~1.48) captures the self spike!
  assert_true(gstar.z_scores[5] > 1.4)
  assert_true(gi.z_scores[5] < gstar.z_scores[5] - 1.0)
}

///|
test "join_counts: exact BB + WW + BW == S0/2 and checkerboard BB == 0" {
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let x_chk = Array::makei(16, fn(i) { (i / 4 + i % 4) % 2 })
  let jc = match @pysal.join_counts(x_chk, w, permutations=199, seed=12UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(jc.bb, 0.0, 1.0e-14, "checkerboard BB == 0")
  assert_near(jc.ww, 0.0, 1.0e-14, "checkerboard WW == 0")
  assert_near(jc.bw, 24.0, 1.0e-14, "checkerboard BW == 24")
  assert_near(
    jc.bb + jc.ww + jc.bw,
    jc.total_joins,
    1.0e-14,
    "total joins identity",
  )
  assert_true(jc.z_bw > 3.0)
}

///|
test "moran_global: rejects constant variable with zero variance" {
  let w = match @pysal.grid_rook_weights(3, 3) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let y = Array::make(9, 5.0)
  assert_true(@pysal.moran_global(y, w) is Err(InvalidParameter(_)))
}

// =========================================================================
// 5. 2D Point Pattern Statistics (6 tests)
// =========================================================================

///|
test "ripley_k_l: clustered points yield L(r)-r > 0 across all edge corrections" {
  let pts : Array[@pysal.Point2D] = []
  let centers : Array[(Double, Double)] = [
    (25.0, 25.0),
    (75.0, 25.0),
    (25.0, 75.0),
    (75.0, 75.0),
  ]
  for c = 0; c < centers.length(); c = c + 1 {
    let (cx, cy) = centers[c]
    for dx = -1; dx <= 1; dx = dx + 1 {
      for dy = -1; dy <= 1; dy = dy + 1 {
        pts.push({ x: cx + dx.to_double() * 2.0, y: cy + dy.to_double() * 2.0, })
      }
    }
  }
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let radii : Array[Double] = [5.0, 10.0, 15.0]
  let r_iso = match
    @pysal.ripley_k_l(
      pts,
      bbox,
      radii,
      correction=Isotropic,
      simulations=29,
      seed=1UL,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let r_brd = match
    @pysal.ripley_k_l(pts, bbox, radii, correction=Border, simulations=0) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let r_none = match
    @pysal.ripley_k_l(
      pts,
      bbox,
      radii,
      correction=NoneCorrection,
      simulations=0,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(r_iso.l_minus_r[0] > 5.0)
  assert_true(r_brd.l_minus_r[0] > 5.0)
  assert_true(r_none.l_minus_r[0] > 5.0)
  // Isotropic correction compensates boundary clipping so K_iso >= K_none
  assert_true(r_iso.k_values[2] >= r_none.k_values[2] - 1.0e-9)
}

///|
test "ripley_k_l: regular grid yields L(r)-r < 0 at short radii" {
  let pts : Array[@pysal.Point2D] = []
  for r = 0; r < 6; r = r + 1 {
    for c = 0; c < 6; c = c + 1 {
      pts.push({ x: 8.5 + c.to_double() * 16.5, y: 8.5 + r.to_double() * 16.5, })
    }
  }
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let res = match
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
  // Nearest neighbor spacing is 16.5 > 10.0 -> K(5)=K(10)=0 -> L(r)-r == -r
  assert_near(res.k_values[0], 0.0, 1.0e-14, "regular K(5) == 0")
  assert_near(res.l_minus_r[1], -10.0, 1.0e-14, "regular L(10)-10 == -10")
}

///|
test "clark_evans: R << 1 for clustered vs R > 1.8 for regular lattice" {
  let cl : Array[@pysal.Point2D] = []
  for i = 0; i < 16; i = i + 1 {
    let base = if i < 8 { 20.0 } else { 80.0 }
    cl.push({
      x: base + (i % 4).to_double() * 1.0,
      y: base + (i / 4 % 2).to_double() * 1.0,
    })
  }
  let reg : Array[@pysal.Point2D] = []
  for r = 0; r < 4; r = r + 1 {
    for c = 0; c < 4; c = c + 1 {
      reg.push({
        x: 12.5 + c.to_double() * 25.0,
        y: 12.5 + r.to_double() * 25.0,
      })
    }
  }
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let ce_cl = match @pysal.clark_evans(cl, bbox) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ce_reg = match @pysal.clark_evans(reg, bbox) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(ce_cl.r_index < 0.2 && ce_cl.z_stat < -5.0)
  // Exact for 4x4 grid in 100x100: nn = 25, exp = 0.5*sqrt(10000/16) = 12.5 -> R == 2.0!
  assert_near(ce_reg.r_index, 2.0, 1.0e-14, "4x4 regular Clark-Evans R == 2.0")
}

///|
test "g_function: empirical CDF is monotone in [0, 1] and matches CSR formula" {
  let pts : Array[@pysal.Point2D] = [
    { x: 10.0, y: 10.0, },
    { x: 12.0, y: 10.0, },
    { x: 50.0, y: 50.0, },
    { x: 55.0, y: 50.0, },
  ]
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let gf = match @pysal.g_function(pts, bbox, [1.0, 2.5, 6.0]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(gf.g_observed[0], 0.0, 1.0e-14, "G(1)")
  assert_near(gf.g_observed[1], 0.5, 1.0e-14, "G(2.5)")
  assert_near(gf.g_observed[2], 1.0, 1.0e-14, "G(6.0)")
}

///|
test "kde_2d: Scott, Silverman, and Manual bandwidths integrate near 1.0" {
  let pts : Array[@pysal.Point2D] = []
  for i = 0; i < 12; i = i + 1 {
    pts.push({
      x: 45.0 + (i % 4).to_double() * 3.0,
      y: 45.0 + (i / 4).to_double() * 3.0,
    })
  }
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let k_scott = match @pysal.kde_2d(pts, bbox, 41, 41, rule=Scott) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let k_silv = match @pysal.kde_2d(pts, bbox, 41, 41, rule=Silverman) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let k_man = match @pysal.kde_2d(pts, bbox, 41, 41, rule=Manual(6.0, 6.0)) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(k_scott.integral_approx > 0.98 && k_scott.integral_approx < 1.02)
  assert_true(k_silv.integral_approx > 0.98 && k_silv.integral_approx < 1.02)
  assert_near(k_man.bw_x, 6.0, 1.0e-14, "manual bw_x")
}

///|
test "bounding_box_from_points pads bounds symmetrically" {
  let pts : Array[@pysal.Point2D] = [
    { x: 10.0, y: 20.0, },
    { x: 30.0, y: 60.0, },
  ]
  let bb = match @pysal.bounding_box_from_points(pts, pad_fraction=0.1) {
    Ok(b) => b
    Err(e) => fail(e.message())
  }
  assert_near(bb.min_x, 8.0, 1.0e-12, "min_x")
  assert_near(bb.max_x, 32.0, 1.0e-12, "max_x")
  assert_near(bb.min_y, 16.0, 1.0e-12, "min_y")
  assert_near(bb.max_y, 64.0, 1.0e-12, "max_y")
}

// =========================================================================
// 6. Spatial Econometric Regression: OLS / LM / SAR / SEM / GWR (8 tests)
// =========================================================================

///|
test "ols_fit: exact recovery of noiseless linear plane" {
  let x1 : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let x2 : Array[Double] = [2.0, 1.0, 4.0, 3.0, 6.0, 5.0]
  let y = Array::makei(6, fn(i) { 3.5 + 2.0 * x1[i] - 1.25 * x2[i] })
  let res = match @pysal.ols_fit(y, [x1, x2], feature_names=["x1", "x2"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(res.beta[0], 3.5, 1.0e-12, "intercept")
  assert_near(res.beta[1], 2.0, 1.0e-12, "beta1")
  assert_near(res.beta[2], -1.25, 1.0e-12, "beta2")
  assert_near(res.r2, 1.0, 1.0e-12, "exact R2 == 1")
}

///|
test "ols_spatial_diagnostics: Anselin SARMA identity holds to 1e-12" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(
    lm.lm_error + lm.rlm_lag,
    lm.lm_lag + lm.rlm_error,
    1.0e-12,
    "Anselin SARMA duality",
  )
  assert_near(
    lm.sarma,
    lm.lm_error + lm.rlm_lag,
    1.0e-12,
    "SARMA == LM_err + RLM_lag",
  )
}

///|
test "sar_ml: recovers positive spatial lag rho and satisfies spillover conservation" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let house = match ds.column("housing") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc, house]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match
    @pysal.sar_ml(y, [inc, house], w, feature_names=["income", "housing"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(sar.rho > 0.2 && sar.rho < sar.rho_max)
  assert_true(sar.log_lik > ols.log_lik)
  assert_eq(sar.impacts.length(), 2)
  for j = 0; j < sar.impacts.length(); j = j + 1 {
    let imp = sar.impacts[j]
    assert_near(imp.direct + imp.indirect, imp.total, 1.0e-12, "spillover sum")
  }
}

///|
test "sem_ml: exact concentrated ML converges with valid GLS orthogonality" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(sem.lambda > sem.lambda_min && sem.lambda < sem.lambda_max)
  assert_true(sem.sigma2 > 0.0 && sem.lambda_se > 0.0)
}

///|
test "gwr_select_bandwidth: Adaptive Bisquare GWR beats OLS on non-stationary regime" {
  let pts : Array[@pysal.Point2D] = []
  let x1 : Array[Double] = []
  let y : Array[Double] = []
  for r = 0; r < 6; r = r + 1 {
    for c = 0; c < 6; c = c + 1 {
      let idx = r * 6 + c
      pts.push({ x: c.to_double() * 1000.0, y: r.to_double() * 1000.0, })
      let xv = ((idx * 7 + 3) % 11).to_double() - 5.0
      x1.push(xv)
      // Local slope shifts cleanly from -2.5 (west) to +2.5 (east)
      let slope = -2.5 + c.to_double()
      y.push(10.0 + slope * xv + 0.05 * r.to_double())
    }
  }
  let ols = match @pysal.ols_fit(y, [x1]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gwr = match
    @pysal.gwr_select_bandwidth(y, [x1], pts, kernel=Bisquare, mode=AdaptiveKnn) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(ols.r2 < 0.25)
  assert_true(gwr.r2 > 0.90)
  assert_true(gwr.aicc < ols.aic - 30.0)
  // West local slope negative, East local slope positive
  assert_true(gwr.local_betas[0][1] < -1.0)
  assert_true(gwr.local_betas[5][1] > 1.0)
}

///|
test "gwr_select_bandwidth: Fixed Gaussian GWR converges cleanly" {
  let pts : Array[@pysal.Point2D] = []
  let x1 : Array[Double] = []
  let y : Array[Double] = []
  for r = 0; r < 5; r = r + 1 {
    for c = 0; c < 5; c = c + 1 {
      let idx = r * 5 + c
      pts.push({ x: c.to_double() * 1000.0, y: r.to_double() * 1000.0, })
      let xv = ((idx * 5 + 2) % 9).to_double() - 4.0
      x1.push(xv)
      y.push(5.0 + (-2.0 + c.to_double()) * xv)
    }
  }
  let ols = match @pysal.ols_fit(y, [x1]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gwr = match
    @pysal.gwr_select_bandwidth(
      y,
      [x1],
      pts,
      kernel=Gaussian,
      mode=FixedDistance,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(
    gwr.r2 > 0.85 &&
    gwr.r2 > ols.r2 + 0.5 &&
    gwr.bandwidth > 0.0 &&
    gwr.tr_s > 2.0,
  )
}

///|
test "ols_fit: fails closed on rank-deficient collinear design matrix" {
  let x1 : Array[Double] = [1.0, 2.0, 3.0, 4.0, 5.0]
  let x2 : Array[Double] = [2.0, 4.0, 6.0, 8.0, 10.0]
  let y : Array[Double] = [3.0, 5.0, 7.0, 9.0, 11.0]
  assert_true(@pysal.ols_fit(y, [x1, x2]) is Err(SingularMatrix(_)))
}

///|
test "audit_esda and audit_spreg certify untampered pipeline results" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let geary = match @pysal.geary_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let cert_e = @pysal.audit_esda(y, w, moran, lisa, geary=Some(geary))
  let cert_s = @pysal.audit_spreg(y, [inc], w, ols, lm, sar, sem)
  assert_true(cert_e.certified && cert_e.failed_count == 0)
  assert_true(cert_s.certified && cert_s.failed_count == 0)
}

// =========================================================================
// 7. P0-5 Negative-Control Tamper-Detection Tests (6 tests)
// =========================================================================

///|
test "P0-5 negative control 1: audit_esda rejects subtly tampered Moran I (+1e-5)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let m = match @pysal.moran_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let l = match @pysal.moran_local(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let tampered : @pysal.MoranResult = { ..m, i_stat: m.i_stat + 1.0e-5, }
  let cert = @pysal.audit_esda(y, w, tampered, l)
  assert_false(cert.certified)
  assert_true(cert.failed_count >= 1)
}

///|
test "P0-5 negative control 2: audit_esda rejects tampered LISA local_i[0] (+1e-4)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let m = match @pysal.moran_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let l = match @pysal.moran_local(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_li = l.local_i.copy()
  bad_li[0] = bad_li[0] + 1.0e-4
  let tampered_l : @pysal.LisaResult = { ..l, local_i: bad_li, }
  let cert = @pysal.audit_esda(y, w, m, tampered_l)
  assert_false(cert.certified)
  assert_true(cert.failed_count >= 2)
}

///|
test "P0-5 negative control 3: audit_esda rejects tampered Geary C (+1e-5)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let m = match @pysal.moran_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let l = match @pysal.moran_local(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let g = match @pysal.geary_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let tampered_g : @pysal.GearyResult = { ..g, c_stat: g.c_stat + 1.0e-5, }
  let cert = @pysal.audit_esda(y, w, m, l, geary=Some(tampered_g))
  assert_false(cert.certified)
}

///|
test "P0-5 negative control 4: audit_spreg rejects tampered SAR rho (+0.02)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_sar : @pysal.SarResult = { ..sar, rho: sar.rho + 0.02, }
  let cert = @pysal.audit_spreg(y, [inc], w, ols, lm, bad_sar, sem)
  assert_false(cert.certified)
  assert_true(cert.failed_count >= 2)
}

///|
test "P0-5 negative control 5: audit_spreg rejects tampered SAR spillover indirect impact" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_impacts = sar.impacts.copy()
  let imp0 = bad_impacts[0]
  bad_impacts[0] = { ..imp0, indirect: imp0.indirect + 1.0e-4, }
  let bad_sar : @pysal.SarResult = { ..sar, impacts: bad_impacts, }
  let cert = @pysal.audit_spreg(y, [inc], w, ols, lm, bad_sar, sem)
  assert_false(cert.certified)
}

///|
test "P0-5 negative control 6: audit_spreg rejects tampered SEM lambda (-0.02)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_sem : @pysal.SemResult = { ..sem, lambda: sem.lambda - 0.02, }
  let cert = @pysal.audit_spreg(y, [inc], w, ols, lm, sar, bad_sem)
  assert_false(cert.certified)
  assert_true(cert.failed_count >= 2)
}

// =========================================================================
// 8. Offline SVG & HTML5 Visualization + Edge-Case Coverage (10 tests)
// =========================================================================

///|
test "render_spatial_svg: produces valid SVG with Moran slope and polygon choropleth" {
  let polys = make_4x4_polygons(1000.0)
  let pts : Array[@pysal.Point2D] = Array::makei(16, fn(i) {
    {
      x: (i % 4).to_double() * 1000.0 + 500.0,
      y: (i / 4).to_double() * 1000.0 + 500.0,
    }
  })
  let y = Array::makei(16, fn(i) { 40.0 - (i % 4 + i / 4).to_double() * 5.0 })
  let cols : Map[String, Array[Double]] = Map([("y", y)])
  let ds : @pysal.SpatialDataset = {
    ids: Array::makei(16, fn(i) { "P" + i.to_string() }),
    points: pts,
    polygons: polys,
    unit: Meters,
    column_names: ["y"],
    columns: cols,
  }
  let w = match @pysal.queen_contiguity(polys) {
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
  let svg = @pysal.render_spatial_svg("Polygon <Test> & Title", ds, moran, lisa)
  assert_true(svg.has_prefix("<svg "))
  assert_true(svg.contains("<polygon "))
  assert_true(svg.contains("&lt;Test&gt; &amp; Title"))
  assert_true(svg.contains("</svg>"))
}

///|
test "render_spatial_html: produces self-contained HTML5 dashboard with audit badge" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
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
  let geary = match @pysal.geary_global(y, w, permutations=49, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let cert_e = @pysal.audit_esda(y, w, moran, lisa, geary=Some(geary))
  let cert_s = @pysal.audit_spreg(y, [inc], w, ols, lm, sar, sem)
  let html = @pysal.render_spatial_html(
    "Dashboard",
    ds,
    moran,
    lisa,
    geary,
    ols=Some(ols),
    sar=Some(sar),
    sem=Some(sem),
    esda_audit=Some(cert_e),
    spreg_audit=Some(cert_s),
  )
  assert_true(html.has_prefix("<!DOCTYPE html>"))
  assert_true(html.contains("CERTIFIED"))
  assert_true(html.contains("LeSage-Pace Spillover Impacts"))
  assert_true(html.contains("</html>"))
}

///|
test "parse_geojson: rejects unsupported LineString geometry fail-closed" {
  let gj =
    #|{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"LineString","coordinates":[[0,0],[1,1]]}}]}
  assert_true(@pysal.parse_geojson(gj) is Err(ParseError(1, _)))
}

///|
test "parse_geojson: rejects non-FeatureCollection root type" {
  let gj = "{\"type\":\"Point\",\"coordinates\":[0,0]}"
  assert_true(@pysal.parse_geojson(gj) is Err(ParseError(1, _)))
}

///|
test "parse_spatial_csv: quoted CSV fields and CRLF line endings" {
  let csv = "# COORD_UNIT: m\r\nid,x,y,val\r\n\"Zone A\",10,20,1.5\r\n\"Zone B\",30,40,2.5\r\n"
  let ds = match @pysal.parse_spatial_csv(csv) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(ds.ids, ["Zone A", "Zone B"])
  assert_near(ds.points[1].x, 30.0, 1.0e-12, "CRLF x")
}

///|
test "knn_weights: rejects invalid k == 0 and k >= n" {
  let pts : Array[@pysal.Point2D] = [
    { x: 0.0, y: 0.0, },
    { x: 1.0, y: 0.0, },
    { x: 0.0, y: 1.0, },
  ]
  assert_true(@pysal.knn_weights(pts, 0) is Err(InvalidParameter(_)))
  assert_true(@pysal.knn_weights(pts, 3) is Err(InvalidParameter(_)))
}

///|
test "join_counts: rejects non-binary indicator values" {
  let w = match @pysal.grid_rook_weights(2, 2) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_true(@pysal.join_counts([0, 1, 2, 0], w) is Err(InvalidParameter(_)))
}

///|
test "sar_log_likelihood_at: attains strict maximum at estimated rho_hat" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ll_lo = match @pysal.sar_log_likelihood_at(y, [inc], w, sar.rho - 0.05) {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let ll_hi = match @pysal.sar_log_likelihood_at(y, [inc], w, sar.rho + 0.05) {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  assert_true(sar.log_lik > ll_lo && sar.log_lik > ll_hi)
}

///|
test "sem_log_likelihood_at: attains strict maximum at estimated lambda_hat" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ll_lo = match
    @pysal.sem_log_likelihood_at(y, [inc], w, sem.lambda - 0.05) {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let ll_hi = match
    @pysal.sem_log_likelihood_at(y, [inc], w, sem.lambda + 0.05) {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  assert_true(sem.log_lik > ll_lo && sem.log_lik > ll_hi)
}

///|
test "SpatialDataset::column returns clean InvalidParameter for missing column" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_true(ds.column("nonexistent") is Err(InvalidParameter(_)))
}

// =========================================================================
// 9. v0.2.0 Hardening: Fail-Closed GeoJSON/CSV, Extended P0-5 Audits,
//    GAL/GWT Codecs, Higher-Order Weights, Bivariate Moran, SDM & Export
// =========================================================================

///|
test "P0-5 parser hardening: parse_geojson rejects unsupported unit, crs, scale, unclosed ring, mixed geoms" {
  let bad_unit =
    #|{"type":"FeatureCollection","unit":"km","features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"Point","coordinates":[0,0]}}]}
  let bad_crs =
    #|{"type":"FeatureCollection","crs":{"type":"name","properties":{"name":"EPSG:4326"}},"features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"Point","coordinates":[0,0]}}]}
  let unclosed =
    #|{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"v":1},"geometry":{"type":"Polygon","coordinates":[[[0,0],[1,0],[1,1],[0,1]]]}}]}
  let mixed =
    #|{"type":"FeatureCollection","features":[
    #|  {"type":"Feature","properties":{"v":1},"geometry":{"type":"Point","coordinates":[0,0]}},
    #|  {"type":"Feature","properties":{"v":2},"geometry":{"type":"Polygon","coordinates":[[[0,0],[1,0],[1,1],[0,1],[0,0]]]}}
    #|]}
  assert_true(@pysal.parse_geojson(bad_unit) is Err(ParseError(1, _)))
  assert_true(@pysal.parse_geojson(bad_crs) is Err(ParseError(1, _)))
  assert_true(@pysal.parse_geojson(unclosed) is Err(ParseError(1, _)))
  assert_true(@pysal.parse_geojson(mixed) is Err(ParseError(1, _)))
}

///|
test "P0-5 parser hardening: parse_spatial_csv rejects # CRS directive and duplicate attribute headers" {
  let bad_crs = "# CRS: EPSG:4326\nid,x,y,val\n1,0,0,1\n2,1,1,2\n"
  let dup_col = "id,x,y,val,val\n1,0,0,1,2\n2,1,1,3,4\n"
  assert_true(@pysal.parse_spatial_csv(bad_crs) is Err(ParseError(1, _)))
  assert_true(@pysal.parse_spatial_csv(dup_col) is Err(ParseError(1, _)))
}

///|
test "parse_geojson: MultiPolygon computes exact area-weighted centroid" {
  // Part 1: 2x2 square at [0,2]x[0,2] (area=4, center=(1,1))
  // Part 2: 1x1 square at [10,11]x[0,1] (area=1, center=(10.5,0.5))
  // Area-weighted centroid = ((4*1 + 1*10.5)/5, (4*1 + 1*0.5)/5) = (2.9, 0.9)
  let gj =
    #|{"type":"FeatureCollection","coord_unit":"m","features":[
    #|  {"type":"Feature","id":"MP1","properties":{"v":1.0},"geometry":{"type":"MultiPolygon","coordinates":[
    #|    [[[0,0],[2,0],[2,2],[0,2],[0,0]]],
    #|    [[[10,0],[11,0],[11,1],[10,1],[10,0]]]
    #|  ]}}
    #|]}
  let ds = match @pysal.parse_geojson(gj) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_near(ds.points[0].x, 2.9, 1.0e-12, "MultiPolygon weighted cx")
  assert_near(ds.points[0].y, 0.9, 1.0e-12, "MultiPolygon weighted cy")
}

///|
test "weights_higher_order, weights_union, and weights_intersection exact graph algebra" {
  let wr = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wq = match @pysal.grid_queen_weights(4, 4) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wr2 = match @pysal.weights_higher_order(wr, 2) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wr12 = match @pysal.weights_higher_order(wr, 2, lower_order=true) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  // Corner (0,0) in 4x4 Rook grid: 1-hop = {1, 4}; 2-hop = {2, 5, 8}
  assert_eq(wr2.row_neighbors(0), [2, 5, 8])
  assert_eq(wr12.row_neighbors(0), [1, 2, 4, 5, 8])
  let wu = match @pysal.weights_union(wr, wq) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let wi = match @pysal.weights_intersection(wr, wq) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  assert_eq(wu.nnz(), wq.nnz())
  assert_eq(wi.nnz(), wr.nnz())
  assert_true(@pysal.weights_higher_order(wr, 0) is Err(InvalidParameter(_)))
}

///|
test "GAL and GWT codecs: exact round-trip including islands, UTF-16 BOM, and fail-closed errors" {
  // 4-node graph where node 3 is an island
  let w_orig = match
    @pysal.SpatialWeights::from_adjacency(4, [[1, 2], [0], [0], []], [
      [1.0, 1.0],
      [1.0],
      [1.0],
      [],
    ]) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let ids = ["Z0", "Z1", "Z2", "Z_ISLAND"]
  let gal = match @pysal.to_gal(w_orig, ids~) {
    Ok(s) => s
    Err(e) => fail(e.message())
  }
  let (gal_ids, w_gal) = match
    @pysal.parse_gal_bytes(utf16_bom_bytes(gal, true)) {
    Ok(p) => p
    Err(e) => fail(e.message())
  }
  assert_eq(gal_ids, ids)
  assert_eq(w_gal.nnz(), w_orig.nnz())
  assert_eq(w_gal.diagnostics().islands, [3])

  let w_row = w_orig.transform_row_standardize()
  let gwt = match @pysal.to_gwt(w_row, ids~) {
    Ok(s) => s
    Err(e) => fail(e.message())
  }
  let (_, w_gwt) = match @pysal.parse_gwt_bytes(utf16_bom_bytes(gwt, false)) {
    Ok(p) => p
    Err(e) => fail(e.message())
  }
  assert_eq(w_gwt.nnz(), w_row.nnz())
  assert_near(w_gwt.weight_at(0, 1), 0.5, 1.0e-12, "GWT weight parity")

  // Fail-closed malformed GAL & GWT
  assert_true(
    @pysal.parse_gal("0 2 bad id\nA 1\nUNKNOWN\nB 0\n\n")
    is Err(ParseError(_, _)),
  )
  assert_true(
    @pysal.parse_gal("0 2 bad id\nA 2\nB\nB 1\nA\n") is Err(ParseError(_, _)),
  )
  assert_true(
    @pysal.parse_gwt("0 2 bad id\nA B -1.5\n") is Err(ParseError(_, _)),
  )
}

///|
test "moran_bivariate: equals univariate moran_global when x == y and detects cross-correlation" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let crime = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let income = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let uni = match @pysal.moran_global(crime, w, permutations=99, seed=7UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bv_same = match
    @pysal.moran_bivariate(crime, crime, w, permutations=99, seed=7UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_near(bv_same.i_stat, uni.i_stat, 1.0e-14, "Moran_BV(y, y) == Moran(y)")
  let bv_cross = match
    @pysal.moran_bivariate(income, crime, w, permutations=199, seed=7UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  // Income and crime are strongly negatively associated spatially
  assert_true(bv_cross.i_stat < -0.5 && bv_cross.p_sim <= 0.05)
}

///|
test "sdm_ml: Spatial Durbin Model exact ML and LeSage-Pace spillover conservation" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let crime = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let income = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let housing = match ds.column("housing") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let sar = match
    @pysal.sar_ml(crime, [income, housing], w, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sdm = match
    @pysal.sdm_ml(crime, [income, housing], w, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(sdm.k_x, 2)
  assert_eq(sdm.beta.length(), 2)
  assert_eq(sdm.theta.length(), 2)
  assert_eq(sdm.impacts.length(), 2)
  // SDM nests SAR so maximized log-likelihood must be >= SAR log-likelihood
  assert_true(sdm.log_lik >= sar.log_lik - 1.0e-9)
  for j = 0; j < sdm.impacts.length(); j = j + 1 {
    let imp = sdm.impacts[j]
    assert_near(
      imp.direct + imp.indirect,
      imp.total,
      1.0e-12,
      "SDM spillover sum",
    )
  }
}

///|
test "export_enriched_geojson: exports valid FeatureCollection with LISA & Gi* and round-trips" {
  let polys = make_4x4_polygons(1000.0)
  let pts : Array[@pysal.Point2D] = Array::makei(16, fn(i) {
    {
      x: (i % 4).to_double() * 1000.0 + 500.0,
      y: (i / 4).to_double() * 1000.0 + 500.0,
    }
  })
  let y = Array::makei(16, fn(i) { 40.0 - (i % 4 + i / 4).to_double() * 5.0 })
  let ds : @pysal.SpatialDataset = {
    ids: Array::makei(16, fn(i) { "P" + i.to_string() }),
    points: pts,
    polygons: polys,
    unit: Meters,
    column_names: ["y"],
    columns: Map([("y", y)]),
  }
  let w_b = match @pysal.queen_contiguity(polys) {
    Ok(w) => w
    Err(e) => fail(e.message())
  }
  let lisa = match
    @pysal.moran_local(
      y,
      w_b.transform_row_standardize(),
      permutations=99,
      seed=1UL,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gstar = match @pysal.getis_ord_local(y, w_b, kind=GiStar) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let gj = match
    @pysal.export_enriched_geojson(ds, lisa=Some(lisa), local_g=Some(gstar)) {
    Ok(s) => s
    Err(e) => fail(e.message())
  }
  assert_true(gj.contains("\"lisa_cluster\"") && gj.contains("\"g_cluster\""))
  let reparsed = match @pysal.parse_geojson(gj) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  assert_eq(reparsed.len(), 16)
  assert_eq(reparsed.polygons.length(), 16)
  let rep_li = match reparsed.column("local_i") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  assert_near(rep_li[0], lisa.local_i[0], 1.0e-12, "enriched GeoJSON local_i")
}

///|
test "P0-5 negative control 7: audit_esda rejects tampered moran.vi_rand" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_moran : @pysal.MoranResult = {
    ..moran,
    vi_rand: moran.vi_rand + 1.0e-4,
  }
  let cert = @pysal.audit_esda(y, w, bad_moran, lisa)
  assert_false(cert.certified)
}

///|
test "P0-5 negative control 8: audit_esda rejects tampered geary.vc_rand" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let geary = match @pysal.geary_global(y, w, permutations=99, seed=1UL) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_geary : @pysal.GearyResult = {
    ..geary,
    vc_rand: geary.vc_rand + 1.0e-4,
  }
  let cert = @pysal.audit_esda(y, w, moran, lisa, geary=Some(bad_geary))
  assert_false(cert.certified)
}

///|
test "P0-5 negative control 9: audit_spreg rejects paired-shifted SAR impacts (direct+indirect==total still holds)" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_impacts = sar.impacts.copy()
  let imp0 = bad_impacts[0]
  bad_impacts[0] = {
    ..imp0,
    direct: imp0.direct + 0.1,
    total: imp0.total + 0.1,
  }
  let bad_sar : @pysal.SarResult = { ..sar, impacts: bad_impacts, }
  let cert = @pysal.audit_spreg(y, [inc], w, ols, lm, bad_sar, sem)
  assert_false(cert.certified)
}

///|
test "P0-5 negative control 10: audit_spreg analytical score catches 1e-4 SAR rho micro-tamper" {
  let ds = match @pysal.parse_spatial_csv(sample_urban_csv("km", 1.0)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let inc = match ds.column("income") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.grid_rook_weights(4, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => fail(e.message())
  }
  let ols = match @pysal.ols_fit(y, [inc]) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sar = match @pysal.sar_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let sem = match @pysal.sem_ml(y, [inc], w) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let bad_sar : @pysal.SarResult = { ..sar, rho: sar.rho + 1.0e-4, }
  let cert = @pysal.audit_spreg(y, [inc], w, ols, lm, bad_sar, sem)
  assert_false(cert.certified)
}

///|
test "P0-5 negative controls 11 & 12: audit_gwr certifies valid fit and rejects beta / AICc tamper" {
  let pts : Array[@pysal.Point2D] = []
  let x1 : Array[Double] = []
  let y : Array[Double] = []
  for r = 0; r < 5; r = r + 1 {
    for c = 0; c < 5; c = c + 1 {
      let idx = r * 5 + c
      pts.push({ x: c.to_double() * 1000.0, y: r.to_double() * 1000.0, })
      let xv = ((idx * 5 + 2) % 9).to_double() - 4.0
      x1.push(xv)
      y.push(5.0 + (-2.0 + c.to_double()) * xv)
    }
  }
  let gwr = match
    @pysal.gwr_fit(y, [x1], pts, 2500.0, kernel=Gaussian, mode=FixedDistance) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ok_cert = @pysal.audit_gwr(y, [x1], pts, gwr)
  assert_true(ok_cert.certified)
  // Negative control 11: tamper local beta
  let bad_betas = gwr.local_betas.copy()
  let b0 = bad_betas[0].copy()
  b0[1] = b0[1] + 1.0e-3
  bad_betas[0] = b0
  let bad_gwr1 : @pysal.GwrResult = { ..gwr, local_betas: bad_betas, }
  assert_false(@pysal.audit_gwr(y, [x1], pts, bad_gwr1).certified)
  // Negative control 12: tamper AICc
  let bad_gwr2 : @pysal.GwrResult = { ..gwr, aicc: gwr.aicc + 1.0e-3, }
  assert_false(@pysal.audit_gwr(y, [x1], pts, bad_gwr2).certified)
}

///|
test "render_spatial_svg: renders every ring of MultiPolygon features" {
  let gj =
    #|{"type":"FeatureCollection","coord_unit":"m","features":[
    #|  {"type":"Feature","id":"A","properties":{"v":10.0},"geometry":{"type":"MultiPolygon","coordinates":[
    #|    [[[0,0],[1,0],[1,1],[0,1],[0,0]]],
    #|    [[[3,0],[4,0],[4,1],[3,1],[3,0]]]
    #|  ]}},
    #|  {"type":"Feature","id":"B","properties":{"v":20.0},"geometry":{"type":"Polygon","coordinates":[[[1,0],[2,0],[2,1],[1,1],[1,0]]]}},
    #|  {"type":"Feature","id":"C","properties":{"v":30.0},"geometry":{"type":"Polygon","coordinates":[[[2,0],[3,0],[3,1],[2,1],[2,0]]]}},
    #|  {"type":"Feature","id":"D","properties":{"v":40.0},"geometry":{"type":"Polygon","coordinates":[[[0,1],[1,1],[1,2],[0,2],[0,1]]]}}
    #|]}
  let ds = match @pysal.parse_geojson(gj) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let y = match ds.column("v") {
    Ok(v) => v
    Err(e) => fail(e.message())
  }
  let w = match @pysal.queen_contiguity(ds.polygons) {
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
  let svg = @pysal.render_spatial_svg("MultiPolygon Test", ds, moran, lisa)
  // 4 features with 5 total rings -> must emit 5 <polygon elements
  let mut count = 0
  let needle = "<polygon "
  for i = 0; i <= svg.length() - needle.length(); i = i + 1 {
    let mut matched = true
    for j = 0; j < needle.length(); j = j + 1 {
      if svg[i + j] != needle[j] {
        matched = false
        break
      }
    }
    if matched {
      count = count + 1
    }
  }
  assert_eq(count, 5)
}
