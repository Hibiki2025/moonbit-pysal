///|
fn run_audit_suite() -> Result[Json, @pysal.PysalError] {
  // 1. Columbus 49-zone (km) + exact meters twin invariance check
  let ds_km = match @pysal.parse_spatial_csv(fixture_columbus_km) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let ds_m = match @pysal.parse_spatial_csv(fixture_columbus_m) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let crime = match ds_km.column("crime") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let income = match ds_km.column("income") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let housing = match ds_km.column("housing") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let high_crime_f = match ds_km.column("high_crime") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let high_crime = Array::makei(high_crime_f.length(), fn(i) {
    if high_crime_f[i] >= 0.5 {
      1
    } else {
      0
    }
  })
  let w_knn4_b = match @pysal.knn_weights(ds_km.points, 4) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w_knn4 = w_knn4_b.transform_row_standardize()
  let w_knn4_m = match @pysal.knn_weights(ds_m.points, 4) {
    Ok(w) => w.transform_row_standardize()
    Err(e) => return Err(e)
  }
  let moran_km = match
    @pysal.moran_global(crime, w_knn4, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let moran_m = match
    @pysal.moran_global(crime, w_knn4_m, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let lisa = match
    @pysal.moran_local(crime, w_knn4, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let geary = match
    @pysal.geary_global(crime, w_knn4, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let general_g = match
    @pysal.getis_ord_general_g(crime, w_knn4_b, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let local_g_star = match
    @pysal.getis_ord_local(crime, w_knn4_b, kind=GiStar) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let jc = match
    @pysal.join_counts(high_crime, w_knn4_b, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let ols = match
    @pysal.ols_fit(crime, [income, housing], feature_names=["income", "housing"]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let lm = match
    @pysal.ols_spatial_diagnostics(ols, [income, housing], w_knn4) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sar_km = match
    @pysal.sar_ml(crime, [income, housing], w_knn4, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sar_m = match
    @pysal.sar_ml(crime, [income, housing], w_knn4_m, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sem = match
    @pysal.sem_ml(crime, [income, housing], w_knn4, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let moran_bv = match
    @pysal.moran_bivariate(income, crime, w_knn4, permutations=499, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sdm = match
    @pysal.sdm_ml(crime, [income, housing], w_knn4, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gal_text = match @pysal.to_gal(w_knn4_b, ids=ds_km.ids) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let (_, w_from_gal) = match @pysal.parse_gal(gal_text) {
    Ok(p) => p
    Err(e) => return Err(e)
  }
  let gwt_text = match @pysal.to_gwt(w_knn4, ids=ds_km.ids) {
    Ok(s) => s
    Err(e) => return Err(e)
  }
  let (_, w_from_gwt) = match @pysal.parse_gwt(gwt_text) {
    Ok(p) => p
    Err(e) => return Err(e)
  }
  let esda_cert = @pysal.audit_esda(
    crime,
    w_knn4,
    moran_km,
    lisa,
    geary=Some(geary),
  )
  let spreg_cert = @pysal.audit_spreg(
    crime,
    [income, housing],
    w_knn4,
    ols,
    lm,
    sar_km,
    sem,
  )
  let unit_drift = (moran_km.i_stat - moran_m.i_stat).abs() +
    (sar_km.rho - sar_m.rho).abs() +
    (sar_km.log_lik - sar_m.log_lik).abs()

  // 2. Polygon GeoJSON 4x4 grid Rook vs Queen contiguity
  let ds_poly = match @pysal.parse_geojson(fixture_grid_geojson) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let w_rook = match @pysal.rook_contiguity(ds_poly.polygons) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w_queen = match @pysal.queen_contiguity(ds_poly.polygons) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w_rook_order2 = match @pysal.weights_higher_order(w_rook, 2) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w_poly_union = match @pysal.weights_union(w_rook, w_queen) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w_poly_inter = match @pysal.weights_intersection(w_rook, w_queen) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let poly_density = match ds_poly.column("density") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let poly_moran_rook = match
    @pysal.moran_global(
      poly_density,
      w_rook.transform_row_standardize(),
      permutations=499,
      seed=7UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let poly_moran_queen = match
    @pysal.moran_global(
      poly_density,
      w_queen.transform_row_standardize(),
      permutations=499,
      seed=7UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }

  // 3. Epidemic hotspot 36-zone dataset (LISA + Local Getis-Ord Gi*)
  let ds_epi = match @pysal.parse_spatial_csv(fixture_epidemic) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let epi_cases = match ds_epi.column("cases") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let w_epi_b = match @pysal.distance_band_weights(ds_epi.points, 1500.0) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let epi_gstar = match
    @pysal.getis_ord_local(epi_cases, w_epi_b, kind=GiStar) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let epi_lisa = match
    @pysal.moran_local(
      epi_cases,
      w_epi_b.transform_row_standardize(),
      permutations=499,
      seed=99UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }

  // 4. Clustered vs Regular 2D Point Patterns
  let ds_cl = match @pysal.parse_spatial_csv(fixture_pts_clustered) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let ds_reg = match @pysal.parse_spatial_csv(fixture_pts_regular) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let bbox100 : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let radii : Array[Double] = [5.0, 10.0, 15.0, 20.0, 25.0]
  let rip_cl = match
    @pysal.ripley_k_l(
      ds_cl.points,
      bbox100,
      radii,
      correction=Isotropic,
      simulations=49,
      seed=11UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let rip_reg = match
    @pysal.ripley_k_l(
      ds_reg.points,
      bbox100,
      radii,
      correction=Isotropic,
      simulations=49,
      seed=11UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let ce_cl = match @pysal.clark_evans(ds_cl.points, bbox100) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let ce_reg = match @pysal.clark_evans(ds_reg.points, bbox100) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gfn_cl = match @pysal.g_function(ds_cl.points, bbox100, radii) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let kde_cl = match @pysal.kde_2d(ds_cl.points, bbox100, 16, 16, rule=Scott) {
    Ok(r) => r
    Err(e) => return Err(e)
  }

  // 5. GWR spatial non-stationarity regime vs global OLS
  let ds_gwr = match @pysal.parse_spatial_csv(fixture_gwr_regime) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let gwr_y = match ds_gwr.column("y_resp") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let gwr_x1 = match ds_gwr.column("x1") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let gwr_x2 = match ds_gwr.column("x2") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let gwr_ols = match
    @pysal.ols_fit(gwr_y, [gwr_x1, gwr_x2], feature_names=["x1", "x2"]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gwr_fit_res = match
    @pysal.gwr_select_bandwidth(
      gwr_y,
      [gwr_x1, gwr_x2],
      ds_gwr.points,
      kernel=Bisquare,
      mode=AdaptiveKnn,
      feature_names=["x1", "x2"],
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gwr_fixed = match
    @pysal.gwr_fit(
      gwr_y,
      [gwr_x1, gwr_x2],
      ds_gwr.points,
      4500.0,
      kernel=Gaussian,
      mode=FixedDistance,
      feature_names=["x1", "x2"],
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gwr_fixed_cert = @pysal.audit_gwr(
    gwr_y,
    [gwr_x1, gwr_x2],
    ds_gwr.points,
    gwr_fixed,
  )
  let gwr_adapt_cert = @pysal.audit_gwr(
    gwr_y,
    [gwr_x1, gwr_x2],
    ds_gwr.points,
    gwr_fit_res,
  )

  let root : Map[String, Json] = Map([])
  root.set("schema_version", Json::string("pysal-audit-suite/1.0"))
  root.set(
    "all_certified",
    Json::boolean(
      esda_cert.certified &&
      spreg_cert.certified &&
      gwr_fixed_cert.certified &&
      gwr_adapt_cert.certified,
    ),
  )
  root.set("unit_invariance_drift", Json::number(unit_drift))

  let columbus : Map[String, Json] = Map([])
  columbus.set("weights", w_knn4.diagnostics().to_json_value())
  columbus.set("gal_roundtrip_nnz", Json::number(w_from_gal.nnz().to_double()))
  columbus.set("gwt_roundtrip_s0", Json::number(w_from_gwt.diagnostics().s0))
  columbus.set("moran", moran_km.to_json_value())
  columbus.set("moran_bivariate", moran_bv.to_json_value())
  columbus.set("lisa", lisa.to_json_value())
  columbus.set("geary", geary.to_json_value())
  columbus.set("getis_ord_g", general_g.to_json_value())
  columbus.set("local_g_star", local_g_star.to_json_value())
  columbus.set("join_counts", jc.to_json_value())
  columbus.set("ols", ols.to_json_value())
  columbus.set("lm", lm.to_json_value())
  columbus.set("sar", sar_km.to_json_value())
  columbus.set("sem", sem.to_json_value())
  columbus.set("sdm", sdm.to_json_value())
  columbus.set("audit_esda", esda_cert.to_json_value())
  columbus.set("audit_spreg", spreg_cert.to_json_value())
  root.set("columbus_49", Json::object(columbus))

  let poly_obj : Map[String, Json] = Map([])
  poly_obj.set("rook_diag", w_rook.diagnostics().to_json_value())
  poly_obj.set("queen_diag", w_queen.diagnostics().to_json_value())
  poly_obj.set("rook_order2_nnz", Json::number(w_rook_order2.nnz().to_double()))
  poly_obj.set("union_nnz", Json::number(w_poly_union.nnz().to_double()))
  poly_obj.set("inter_nnz", Json::number(w_poly_inter.nnz().to_double()))
  poly_obj.set("moran_rook", poly_moran_rook.to_json_value())
  poly_obj.set("moran_queen", poly_moran_queen.to_json_value())
  root.set("grid_polygons", Json::object(poly_obj))

  let epi_obj : Map[String, Json] = Map([])
  epi_obj.set("local_g_star", epi_gstar.to_json_value())
  epi_obj.set("lisa", epi_lisa.to_json_value())
  root.set("epidemic_hotspot", Json::object(epi_obj))

  let pp_obj : Map[String, Json] = Map([])
  pp_obj.set("ripley_clustered", rip_cl.to_json_value())
  pp_obj.set("ripley_regular", rip_reg.to_json_value())
  pp_obj.set("clark_evans_clustered", ce_cl.to_json_value())
  pp_obj.set("clark_evans_regular", ce_reg.to_json_value())
  pp_obj.set("g_function_clustered", gfn_cl.to_json_value())
  pp_obj.set("kde_clustered", kde_cl.to_json_value())
  root.set("point_patterns", Json::object(pp_obj))

  let gwr_obj : Map[String, Json] = Map([])
  gwr_obj.set("ols_baseline", gwr_ols.to_json_value())
  gwr_obj.set("gwr_adaptive_aicc", gwr_fit_res.to_json_value())
  gwr_obj.set("gwr_fixed_gaussian", gwr_fixed.to_json_value())
  gwr_obj.set("audit_gwr_fixed", gwr_fixed_cert.to_json_value())
  gwr_obj.set("audit_gwr_adaptive", gwr_adapt_cert.to_json_value())
  root.set("gwr_regime", Json::object(gwr_obj))

  Ok(Json::object(root))
}

///|
fn main {
  match run_audit_suite() {
    Ok(j) => println(j.stringify())
    Err(err) => println("{\"error\":\"" + err.message() + "\"}")
  }
}
