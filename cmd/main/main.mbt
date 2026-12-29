///|
fn run_demo() -> Result[String, @pysal.PysalError] {
  let ds = match @pysal.parse_spatial_csv(demo_columbus_csv) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let crime = match ds.column("crime") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let income = match ds.column("income") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let housing = match ds.column("housing") {
    Ok(v) => v
    Err(e) => return Err(e)
  }
  let w_raw = match @pysal.knn_weights(ds.points, 4) {
    Ok(w) => w
    Err(e) => return Err(e)
  }
  let w = w_raw.transform_row_standardize()
  let moran = match @pysal.moran_global(crime, w, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let lisa = match @pysal.moran_local(crime, w, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let geary = match @pysal.geary_global(crime, w, permutations=999, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let ols = match
    @pysal.ols_fit(crime, [income, housing], feature_names=["income", "housing"]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [income, housing], w) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sar = match
    @pysal.sar_ml(crime, [income, housing], w, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let sem = match
    @pysal.sem_ml(crime, [income, housing], w, feature_names=[
      "income", "housing",
    ]) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let gwr = match
    @pysal.gwr_select_bandwidth(
      crime,
      [income, housing],
      ds.points,
      kernel=Bisquare,
      mode=AdaptiveKnn,
      feature_names=["income", "housing"],
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let ds_pts = match @pysal.parse_spatial_csv(demo_points_clustered_csv) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let bbox100 : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let ce = match @pysal.clark_evans(ds_pts.points, bbox100) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let cert_esda = @pysal.audit_esda(crime, w, moran, lisa, geary=Some(geary))
  let cert_spreg = @pysal.audit_spreg(
    crime,
    [income, housing],
    w,
    ols,
    lm,
    sar,
    sem,
  )
  let sb = StringBuilder()
  sb.write_string(
    "=== moonbit-pysal (Hibiki2025/pysal@0.2.0) Spatial Analysis Showcase ===\n",
  )
  sb.write_string(
    "Dataset: columbus_49 (n=" +
    ds.len().to_string() +
    ", unit=" +
    ds.unit.code() +
    " -> canonical meters)\n",
  )
  sb.write_string(
    "Global Moran's I = " +
    moran.i_stat.to_string() +
    " (E[I]=" +
    moran.ei.to_string() +
    ", z_norm=" +
    moran.z_norm.to_string() +
    ", p_sim=" +
    moran.p_sim.to_string() +
    ")\n",
  )
  sb.write_string(
    "Local LISA clusters: HH=" +
    lisa.hh_count.to_string() +
    " LL=" +
    lisa.ll_count.to_string() +
    " HL=" +
    lisa.hl_count.to_string() +
    " LH=" +
    lisa.lh_count.to_string() +
    " NS=" +
    lisa.ns_count.to_string() +
    " (mean_I_i=" +
    lisa.global_i_from_local.to_string() +
    ")\n",
  )
  sb.write_string(
    "Global Geary's C = " +
    geary.c_stat.to_string() +
    " (z_norm=" +
    geary.z_norm.to_string() +
    ")\n",
  )
  sb.write_string(
    "OLS: R2=" +
    ols.r2.to_string() +
    ", AIC=" +
    ols.aic.to_string() +
    ", LM-Lag=" +
    lm.lm_lag.to_string() +
    ", LM-Error=" +
    lm.lm_error.to_string() +
    "\n",
  )
  sb.write_string(
    "SAR ML: rho=" +
    sar.rho.to_string() +
    " (p=" +
    sar.rho_p.to_string() +
    "), logL=" +
    sar.log_lik.to_string() +
    ", AIC=" +
    sar.aic.to_string() +
    ", pseudo_R2=" +
    sar.pseudo_r2.to_string() +
    "\n",
  )
  sb.write_string(
    "SEM ML: lambda=" +
    sem.lambda.to_string() +
    " (p=" +
    sem.lambda_p.to_string() +
    "), logL=" +
    sem.log_lik.to_string() +
    ", AIC=" +
    sem.aic.to_string() +
    "\n",
  )
  sb.write_string(
    "GWR (Adaptive Bisquare): optimal_k=" +
    gwr.bandwidth.to_string() +
    ", AICc=" +
    gwr.aicc.to_string() +
    ", R2=" +
    gwr.r2.to_string() +
    "\n",
  )
  sb.write_string(
    "Point Pattern (Clustered 40 pts): Clark-Evans R=" +
    ce.r_index.to_string() +
    " (z=" +
    ce.z_stat.to_string() +
    ")\n",
  )
  sb.write_string(
    "Audit Certificates: ESDA=" +
    cert_esda.certified.to_string() +
    " (" +
    cert_esda.passed_count.to_string() +
    " checks), SPREG=" +
    cert_spreg.certified.to_string() +
    " (" +
    cert_spreg.passed_count.to_string() +
    " checks)",
  )
  Ok(sb.to_string())
}

///|
fn main {
  match run_demo() {
    Ok(out) => println(out)
    Err(err) => println("ERROR: " + err.message())
  }
}
