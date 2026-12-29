///|
fn build_html_demo() -> Result[String, @pysal.PysalError] {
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
  let w = match @pysal.knn_weights(ds.points, 4) {
    Ok(wr) => wr.transform_row_standardize()
    Err(e) => return Err(e)
  }
  let moran = match @pysal.moran_global(crime, w, permutations=499, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let lisa = match @pysal.moran_local(crime, w, permutations=499, seed=42UL) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let geary = match @pysal.geary_global(crime, w, permutations=499, seed=42UL) {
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
  let bbox : @pysal.BoundingBox = {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 100.0,
    max_y: 100.0,
  }
  let ripley = match
    @pysal.ripley_k_l(
      ds_pts.points,
      bbox,
      [4.0, 8.0, 12.0, 16.0, 20.0, 24.0],
      correction=Isotropic,
      simulations=49,
      seed=11UL,
    ) {
    Ok(r) => r
    Err(e) => return Err(e)
  }
  let esda_cert = @pysal.audit_esda(crime, w, moran, lisa, geary=Some(geary))
  let spreg_cert = @pysal.audit_spreg(
    crime,
    [income, housing],
    w,
    ols,
    lm,
    sar,
    sem,
  )
  Ok(
    @pysal.render_spatial_html(
      "moonbit-pysal Spatial Econometrics & ESDA Dashboard",
      ds,
      moran,
      lisa,
      geary,
      ols=Some(ols),
      sar=Some(sar),
      sem=Some(sem),
      gwr=Some(gwr),
      ripley=Some(ripley),
      esda_audit=Some(esda_cert),
      spreg_audit=Some(spreg_cert),
    ),
  )
}

///|
fn main {
  match build_html_demo() {
    Ok(html) => println(html)
    Err(err) => println("<!-- ERROR: " + err.message() + " -->")
  }
}
