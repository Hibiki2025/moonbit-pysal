///|
fn main {
  let csv =
    #|# COORD_UNIT: km
    #|id,x,y,crime,income
    #|Z01,0.5,0.5,48.0,12.0
    #|Z02,1.5,0.5,45.0,14.5
    #|Z03,2.5,0.5,39.0,18.0
    #|Z04,3.5,0.5,31.0,22.0
    #|Z05,0.5,1.5,46.0,13.5
    #|Z06,1.5,1.5,43.0,15.0
    #|Z07,2.5,1.5,35.0,20.5
    #|Z08,3.5,1.5,27.0,25.0
    #|Z09,0.5,2.5,38.0,17.0
    #|Z10,1.5,2.5,34.0,19.5
    #|Z11,2.5,2.5,25.0,24.0
    #|Z12,3.5,2.5,19.0,29.0
    #|Z13,0.5,3.5,30.0,21.0
    #|Z14,1.5,3.5,24.0,25.5
    #|Z15,2.5,3.5,18.0,30.0
    #|Z16,3.5,3.5,14.0,34.0
  let ds = match @pysal.parse_spatial_csv(csv) {
    Ok(d) => d
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let y = match ds.column("crime") {
    Ok(v) => v
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let x = match ds.column("income") {
    Ok(v) => v
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let w_raw = match @pysal.knn_weights(ds.points, 4) {
    Ok(wr) => wr
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let w = w_raw.transform_row_standardize()
  // Verify GAL round-trip and higher-order weights algebra as a downstream consumer
  let gal_str = match @pysal.to_gal(w_raw, ids=ds.ids) {
    Ok(s) => s
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let (_, w_gal) = match @pysal.parse_gal(gal_str) {
    Ok(p) => p
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let _ = match @pysal.weights_higher_order(w_gal, 2) {
    Ok(w2) => w2
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let moran = match @pysal.moran_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let moran_bv = match
    @pysal.moran_bivariate(x, y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let lisa = match @pysal.moran_local(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let ols = match @pysal.ols_fit(y, [x], feature_names=["income"]) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, [x], w) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let sar = match @pysal.sar_ml(y, [x], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let sem = match @pysal.sem_ml(y, [x], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let sdm = match @pysal.sdm_ml(y, [x], w, feature_names=["income"]) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let gwr = match
    @pysal.gwr_select_bandwidth(
      y,
      [x],
      ds.points,
      kernel=Bisquare,
      mode=AdaptiveKnn,
      feature_names=["income"],
    ) {
    Ok(r) => r
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let gj_out = match @pysal.export_enriched_geojson(ds, lisa=Some(lisa)) {
    Ok(s) => s
    Err(e) => {
      println("FAIL: " + e.message())
      return
    }
  }
  let cert_e = @pysal.audit_esda(y, w, moran, lisa)
  let cert_s = @pysal.audit_spreg(y, [x], w, ols, lm, sar, sem)
  let cert_g = @pysal.audit_gwr(y, [x], ds.points, gwr)
  println(
    "PUBLIC_CONSUMER_OK moran_i=" +
    moran.i_stat.to_string() +
    " moran_bv=" +
    moran_bv.i_stat.to_string() +
    " sar_rho=" +
    sar.rho.to_string() +
    " sdm_rho=" +
    sdm.rho.to_string() +
    " gwr_r2=" +
    gwr.r2.to_string() +
    " geojson_len=" +
    gj_out.length().to_string() +
    " esda_cert=" +
    cert_e.certified.to_string() +
    " spreg_cert=" +
    cert_s.certified.to_string() +
    " gwr_cert=" +
    cert_g.certified.to_string(),
  )
}
