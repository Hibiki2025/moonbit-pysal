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
  let w = match @pysal.knn_weights(ds.points, 4) {
    Ok(wr) => wr.transform_row_standardize()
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
  let cert_e = @pysal.audit_esda(y, w, moran, lisa)
  let cert_s = @pysal.audit_spreg(y, [x], w, ols, lm, sar, sem)
  println(
    "PUBLIC_CONSUMER_OK moran_i=" +
    moran.i_stat.to_string() +
    " sar_rho=" +
    sar.rho.to_string() +
    " esda_cert=" +
    cert_e.certified.to_string() +
    " spreg_cert=" +
    cert_s.certified.to_string(),
  )
}
