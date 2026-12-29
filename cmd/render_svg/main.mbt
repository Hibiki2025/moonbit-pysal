///|
fn build_svg_demo() -> Result[String, @pysal.PysalError] {
  let ds = match @pysal.parse_spatial_csv(demo_columbus_csv) {
    Ok(d) => d
    Err(e) => return Err(e)
  }
  let crime = match ds.column("crime") {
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
  Ok(
    @pysal.render_spatial_svg(
      "moonbit-pysal: Columbus-49 ESDA + Clustered Ripley L(r)-r",
      ds,
      moran,
      lisa,
      ripley=Some(ripley),
    ),
  )
}

///|
fn main {
  match build_svg_demo() {
    Ok(svg) => println(svg)
    Err(err) => println("<!-- ERROR: " + err.message() + " -->")
  }
}
