///|
fn ok_envelope(cmd : String, result : Json, exit_code~ : Int32 = 0) -> String {
  let m : Map[String, Json] = Map([])
  m.set("schema_version", Json::string("pysal-cli/1.0"))
  m.set("command", Json::string(cmd))
  m.set("exit_code", Json::number(exit_code.to_double()))
  m.set("ok", Json::boolean(exit_code == 0))
  m.set("result", result)
  Json::object(m).stringify()
}

///|
fn artifact_envelope(cmd : String, artifact : String) -> String {
  let m : Map[String, Json] = Map([])
  m.set("schema_version", Json::string("pysal-cli/1.0"))
  m.set("command", Json::string(cmd))
  m.set("exit_code", Json::number(0.0))
  m.set("ok", Json::boolean(true))
  m.set("artifact", Json::string(artifact))
  Json::object(m).stringify()
}

///|
fn err_envelope(cmd : String, msg : String, exit_code~ : Int32 = 2) -> String {
  let m : Map[String, Json] = Map([])
  m.set("schema_version", Json::string("pysal-cli/1.0"))
  m.set("command", Json::string(cmd))
  m.set("exit_code", Json::number(exit_code.to_double()))
  m.set("ok", Json::boolean(false))
  m.set("error", Json::string(msg))
  Json::object(m).stringify()
}

///|
fn parse_opts_map(
  opts_json : String,
) -> Result[Map[String, Json], @pysal.PysalError] {
  if opts_json.length() == 0 {
    return Ok(Map([]))
  }
  let parsed : Result[Json, Error] = Ok(@json.parse(opts_json)) catch {
    e => Err(e)
  }
  match parsed {
    Ok(Object(m)) => Ok(m)
    Ok(_) => Err(InvalidParameter("CLI options must be a JSON object"))
    Err(e) =>
      Err(InvalidParameter("invalid CLI options JSON: " + e.to_string()))
  }
}

///|
fn opt_string(m : Map[String, Json], key : String, def : String) -> String {
  match m.get(key) {
    Some(String(s)) => s
    Some(_) => def
    None => def
  }
}

///|
fn opt_int(m : Map[String, Json], key : String, def : Int32) -> Int32 {
  match m.get(key) {
    Some(Number(v, ..)) => v.to_int()
    Some(_) => def
    None => def
  }
}

///|
fn opt_double(m : Map[String, Json], key : String, def : Double) -> Double {
  match m.get(key) {
    Some(Number(v, ..)) => v
    Some(_) => def
    None => def
  }
}

///|
fn opt_bool(m : Map[String, Json], key : String, def : Bool) -> Bool {
  match m.get(key) {
    Some(True) => true
    Some(False) => false
    Some(_) => def
    None => def
  }
}

///|
fn opt_string_array(m : Map[String, Json], key : String) -> Array[String] {
  let out : Array[String] = []
  match m.get(key) {
    Some(Array(arr)) =>
      for i = 0; i < arr.length(); i = i + 1 {
        match arr[i] {
          String(s) => out.push(s)
          Null => ()
          True => ()
          False => ()
          Number(_, ..) => ()
          Array(_) => ()
          Object(_) => ()
        }
      }
    Some(_) => ()
    None => ()
  }
  out
}

///|
fn opt_double_array(m : Map[String, Json], key : String) -> Array[Double] {
  let out : Array[Double] = []
  match m.get(key) {
    Some(Array(arr)) =>
      for i = 0; i < arr.length(); i = i + 1 {
        match arr[i] {
          Number(v, ..) => out.push(v)
          Null => ()
          True => ()
          False => ()
          String(_) => ()
          Array(_) => ()
          Object(_) => ()
        }
      }
    Some(_) => ()
    None => ()
  }
  out
}

///|
fn build_weights_from_opts(
  ds : @pysal.SpatialDataset,
  opts : Map[String, Json],
) -> Result[@pysal.SpatialWeights, @pysal.PysalError] {
  let wtype = opt_string(opts, "weights", "knn")
  let transform_code = opt_string(opts, "transform", "R")
  let w_raw = if wtype == "knn" {
    let k = opt_int(opts, "k", 4)
    match @pysal.knn_weights(ds.points, k) {
      Ok(w) => w
      Err(e) => return Err(e)
    }
  } else if wtype == "queen" {
    if ds.polygons.length() == ds.len() && ds.polygons.length() >= 2 {
      match @pysal.queen_contiguity(ds.polygons) {
        Ok(w) => w
        Err(e) => return Err(e)
      }
    } else {
      return Err(
        InvalidParameter(
          "queen weights require polygon geometries (GeoJSON Polygon/MultiPolygon)",
        ),
      )
    }
  } else if wtype == "rook" {
    if ds.polygons.length() == ds.len() && ds.polygons.length() >= 2 {
      match @pysal.rook_contiguity(ds.polygons) {
        Ok(w) => w
        Err(e) => return Err(e)
      }
    } else {
      return Err(
        InvalidParameter(
          "rook weights require polygon geometries (GeoJSON Polygon/MultiPolygon)",
        ),
      )
    }
  } else if wtype == "distance" {
    let threshold = opt_double(opts, "threshold", 2500.0)
    let binary = opt_bool(opts, "binary", true)
    let alpha = opt_double(opts, "alpha", 1.0)
    match @pysal.distance_band_weights(ds.points, threshold, binary~, alpha~) {
      Ok(w) => w
      Err(e) => return Err(e)
    }
  } else if wtype == "kernel" {
    let k = opt_int(opts, "k", 6)
    let kkind_s = opt_string(opts, "kernel", "gaussian")
    let kkind : @pysal.KernelKind = if kkind_s == "bisquare" {
      Bisquare
    } else if kkind_s == "gaussian" {
      Gaussian
    } else {
      return Err(InvalidParameter("unknown kernel '" + kkind_s + "'"))
    }
    match @pysal.adaptive_kernel_weights(ds.points, k, kkind) {
      Ok(w) => w
      Err(e) => return Err(e)
    }
  } else {
    return Err(
      InvalidParameter(
        "unknown weights type '" +
        wtype +
        "' (expected knn, queen, rook, distance, or kernel)",
      ),
    )
  }
  if transform_code == "R" || transform_code == "r" {
    w_raw.with_transform(RowStandardized)
  } else if transform_code == "B" || transform_code == "b" {
    w_raw.with_transform(Binary)
  } else if transform_code == "V" || transform_code == "v" {
    w_raw.with_transform(VarianceStabilizing)
  } else if transform_code == "S" || transform_code == "s" {
    w_raw.with_transform(Spectral)
  } else {
    Err(
      InvalidParameter(
        "unknown weight transform '" +
        transform_code +
        "' (expected R, B, V, or S)",
      ),
    )
  }
}

///|
fn pick_y_col(
  ds : @pysal.SpatialDataset,
  opts : Map[String, Json],
) -> Result[(String, Array[Double]), @pysal.PysalError] {
  let req = opt_string(opts, "y", "")
  let col_name = if req.length() > 0 {
    req
  } else if ds.column_names.length() > 0 {
    ds.column_names[0]
  } else {
    return Err(
      InvalidParameter("dataset contains no numeric attribute columns"),
    )
  }
  match ds.column(col_name) {
    Ok(vals) => Ok((col_name, vals))
    Err(e) => Err(e)
  }
}

///|
fn pick_x_cols(
  ds : @pysal.SpatialDataset,
  y_name : String,
  opts : Map[String, Json],
) -> Result[(Array[String], Array[Array[Double]]), @pysal.PysalError] {
  let req = opt_string_array(opts, "x")
  let names : Array[String] = if req.length() > 0 {
    req
  } else {
    let auto : Array[String] = []
    for i = 0; i < ds.column_names.length(); i = i + 1 {
      let cname = ds.column_names[i]
      if cname != y_name && cname != "high_crime" && cname != "outbreak" {
        auto.push(cname)
      }
    }
    auto
  }
  if names.length() == 0 {
    return Err(
      InvalidParameter("no covariate columns available for spatial regression"),
    )
  }
  let cols : Array[Array[Double]] = []
  for i = 0; i < names.length(); i = i + 1 {
    match ds.column(names[i]) {
      Ok(v) => cols.push(v)
      Err(e) => return Err(e)
    }
  }
  Ok((names, cols))
}

///|
#export_name("cli_weights")
pub fn cli_weights(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("weights", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("weights", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("weights", e.message())
  }
  let export_fmt = opt_string(opts, "export_format", "")
  if export_fmt == "gal" {
    match @pysal.to_gal(w, ids=ds.ids) {
      Ok(txt) => return artifact_envelope("weights", txt)
      Err(e) => return err_envelope("weights", e.message())
    }
  } else if export_fmt == "gwt" {
    match @pysal.to_gwt(w, ids=ds.ids) {
      Ok(txt) => return artifact_envelope("weights", txt)
      Err(e) => return err_envelope("weights", e.message())
    }
  } else if export_fmt.length() > 0 {
    return err_envelope(
      "weights",
      "unknown weights export format '" + export_fmt + "' (expected gal or gwt)",
    )
  }
  ok_envelope("weights", w.diagnostics().to_json_value())
}

///|
#export_name("cli_moran_bv")
pub fn cli_moran_bv(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("moran-bv", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("moran-bv", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("moran-bv", e.message())
  }
  let (x_names, x_cols) = match pick_x_cols(ds, y_name, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("moran-bv", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("moran-bv", e.message())
  }
  let perms = opt_int(opts, "permutations", 999)
  let seed = opt_int(opts, "seed", 42).to_uint64()
  match @pysal.moran_bivariate(x_cols[0], y, w, permutations=perms, seed~) {
    Ok(res) => {
      let out : Map[String, Json] = Map([])
      out.set("x_column", Json::string(x_names[0]))
      out.set("y_column", Json::string(y_name))
      out.set("moran_bivariate", res.to_json_value())
      ok_envelope("moran-bv", Json::object(out))
    }
    Err(e) => err_envelope("moran-bv", e.message())
  }
}

///|
#export_name("cli_sdm")
pub fn cli_sdm(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("sdm", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("sdm", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sdm", e.message())
  }
  let (x_names, x_cols) = match pick_x_cols(ds, y_name, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sdm", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("sdm", e.message())
  }
  let ols = match @pysal.ols_fit(y, x_cols, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sdm", e.message())
  }
  let sdm = match @pysal.sdm_ml(y, x_cols, w, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sdm", e.message())
  }
  let out : Map[String, Json] = Map([])
  out.set("ols", ols.to_json_value())
  out.set("sdm", sdm.to_json_value())
  ok_envelope("sdm", Json::object(out))
}

///|
#export_name("cli_export_geojson")
pub fn cli_export_geojson(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("export-geojson", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("export-geojson", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("export-geojson", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("export-geojson", e.message())
  }
  let perms = opt_int(opts, "permutations", 499)
  let alpha = opt_double(opts, "alpha", 0.05)
  let seed = opt_int(opts, "seed", 42).to_uint64()
  let lisa = match @pysal.moran_local(y, w, permutations=perms, alpha~, seed~) {
    Ok(r) => r
    Err(e) => return err_envelope("export-geojson", e.message())
  }
  let local_g_opt : @pysal.LocalGResult? = match
    @pysal.getis_ord_local(y, w, kind=GiStar, alpha~) {
    Ok(g) => Some(g)
    Err(_) => None
  }
  match
    @pysal.export_enriched_geojson(ds, lisa=Some(lisa), local_g=local_g_opt) {
    Ok(gj) => artifact_envelope("export-geojson", gj)
    Err(e) => err_envelope("export-geojson", e.message())
  }
}

///|
#export_name("cli_moran")
pub fn cli_moran(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("moran", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("moran", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("moran", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("moran", e.message())
  }
  let perms = opt_int(opts, "permutations", 999)
  let seed = opt_int(opts, "seed", 42).to_uint64()
  match @pysal.moran_global(y, w, permutations=perms, seed~) {
    Ok(res) => ok_envelope("moran", res.to_json_value())
    Err(e) => err_envelope("moran", e.message())
  }
}

///|
#export_name("cli_lisa")
pub fn cli_lisa(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("lisa", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("lisa", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("lisa", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("lisa", e.message())
  }
  let perms = opt_int(opts, "permutations", 999)
  let alpha = opt_double(opts, "alpha", 0.05)
  let seed = opt_int(opts, "seed", 42).to_uint64()
  match @pysal.moran_local(y, w, permutations=perms, alpha~, seed~) {
    Ok(res) => ok_envelope("lisa", res.to_json_value())
    Err(e) => err_envelope("lisa", e.message())
  }
}

///|
#export_name("cli_geary")
pub fn cli_geary(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("geary", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("geary", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("geary", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("geary", e.message())
  }
  let perms = opt_int(opts, "permutations", 999)
  let seed = opt_int(opts, "seed", 42).to_uint64()
  match @pysal.geary_global(y, w, permutations=perms, seed~) {
    Ok(res) => ok_envelope("geary", res.to_json_value())
    Err(e) => err_envelope("geary", e.message())
  }
}

///|
#export_name("cli_hotspot")
pub fn cli_hotspot(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let alpha = opt_double(opts, "alpha", 0.05)
  let kind_s = opt_string(opts, "kind", "gistar")
  let kind : @pysal.LocalGKind = if kind_s == "gi" {
    Gi
  } else if kind_s == "gistar" {
    GiStar
  } else {
    return err_envelope(
      "hotspot",
      "unknown hotspot kind '" + kind_s + "' (expected gi or gistar)",
    )
  }
  let general = match
    @pysal.getis_ord_general_g(
      y,
      w,
      permutations=opt_int(opts, "permutations", 499),
      seed=42UL,
    ) {
    Ok(g) => g
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let local_g = match @pysal.getis_ord_local(y, w, kind~, alpha~) {
    Ok(lg) => lg
    Err(e) => return err_envelope("hotspot", e.message())
  }
  let out : Map[String, Json] = Map([])
  out.set("general_g", general.to_json_value())
  out.set("local_g", local_g.to_json_value())
  ok_envelope("hotspot", Json::object(out))
}

///|
#export_name("cli_ripley")
pub fn cli_ripley(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("ripley", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("ripley", e.message())
  }
  let bbox = match
    @pysal.bounding_box_from_points(ds.points, pad_fraction=0.05) {
    Ok(b) => b
    Err(e) => return err_envelope("ripley", e.message())
  }
  let span_x = bbox.max_x - bbox.min_x
  let span_y = bbox.max_y - bbox.min_y
  let min_span = if span_x < span_y { span_x } else { span_y }
  let req_radii = opt_double_array(opts, "radii")
  let radii : Array[Double] = if req_radii.length() > 0 {
    req_radii
  } else {
    [
      0.05 * min_span,
      0.10 * min_span,
      0.15 * min_span,
      0.20 * min_span,
      0.25 * min_span,
    ]
  }
  let corr_s = opt_string(opts, "correction", "isotropic")
  let correction : @pysal.EdgeCorrection = if corr_s == "none" {
    NoneCorrection
  } else if corr_s == "border" {
    Border
  } else if corr_s == "isotropic" {
    Isotropic
  } else {
    return err_envelope(
      "ripley",
      "unknown edge correction '" +
      corr_s +
      "' (expected none, border, isotropic)",
    )
  }
  let sims = opt_int(opts, "simulations", 49)
  let rip = match
    @pysal.ripley_k_l(
      ds.points,
      bbox,
      radii,
      correction~,
      simulations=sims,
      seed=11UL,
    ) {
    Ok(r) => r
    Err(e) => return err_envelope("ripley", e.message())
  }
  let ce = match @pysal.clark_evans(ds.points, bbox) {
    Ok(r) => r
    Err(e) => return err_envelope("ripley", e.message())
  }
  let gfn = match @pysal.g_function(ds.points, bbox, radii) {
    Ok(r) => r
    Err(e) => return err_envelope("ripley", e.message())
  }
  let out : Map[String, Json] = Map([])
  out.set("ripley", rip.to_json_value())
  out.set("clark_evans", ce.to_json_value())
  out.set("g_function", gfn.to_json_value())
  ok_envelope("ripley", Json::object(out))
}

///|
#export_name("cli_sar")
pub fn cli_sar(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("sar", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("sar", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sar", e.message())
  }
  let (x_names, x_cols) = match pick_x_cols(ds, y_name, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sar", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("sar", e.message())
  }
  let ols = match @pysal.ols_fit(y, x_cols, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sar", e.message())
  }
  let lm = match @pysal.ols_spatial_diagnostics(ols, x_cols, w) {
    Ok(r) => r
    Err(e) => return err_envelope("sar", e.message())
  }
  let sar = match @pysal.sar_ml(y, x_cols, w, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sar", e.message())
  }
  let out : Map[String, Json] = Map([])
  out.set("ols", ols.to_json_value())
  out.set("lm_diagnostics", lm.to_json_value())
  out.set("sar", sar.to_json_value())
  ok_envelope("sar", Json::object(out))
}

///|
#export_name("cli_sem")
pub fn cli_sem(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("sem", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("sem", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sem", e.message())
  }
  let (x_names, x_cols) = match pick_x_cols(ds, y_name, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("sem", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("sem", e.message())
  }
  let ols = match @pysal.ols_fit(y, x_cols, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sem", e.message())
  }
  let sem = match @pysal.sem_ml(y, x_cols, w, feature_names=x_names) {
    Ok(r) => r
    Err(e) => return err_envelope("sem", e.message())
  }
  let out : Map[String, Json] = Map([])
  out.set("ols", ols.to_json_value())
  out.set("sem", sem.to_json_value())
  ok_envelope("sem", Json::object(out))
}

///|
#export_name("cli_gwr")
pub fn cli_gwr(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("gwr", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("gwr", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("gwr", e.message())
  }
  let (x_names, x_cols) = match pick_x_cols(ds, y_name, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("gwr", e.message())
  }
  let k_s = opt_string(opts, "kernel", "bisquare")
  let kernel : @pysal.KernelKind = if k_s == "gaussian" {
    Gaussian
  } else if k_s == "bisquare" {
    Bisquare
  } else {
    return err_envelope("gwr", "unknown GWR kernel '" + k_s + "'")
  }
  let mode_s = opt_string(opts, "mode", "adaptive")
  let mode : @pysal.GwrKernelMode = if mode_s == "fixed" {
    FixedDistance
  } else if mode_s == "adaptive" {
    AdaptiveKnn
  } else {
    return err_envelope("gwr", "unknown GWR mode '" + mode_s + "'")
  }
  let bw = opt_double(opts, "bandwidth", 0.0)
  let res = if bw > 0.0 {
    @pysal.gwr_fit(
      y,
      x_cols,
      ds.points,
      bw,
      kernel~,
      mode~,
      feature_names=x_names,
    )
  } else {
    @pysal.gwr_select_bandwidth(
      y,
      x_cols,
      ds.points,
      kernel~,
      mode~,
      feature_names=x_names,
    )
  }
  match res {
    Ok(g) => ok_envelope("gwr", g.to_json_value())
    Err(e) => err_envelope("gwr", e.message())
  }
}

///|
#export_name("cli_audit")
pub fn cli_audit(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("audit", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("audit", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("audit", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("audit", e.message())
  }
  let perms = opt_int(opts, "permutations", 499)
  let moran = match @pysal.moran_global(y, w, permutations=perms, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("audit", e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=perms, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("audit", e.message())
  }
  let geary = match @pysal.geary_global(y, w, permutations=perms, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("audit", e.message())
  }
  let esda_cert = @pysal.audit_esda(y, w, moran, lisa, geary=Some(geary))
  let out : Map[String, Json] = Map([])
  out.set("esda", esda_cert.to_json_value())
  let mut all_ok = esda_cert.certified
  // Optional minimum Moran's I gate for CI pipelines
  let min_moran = opt_double(opts, "min_moran", -10.0)
  if moran.i_stat < min_moran {
    all_ok = false
    out.set(
      "gate_failure",
      Json::string(
        "Moran's I (" +
        moran.i_stat.to_string() +
        ") below required min_moran (" +
        min_moran.to_string() +
        ")",
      ),
    )
  }
  let run_spreg = opt_bool(opts, "with_spreg", true)
  if run_spreg {
    let explicit_x = opt_string_array(opts, "x").length() > 0
    let maybe_x : (Array[String], Array[Array[Double]])? = match
      pick_x_cols(ds, y_name, opts) {
      Ok(pair) => Some(pair)
      Err(err) =>
        if explicit_x {
          return err_envelope("audit", err.message())
        } else {
          out.set("spreg_skipped", Json::string(err.message()))
          None
        }
    }
    match maybe_x {
      Some((x_names, x_cols)) => {
        let ols = match @pysal.ols_fit(y, x_cols, feature_names=x_names) {
          Ok(r) => r
          Err(e) => return err_envelope("audit", e.message())
        }
        let lm = match @pysal.ols_spatial_diagnostics(ols, x_cols, w) {
          Ok(r) => r
          Err(e) => return err_envelope("audit", e.message())
        }
        let sar = match @pysal.sar_ml(y, x_cols, w, feature_names=x_names) {
          Ok(r) => r
          Err(e) => return err_envelope("audit", e.message())
        }
        let sem = match @pysal.sem_ml(y, x_cols, w, feature_names=x_names) {
          Ok(r) => r
          Err(e) => return err_envelope("audit", e.message())
        }
        let spreg_cert = @pysal.audit_spreg(y, x_cols, w, ols, lm, sar, sem)
        out.set("spreg", spreg_cert.to_json_value())
        if !spreg_cert.certified {
          all_ok = false
        }
        let run_gwr = opt_bool(opts, "with_gwr", false)
        if run_gwr {
          let gwr = match
            @pysal.gwr_select_bandwidth(
              y,
              x_cols,
              ds.points,
              kernel=Bisquare,
              mode=AdaptiveKnn,
              feature_names=x_names,
            ) {
            Ok(r) => r
            Err(e) => return err_envelope("audit", e.message())
          }
          let gwr_cert = @pysal.audit_gwr(y, x_cols, ds.points, gwr)
          out.set("gwr", gwr_cert.to_json_value())
          if !gwr_cert.certified {
            all_ok = false
          }
        }
      }
      None => ()
    }
  }
  out.set("certified", Json::boolean(all_ok))
  ok_envelope("audit", Json::object(out), exit_code=if all_ok { 0 } else { 3 })
}

///|
#export_name("cli_diff")
pub fn cli_diff(raw_a : Bytes, raw_b : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("diff", e.message())
  }
  let ds_a = match @pysal.parse_spatial_bytes(raw_a) {
    Ok(d) => d
    Err(e) => return err_envelope("diff", "input A: " + e.message())
  }
  let ds_b = match @pysal.parse_spatial_bytes(raw_b) {
    Ok(d) => d
    Err(e) => return err_envelope("diff", "input B: " + e.message())
  }
  let (y_name, y_a) = match pick_y_col(ds_a, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("diff", e.message())
  }
  let y_b = match ds_b.column(y_name) {
    Ok(v) => v
    Err(e) => return err_envelope("diff", "input B: " + e.message())
  }
  let w_a = match build_weights_from_opts(ds_a, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("diff", e.message())
  }
  let w_b = match build_weights_from_opts(ds_b, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("diff", e.message())
  }
  let m_a = match @pysal.moran_global(y_a, w_a, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("diff", e.message())
  }
  let m_b = match @pysal.moran_global(y_b, w_b, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("diff", e.message())
  }
  let g_a = match @pysal.geary_global(y_a, w_a, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("diff", e.message())
  }
  let g_b = match @pysal.geary_global(y_b, w_b, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("diff", e.message())
  }
  let moran_drift = (m_a.i_stat - m_b.i_stat).abs()
  let geary_drift = (g_a.c_stat - g_b.c_stat).abs()
  let mut max_drift = if moran_drift > geary_drift {
    moran_drift
  } else {
    geary_drift
  }
  let mut sar_rho_drift = 0.0
  let explicit_x = opt_string_array(opts, "x").length() > 0
  let sar_drift_opt : Double? = match
    (pick_x_cols(ds_a, y_name, opts), pick_x_cols(ds_b, y_name, opts)) {
    (Ok((xn_a, xc_a)), Ok((xn_b, xc_b))) =>
      match
        (
          @pysal.sar_ml(y_a, xc_a, w_a, feature_names=xn_a),
          @pysal.sar_ml(y_b, xc_b, w_b, feature_names=xn_b),
        ) {
        (Ok(sa), Ok(sb)) => Some((sa.rho - sb.rho).abs())
        (Err(e), _) =>
          if explicit_x {
            return err_envelope("diff", "input A SAR: " + e.message())
          } else {
            None
          }
        (Ok(_), Err(e)) =>
          if explicit_x {
            return err_envelope("diff", "input B SAR: " + e.message())
          } else {
            None
          }
      }
    (Err(e), _) =>
      if explicit_x {
        return err_envelope("diff", "input A covariates: " + e.message())
      } else {
        None
      }
    (Ok(_), Err(e)) =>
      if explicit_x {
        return err_envelope("diff", "input B covariates: " + e.message())
      } else {
        None
      }
  }
  match sar_drift_opt {
    Some(d) => {
      sar_rho_drift = d
      if d > max_drift {
        max_drift = d
      }
    }
    None => ()
  }
  let tol = opt_double(opts, "tol", 1.0e-9)
  let within_tol = max_drift <= tol
  let out : Map[String, Json] = Map([])
  out.set("unit_a", Json::string(ds_a.unit.code()))
  out.set("unit_b", Json::string(ds_b.unit.code()))
  out.set("moran_a", Json::number(m_a.i_stat))
  out.set("moran_b", Json::number(m_b.i_stat))
  out.set("moran_drift", Json::number(moran_drift))
  out.set("geary_drift", Json::number(geary_drift))
  out.set("sar_rho_drift", Json::number(sar_rho_drift))
  out.set("max_drift", Json::number(max_drift))
  out.set("tolerance", Json::number(tol))
  out.set("within_tolerance", Json::boolean(within_tol))
  ok_envelope(
    "diff",
    Json::object(out),
    exit_code=if within_tol { 0 } else { 3 },
  )
}

///|
#export_name("cli_render_svg")
pub fn cli_render_svg(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let (_, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("render-svg", e.message())
  }
  let title = opt_string(opts, "title", "moonbit-pysal Spatial Analytics")
  let svg = @pysal.render_spatial_svg(title, ds, moran, lisa)
  artifact_envelope("render-svg", svg)
}

///|
#export_name("cli_render_html")
pub fn cli_render_html(raw : Bytes, opts_json : String) -> String {
  let opts = match parse_opts_map(opts_json) {
    Ok(o) => o
    Err(e) => return err_envelope("render-html", e.message())
  }
  let ds = match @pysal.parse_spatial_bytes(raw) {
    Ok(d) => d
    Err(e) => return err_envelope("render-html", e.message())
  }
  let (y_name, y) = match pick_y_col(ds, opts) {
    Ok(p) => p
    Err(e) => return err_envelope("render-html", e.message())
  }
  let w = match build_weights_from_opts(ds, opts) {
    Ok(w) => w
    Err(e) => return err_envelope("render-html", e.message())
  }
  let moran = match @pysal.moran_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("render-html", e.message())
  }
  let lisa = match @pysal.moran_local(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("render-html", e.message())
  }
  let geary = match @pysal.geary_global(y, w, permutations=199, seed=42UL) {
    Ok(r) => r
    Err(e) => return err_envelope("render-html", e.message())
  }
  let esda_cert = @pysal.audit_esda(y, w, moran, lisa, geary=Some(geary))
  let title = opt_string(
    opts, "title", "moonbit-pysal Spatial Analytics Report",
  )
  let html = match pick_x_cols(ds, y_name, opts) {
    Ok((x_names, x_cols)) =>
      match
        (
          @pysal.ols_fit(y, x_cols, feature_names=x_names),
          @pysal.sar_ml(y, x_cols, w, feature_names=x_names),
          @pysal.sem_ml(y, x_cols, w, feature_names=x_names),
        ) {
        (Ok(ols), Ok(sar), Ok(sem)) =>
          match @pysal.ols_spatial_diagnostics(ols, x_cols, w) {
            Ok(lm) => {
              let spreg_cert = @pysal.audit_spreg(
                y, x_cols, w, ols, lm, sar, sem,
              )
              let gwr_opt : @pysal.GwrResult? = match
                @pysal.gwr_select_bandwidth(
                  y,
                  x_cols,
                  ds.points,
                  kernel=Bisquare,
                  mode=AdaptiveKnn,
                  feature_names=x_names,
                ) {
                Ok(g) => Some(g)
                Err(_) => None
              }
              @pysal.render_spatial_html(
                title,
                ds,
                moran,
                lisa,
                geary,
                ols=Some(ols),
                sar=Some(sar),
                sem=Some(sem),
                gwr=gwr_opt,
                esda_audit=Some(esda_cert),
                spreg_audit=Some(spreg_cert),
              )
            }
            Err(_) =>
              @pysal.render_spatial_html(
                title,
                ds,
                moran,
                lisa,
                geary,
                esda_audit=Some(esda_cert),
              )
          }
        (Err(_), _, _) =>
          @pysal.render_spatial_html(
            title,
            ds,
            moran,
            lisa,
            geary,
            esda_audit=Some(esda_cert),
          )
        (Ok(_), Err(_), _) =>
          @pysal.render_spatial_html(
            title,
            ds,
            moran,
            lisa,
            geary,
            esda_audit=Some(esda_cert),
          )
        (Ok(_), Ok(_), Err(_)) =>
          @pysal.render_spatial_html(
            title,
            ds,
            moran,
            lisa,
            geary,
            esda_audit=Some(esda_cert),
          )
      }
    Err(_) =>
      @pysal.render_spatial_html(
        title,
        ds,
        moran,
        lisa,
        geary,
        esda_audit=Some(esda_cert),
      )
  }
  artifact_envelope("render-html", html)
}
