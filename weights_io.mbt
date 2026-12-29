///|
fn split_ws_tokens(line : String) -> Array[String] {
  let out : Array[String] = []
  let buf = StringBuilder()
  let n = line.length()
  let mut in_tok = false
  for i = 0; i < n; i = i + 1 {
    let c = line[i].to_int()
    if c == 32 || c == 9 || c == 13 || c == 10 {
      if in_tok {
        out.push(buf.to_string())
        buf.reset()
        in_tok = false
      }
    } else {
      match Int32::to_char(c) {
        Some(ch) => buf.write_char(ch)
        None => ()
      }
      in_tok = true
    }
  }
  if in_tok {
    out.push(buf.to_string())
  }
  out
}

///|
fn parse_strict_int(
  tok : String,
  line_num : Int32,
  label : String,
) -> Result[Int32, PysalError] {
  let clean = trim_ascii(tok)
  if clean.length() == 0 {
    return Err(ParseError(line_num, "empty integer token for " + label))
  }
  let res : Result[Int32, Error] = Ok(@string.parse_int(clean)) catch {
    e => Err(e)
  }
  match res {
    Ok(v) => Ok(v)
    Err(_) =>
      Err(ParseError(line_num, "invalid integer '" + clean + "' for " + label))
  }
}

///|
/// Parse a GeoDa / PySAL `.gal` spatial contiguity weights file (`libpysal.io` compatible).
/// Supports standard header `0 <n> [dataset] [id_var]` or legacy `<n>`, followed by `n` pairs
/// of `<id_i> <deg_i>` and `<nbr_1> ... <nbr_deg>` lines. Fails closed on unknown IDs,
/// duplicate IDs, degree mismatches, self-loops, or truncated input.
pub fn parse_gal(
  text : String,
) -> Result[(Array[String], SpatialWeights), PysalError] {
  let lines = split_lines(text)
  let mut idx = 0
  while idx < lines.length() && trim_ascii(lines[idx]).length() == 0 {
    idx = idx + 1
  }
  if idx >= lines.length() {
    return Err(EmptyDataset("GAL input is empty"))
  }
  let header_line_num = idx + 1
  let htoks = split_ws_tokens(lines[idx])
  let n = if htoks.length() == 1 {
    match parse_strict_int(htoks[0], header_line_num, "GAL observation count") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
  } else if htoks.length() >= 2 {
    // Standard GeoDa/PySAL header: "0 <n> <dataset> <id_var>"
    match parse_strict_int(htoks[1], header_line_num, "GAL observation count") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
  } else {
    return Err(ParseError(header_line_num, "malformed GAL header"))
  }
  if n < 2 {
    return Err(
      ParseError(
        header_line_num,
        "GAL observation count must be >= 2 (got " + n.to_string() + ")",
      ),
    )
  }
  idx = idx + 1
  let ids : Array[String] = []
  let id_to_idx : Map[String, Int32] = Map([])
  let raw_nbr_ids : Array[(Int32, Array[String])] = []
  for obs = 0; obs < n; obs = obs + 1 {
    if idx >= lines.length() {
      return Err(
        ParseError(
          idx + 1,
          "truncated GAL file: expected observation " +
          obs.to_string() +
          " of " +
          n.to_string(),
        ),
      )
    }
    let rec_line_num = idx + 1
    let rtoks = split_ws_tokens(lines[idx])
    if rtoks.length() != 2 {
      return Err(
        ParseError(
          rec_line_num,
          "expected '<id> <degree>' in GAL record (got " +
          rtoks.length().to_string() +
          " tokens)",
        ),
      )
    }
    let oid = rtoks[0]
    match id_to_idx.get(oid) {
      Some(_) =>
        return Err(
          ParseError(
            rec_line_num,
            "duplicate observation id '" + oid + "' in GAL",
          ),
        )
      None => ()
    }
    let deg = match parse_strict_int(rtoks[1], rec_line_num, "neighbor count") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    if deg < 0 || deg >= n {
      return Err(
        ParseError(
          rec_line_num,
          "invalid neighbor degree " + deg.to_string() + " for id '" + oid + "'",
        ),
      )
    }
    id_to_idx.set(oid, obs)
    ids.push(oid)
    idx = idx + 1
    if deg == 0 {
      // GeoDa/PySAL emits a blank line for island observations
      if idx < lines.length() && trim_ascii(lines[idx]).length() == 0 {
        idx = idx + 1
      }
      raw_nbr_ids.push((rec_line_num + 1, []))
    } else {
      if idx >= lines.length() {
        return Err(
          ParseError(
            idx + 1,
            "truncated GAL file: missing neighbor list for id '" + oid + "'",
          ),
        )
      }
      let nline_num = idx + 1
      let ntoks = split_ws_tokens(lines[idx])
      if ntoks.length() != deg {
        return Err(
          ParseError(
            nline_num,
            "GAL neighbor count mismatch for id '" +
            oid +
            "': declared " +
            deg.to_string() +
            ", found " +
            ntoks.length().to_string(),
          ),
        )
      }
      raw_nbr_ids.push((nline_num, ntoks))
      idx = idx + 1
    }
  }
  // Ensure no stray non-blank trailing records
  while idx < lines.length() {
    if trim_ascii(lines[idx]).length() > 0 {
      return Err(
        ParseError(
          idx + 1,
          "unexpected trailing data after " +
          n.to_string() +
          " GAL observations",
        ),
      )
    }
    idx = idx + 1
  }
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let (lnum, nids) = raw_nbr_ids[i]
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    for k = 0; k < nids.length(); k = k + 1 {
      let nid = nids[k]
      match id_to_idx.get(nid) {
        Some(j) => {
          row_n.push(j)
          row_w.push(1.0)
        }
        None =>
          return Err(
            ParseError(
              lnum,
              "unknown neighbor id '" + nid + "' referenced in GAL",
            ),
          )
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  match
    SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary) {
    Ok(w) => Ok((ids, w))
    Err(e) => Err(e)
  }
}

///|
/// Serialize a `SpatialWeights` graph into standard GeoDa / PySAL `.gal` format.
pub fn to_gal(
  w : SpatialWeights,
  ids~ : Array[String] = [],
  dataset_name~ : String = "moonbit_pysal",
) -> Result[String, PysalError] {
  let n = w.n()
  let use_ids : Array[String] = if ids.length() == 0 {
    Array::makei(n, fn(i) { i.to_string() })
  } else if ids.length() == n {
    ids
  } else {
    return Err(
      DimensionMismatch(
        "to_gal ids length " +
        ids.length().to_string() +
        " does not match weights dimension " +
        n.to_string(),
      ),
    )
  }
  let sb = StringBuilder()
  sb.write_string("0 " + n.to_string() + " " + dataset_name + " id\n")
  for i = 0; i < n; i = i + 1 {
    let nbrs = w.row_neighbors(i)
    sb.write_string(use_ids[i] + " " + nbrs.length().to_string() + "\n")
    for k = 0; k < nbrs.length(); k = k + 1 {
      if k > 0 {
        sb.write_char(' ')
      }
      sb.write_string(use_ids[nbrs[k]])
    }
    sb.write_char('\n')
  }
  Ok(sb.to_string())
}

///|
/// Parse a GeoDa / PySAL `.gwt` general/distance spatial weights file (`libpysal.io` compatible).
/// Supports header `0 <n> [dataset] [id_var]` or `<n>` followed by `<from_id> <to_id> <weight>` rows.
pub fn parse_gwt(
  text : String,
) -> Result[(Array[String], SpatialWeights), PysalError] {
  let lines = split_lines(text)
  let mut idx = 0
  while idx < lines.length() && trim_ascii(lines[idx]).length() == 0 {
    idx = idx + 1
  }
  if idx >= lines.length() {
    return Err(EmptyDataset("GWT input is empty"))
  }
  let header_line_num = idx + 1
  let htoks = split_ws_tokens(lines[idx])
  let n = if htoks.length() == 1 {
    match parse_strict_int(htoks[0], header_line_num, "GWT observation count") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
  } else if htoks.length() >= 2 {
    match parse_strict_int(htoks[1], header_line_num, "GWT observation count") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
  } else {
    return Err(ParseError(header_line_num, "malformed GWT header"))
  }
  if n < 2 {
    return Err(
      ParseError(
        header_line_num,
        "GWT observation count must be >= 2 (got " + n.to_string() + ")",
      ),
    )
  }
  idx = idx + 1
  let ids : Array[String] = []
  let id_to_idx : Map[String, Int32] = Map([])
  let ensure_id = fn(tok : String, lnum : Int32) -> Result[Int32, PysalError] {
    match id_to_idx.get(tok) {
      Some(k) => Ok(k)
      None => {
        let next_i = ids.length()
        if next_i >= n {
          return Err(
            ParseError(
              lnum,
              "GWT references more distinct IDs than declared n=" +
              n.to_string(),
            ),
          )
        }
        id_to_idx.set(tok, next_i)
        ids.push(tok)
        Ok(next_i)
      }
    }
  }
  let neighbors : Array[Array[Int32]] = Array::makei(n, fn(_i) { [] })
  let weights : Array[Array[Double]] = Array::makei(n, fn(_i) { [] })
  let mut edge_count = 0
  while idx < lines.length() {
    let lnum = idx + 1
    let trimmed = trim_ascii(lines[idx])
    idx = idx + 1
    if trimmed.length() == 0 {
      continue
    }
    let toks = split_ws_tokens(trimmed)
    if toks.length() != 3 {
      return Err(
        ParseError(
          lnum,
          "expected '<from_id> <to_id> <weight>' in GWT row (got " +
          toks.length().to_string() +
          " tokens)",
        ),
      )
    }
    let i = match ensure_id(toks[0], lnum) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let j = match ensure_id(toks[1], lnum) {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    let w_val = match parse_strict_double(toks[2], lnum, "weight") {
      Ok(v) => v
      Err(e) => return Err(e)
    }
    if w_val <= 0.0 {
      return Err(
        ParseError(
          lnum,
          "GWT weight must be strictly positive (got " + w_val.to_string() + ")",
        ),
      )
    }
    neighbors[i].push(j)
    weights[i].push(w_val)
    edge_count = edge_count + 1
  }
  if edge_count == 0 {
    return Err(EmptyDataset("GWT file contains zero weight edges"))
  }
  // Fill any unreferenced island slots deterministically
  while ids.length() < n {
    ids.push("island_" + ids.length().to_string())
  }
  match
    SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary) {
    Ok(w) => Ok((ids, w))
    Err(e) => Err(e)
  }
}

///|
/// Serialize a `SpatialWeights` graph into standard GeoDa / PySAL `.gwt` format.
pub fn to_gwt(
  w : SpatialWeights,
  ids~ : Array[String] = [],
  dataset_name~ : String = "moonbit_pysal",
) -> Result[String, PysalError] {
  let n = w.n()
  let use_ids : Array[String] = if ids.length() == 0 {
    Array::makei(n, fn(i) { i.to_string() })
  } else if ids.length() == n {
    ids
  } else {
    return Err(
      DimensionMismatch(
        "to_gwt ids length " +
        ids.length().to_string() +
        " does not match weights dimension " +
        n.to_string(),
      ),
    )
  }
  let sb = StringBuilder()
  sb.write_string("0 " + n.to_string() + " " + dataset_name + " id\n")
  for i = 0; i < n; i = i + 1 {
    let nbrs = w.row_neighbors(i)
    let wts = w.row_weights(i)
    for k = 0; k < nbrs.length(); k = k + 1 {
      sb.write_string(
        use_ids[i] + " " + use_ids[nbrs[k]] + " " + wts[k].to_string() + "\n",
      )
    }
  }
  Ok(sb.to_string())
}

///|
/// Strict `Bytes` entry point for GeoDa / PySAL `.gal` files (UTF-8 / UTF-16 LE/BE BOM).
pub fn parse_gal_bytes(
  raw : Bytes,
) -> Result[(Array[String], SpatialWeights), PysalError] {
  match decode_strict_text_bytes(raw) {
    Ok(txt) => parse_gal(txt)
    Err(err) => Err(err)
  }
}

///|
/// Strict `Bytes` entry point for GeoDa / PySAL `.gwt` files (UTF-8 / UTF-16 LE/BE BOM).
pub fn parse_gwt_bytes(
  raw : Bytes,
) -> Result[(Array[String], SpatialWeights), PysalError] {
  match decode_strict_text_bytes(raw) {
    Ok(txt) => parse_gwt(txt)
    Err(err) => Err(err)
  }
}

///|
/// Export a `SpatialDataset` as an RFC 7946 GeoJSON `FeatureCollection` (in canonical meters,
/// with `"coord_unit": "m"`), optionally attaching Local LISA (`local_i`, `lisa_p`, `lisa_cluster`)
/// and/or Getis-Ord (`g_local`, `g_z`, `g_p`, `g_cluster`) properties for web GIS maps.
pub fn export_enriched_geojson(
  dataset : SpatialDataset,
  lisa~ : LisaResult? = None,
  local_g~ : LocalGResult? = None,
) -> Result[String, PysalError] {
  let n = dataset.len()
  if n == 0 {
    return Err(EmptyDataset("cannot export empty SpatialDataset to GeoJSON"))
  }
  match lisa {
    Some(l) =>
      if l.n != n {
        return Err(
          DimensionMismatch("LisaResult dimension does not match dataset"),
        )
      }
    None => ()
  }
  match local_g {
    Some(g) =>
      if g.n != n {
        return Err(
          DimensionMismatch("LocalGResult dimension does not match dataset"),
        )
      }
    None => ()
  }
  let has_polys = dataset.polygons.length() == n
  let feats : Array[Json] = []
  for i = 0; i < n; i = i + 1 {
    let props : Map[String, Json] = Map([])
    props.set("id", Json::string(dataset.ids[i]))
    for c = 0; c < dataset.column_names.length(); c = c + 1 {
      let cname = dataset.column_names[c]
      match dataset.columns.get(cname) {
        Some(col) =>
          if i < col.length() {
            props.set(cname, Json::number(col[i]))
          }
        None => ()
      }
    }
    match lisa {
      Some(l) => {
        props.set("local_i", Json::number(l.local_i[i]))
        props.set("lisa_p", Json::number(l.p_sim[i]))
        props.set("lisa_quadrant", Json::string(l.quadrants[i].label()))
        props.set("lisa_cluster", Json::string(l.clusters[i].label()))
      }
      None => ()
    }
    match local_g {
      Some(g) => {
        props.set("g_local", Json::number(g.g_local[i]))
        props.set("g_z", Json::number(g.z_scores[i]))
        props.set("g_p", Json::number(g.p_values[i]))
        props.set("g_cluster", Json::string(g.clusters[i].label()))
      }
      None => ()
    }
    let geom : Map[String, Json] = Map([])
    if has_polys {
      let rings_j : Array[Json] = []
      let poly = dataset.polygons[i]
      for r = 0; r < poly.rings.length(); r = r + 1 {
        let ring = poly.rings[r]
        let rj : Array[Json] = []
        for v = 0; v < ring.length(); v = v + 1 {
          rj.push(
            Json::array([Json::number(ring[v].x), Json::number(ring[v].y)]),
          )
        }
        rings_j.push(Json::array(rj))
      }
      geom.set("type", Json::string("Polygon"))
      geom.set("coordinates", Json::array(rings_j))
    } else {
      geom.set("type", Json::string("Point"))
      geom.set(
        "coordinates",
        Json::array([
          Json::number(dataset.points[i].x),
          Json::number(dataset.points[i].y),
        ]),
      )
    }
    let feat : Map[String, Json] = Map([])
    feat.set("type", Json::string("Feature"))
    feat.set("id", Json::string(dataset.ids[i]))
    feat.set("properties", Json::object(props))
    feat.set("geometry", Json::object(geom))
    feats.push(Json::object(feat))
  }
  let root : Map[String, Json] = Map([])
  root.set("type", Json::string("FeatureCollection"))
  root.set("coord_unit", Json::string("m"))
  root.set("features", Json::array(feats))
  Ok(Json::object(root).stringify())
}
