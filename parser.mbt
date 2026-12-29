///|
fn trim_ascii(s : String) -> String {
  let n = s.length()
  let mut start = 0
  while start < n {
    let c = s[start].to_int()
    if c == 32 || c == 9 || c == 13 || c == 10 {
      start = start + 1
    } else {
      break
    }
  }
  let mut end = n
  while end > start {
    let c = s[end - 1].to_int()
    if c == 32 || c == 9 || c == 13 || c == 10 {
      end = end - 1
    } else {
      break
    }
  }
  if start == 0 && end == n {
    return s
  }
  let buf = StringBuilder(capacity=end - start)
  for i = start; i < end; i = i + 1 {
    match Int32::to_char(s[i].to_int()) {
      Some(ch) => buf.write_char(ch)
      None => ()
    }
  }
  buf.to_string()
}

///|
fn to_lower_ascii(s : String) -> String {
  let n = s.length()
  let buf = StringBuilder(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let code = s[i].to_int()
    let lower = if code >= 65 && code <= 90 { code + 32 } else { code }
    match Int32::to_char(lower) {
      Some(ch) => buf.write_char(ch)
      None => ()
    }
  }
  buf.to_string()
}

///|
fn split_lines(text : String) -> Array[String] {
  let out : Array[String] = []
  let n = text.length()
  let buf = StringBuilder()
  let mut i = 0
  while i < n {
    let c = text[i].to_int()
    if c == 13 {
      out.push(buf.to_string())
      buf.reset()
      if i + 1 < n && text[i + 1].to_int() == 10 {
        i = i + 2
      } else {
        i = i + 1
      }
    } else if c == 10 {
      out.push(buf.to_string())
      buf.reset()
      i = i + 1
    } else {
      match Int32::to_char(c) {
        Some(ch) => buf.write_char(ch)
        None => ()
      }
      i = i + 1
    }
  }
  out.push(buf.to_string())
  out
}

///|
fn split_csv_row(
  line : String,
  line_num : Int32,
) -> Result[Array[String], PysalError] {
  let fields : Array[String] = []
  let buf = StringBuilder()
  let n = line.length()
  let mut in_quotes = false
  let mut i = 0
  while i < n {
    let c = line[i].to_int()
    if in_quotes {
      if c == 34 {
        if i + 1 < n && line[i + 1].to_int() == 34 {
          buf.write_char('"')
          i = i + 2
        } else {
          in_quotes = false
          i = i + 1
        }
      } else {
        match Int32::to_char(c) {
          Some(ch) => buf.write_char(ch)
          None => ()
        }
        i = i + 1
      }
    } else if c == 34 {
      in_quotes = true
      i = i + 1
    } else if c == 44 {
      fields.push(trim_ascii(buf.to_string()))
      buf.reset()
      i = i + 1
    } else {
      match Int32::to_char(c) {
        Some(ch) => buf.write_char(ch)
        None => ()
      }
      i = i + 1
    }
  }
  if in_quotes {
    return Err(ParseError(line_num, "unterminated quoted CSV field"))
  }
  fields.push(trim_ascii(buf.to_string()))
  Ok(fields)
}

///|
fn parse_coord_unit_token(
  raw : String,
  line_num : Int32,
) -> Result[CoordUnit, PysalError] {
  let tok = to_lower_ascii(trim_ascii(raw))
  if tok == "m" || tok == "meter" || tok == "meters" {
    Ok(Meters)
  } else if tok == "km" || tok == "kilometer" || tok == "kilometers" {
    Ok(Kilometers)
  } else if tok == "ft" || tok == "foot" || tok == "feet" {
    Ok(Feet)
  } else {
    Err(
      ParseError(
        line_num,
        "unsupported COORD_UNIT '" +
        trim_ascii(raw) +
        "' (expected m, km, or ft)",
      ),
    )
  }
}

///|
fn parse_strict_double(
  tok : String,
  line_num : Int32,
  col_name : String,
) -> Result[Double, PysalError] {
  let clean = trim_ascii(tok)
  if clean.length() == 0 {
    return Err(
      ParseError(line_num, "empty numeric value in column '" + col_name + "'"),
    )
  }
  let res : Result[Double, Error] = Ok(@string.parse_double(clean)) catch {
    e => Err(e)
  }
  match res {
    Ok(v) =>
      if v.is_nan() || v.is_inf() {
        Err(
          ParseError(
            line_num,
            "non-finite numeric value '" +
            clean +
            "' in column '" +
            col_name +
            "'",
          ),
        )
      } else {
        Ok(v)
      }
    Err(_) =>
      Err(
        ParseError(
          line_num,
          "invalid numeric value '" + clean + "' in column '" + col_name + "'",
        ),
      )
  }
}

///|
fn find_colon(s : String) -> Int32 {
  let n = s.length()
  for i = 0; i < n; i = i + 1 {
    if s[i].to_int() == 58 {
      return i
    }
  }
  -1
}

///|
fn slice_ascii(s : String, start : Int32, end : Int32) -> String {
  let buf = StringBuilder(capacity=if end > start { end - start } else { 0 })
  for i = start; i < end && i < s.length(); i = i + 1 {
    match Int32::to_char(s[i].to_int()) {
      Some(ch) => buf.write_char(ch)
      None => ()
    }
  }
  buf.to_string()
}

///|
/// Parse a structured spatial CSV string into a canonicalized `SpatialDataset`.
/// Supports `# COORD_UNIT: m | km | ft` (defaulting to `m` if absent), scaling all `(x, y)`
/// coordinates into canonical meters for exact unit invariance. Fails closed on unknown
/// semantic directives (`# UNIT:`, `# SCALE:`, `# MODE:`, `# ENDIAN:`, `# DATATYPE:`, etc.),
/// malformed numbers, missing `x`/`y`, or ragged rows.
pub fn parse_spatial_csv(text : String) -> Result[SpatialDataset, PysalError] {
  let lines = split_lines(text)
  let mut unit = Meters
  let mut seen_unit = false
  let mut header_idx = -1
  let mut headers : Array[String] = []
  for idx = 0; idx < lines.length(); idx = idx + 1 {
    let line_num = idx + 1
    let trimmed = trim_ascii(lines[idx])
    if trimmed.length() == 0 {
      continue
    }
    if trimmed[0].to_int() == 35 {
      // Directive or comment line beginning with '#'
      let body = trim_ascii(slice_ascii(trimmed, 1, trimmed.length()))
      let colon = find_colon(body)
      if colon > 0 {
        let key = to_lower_ascii(trim_ascii(slice_ascii(body, 0, colon)))
        let val = trim_ascii(slice_ascii(body, colon + 1, body.length()))
        if key == "coord_unit" {
          if seen_unit {
            return Err(ParseError(line_num, "duplicate COORD_UNIT directive"))
          }
          match parse_coord_unit_token(val, line_num) {
            Ok(u) => {
              unit = u
              seen_unit = true
            }
            Err(err) => return Err(err)
          }
        } else if key == "dataset" ||
          key == "description" ||
          key == "source" ||
          key == "note" {
          // Documented non-scaling textual metadata headers
          continue
        } else {
          return Err(
            ParseError(
              line_num,
              "unrecognized metadata directive '# " +
              slice_ascii(body, 0, colon) +
              ":' (fail-closed parser rejects unsupported semantic directives)",
            ),
          )
        }
      }
      continue
    }
    // First non-comment line is the CSV header
    match split_csv_row(trimmed, line_num) {
      Ok(cols) => {
        headers = cols
        header_idx = idx
        break
      }
      Err(err) => return Err(err)
    }
  }
  if header_idx < 0 || headers.length() < 2 {
    return Err(
      EmptyDataset("CSV input missing header with at least x and y columns"),
    )
  }
  let mut id_col = -1
  let mut x_col = -1
  let mut y_col = -1
  let attr_indices : Array[Int32] = []
  let attr_names : Array[String] = []
  let seen_attr : Map[String, Bool] = Map([])
  for c = 0; c < headers.length(); c = c + 1 {
    let raw_name = headers[c]
    let lower = to_lower_ascii(raw_name)
    if raw_name.length() == 0 {
      return Err(ParseError(header_idx + 1, "empty CSV header column name"))
    }
    if lower == "id" || lower == "region_id" || lower == "zone" {
      if id_col >= 0 {
        return Err(ParseError(header_idx + 1, "duplicate id column"))
      }
      id_col = c
    } else if lower == "x" || lower == "lon" || lower == "easting" {
      if x_col >= 0 {
        return Err(ParseError(header_idx + 1, "duplicate x coordinate column"))
      }
      x_col = c
    } else if lower == "y" || lower == "lat" || lower == "northing" {
      if y_col >= 0 {
        return Err(ParseError(header_idx + 1, "duplicate y coordinate column"))
      }
      y_col = c
    } else {
      match seen_attr.get(raw_name) {
        Some(_) =>
          return Err(
            ParseError(
              header_idx + 1,
              "duplicate CSV attribute column '" + raw_name + "'",
            ),
          )
        None => {
          seen_attr.set(raw_name, true)
          attr_indices.push(c)
          attr_names.push(raw_name)
        }
      }
    }
  }
  if x_col < 0 || y_col < 0 {
    return Err(
      ParseError(
        header_idx + 1,
        "CSV header must include both 'x' and 'y' coordinate columns",
      ),
    )
  }
  let ids : Array[String] = []
  let points : Array[Point2D] = []
  let columns : Map[String, Array[Double]] = Map([])
  for a = 0; a < attr_names.length(); a = a + 1 {
    columns.set(attr_names[a], [])
  }
  let scale = unit.to_meters_factor()
  let expected_cols = headers.length()
  for idx = header_idx + 1; idx < lines.length(); idx = idx + 1 {
    let line_num = idx + 1
    let trimmed = trim_ascii(lines[idx])
    if trimmed.length() == 0 {
      continue
    }
    if trimmed[0].to_int() == 35 {
      return Err(
        ParseError(
          line_num, "unexpected '#' directive/comment inside CSV data rows",
        ),
      )
    }
    let fields = match split_csv_row(trimmed, line_num) {
      Ok(f) => f
      Err(err) => return Err(err)
    }
    if fields.length() != expected_cols {
      return Err(
        ParseError(
          line_num,
          "expected " +
          expected_cols.to_string() +
          " CSV columns, got " +
          fields.length().to_string(),
        ),
      )
    }
    let row_id = if id_col >= 0 {
      if fields[id_col].length() == 0 {
        return Err(ParseError(line_num, "empty id value"))
      }
      fields[id_col]
    } else {
      ids.length().to_string()
    }
    let xv = match
      parse_strict_double(fields[x_col], line_num, headers[x_col]) {
      Ok(v) => v * scale
      Err(err) => return Err(err)
    }
    let yv = match
      parse_strict_double(fields[y_col], line_num, headers[y_col]) {
      Ok(v) => v * scale
      Err(err) => return Err(err)
    }
    ids.push(row_id)
    points.push({ x: xv, y: yv, })
    for a = 0; a < attr_indices.length(); a = a + 1 {
      let col_idx = attr_indices[a]
      let col_name = attr_names[a]
      let num = match parse_strict_double(fields[col_idx], line_num, col_name) {
        Ok(v) => v
        Err(err) => return Err(err)
      }
      match columns.get(col_name) {
        Some(arr) => arr.push(num)
        None =>
          return Err(ParseError(line_num, "internal column lookup mismatch"))
      }
    }
  }
  if ids.length() == 0 {
    return Err(EmptyDataset("CSV dataset contains zero data rows"))
  }
  Ok({ ids, points, polygons: [], unit, column_names: attr_names, columns, })
}

///|
fn parse_geojson_point(
  j : Json,
  scale : Double,
  ctx : String,
) -> Result[Point2D, PysalError] {
  match j {
    Array(coords) =>
      if coords.length() < 2 {
        Err(ParseError(1, ctx + ": coordinate pair requires at least [x, y]"))
      } else {
        let xv = match coords[0] {
          Number(v, ..) =>
            if v.is_nan() || v.is_inf() {
              return Err(ParseError(1, ctx + ": non-finite x coordinate"))
            } else {
              v * scale
            }
          Null =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
          True =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
          False =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
          String(_) =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
          Array(_) =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
          Object(_) =>
            return Err(ParseError(1, ctx + ": x coordinate must be number"))
        }
        let yv = match coords[1] {
          Number(v, ..) =>
            if v.is_nan() || v.is_inf() {
              return Err(ParseError(1, ctx + ": non-finite y coordinate"))
            } else {
              v * scale
            }
          Null =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
          True =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
          False =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
          String(_) =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
          Array(_) =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
          Object(_) =>
            return Err(ParseError(1, ctx + ": y coordinate must be number"))
        }
        Ok({ x: xv, y: yv, })
      }
    Null => Err(ParseError(1, ctx + ": expected coordinate array"))
    True => Err(ParseError(1, ctx + ": expected coordinate array"))
    False => Err(ParseError(1, ctx + ": expected coordinate array"))
    Number(_, ..) => Err(ParseError(1, ctx + ": expected coordinate array"))
    String(_) => Err(ParseError(1, ctx + ": expected coordinate array"))
    Object(_) => Err(ParseError(1, ctx + ": expected coordinate array"))
  }
}

///|
fn parse_geojson_ring(
  j : Json,
  scale : Double,
  ctx : String,
) -> Result[Array[Point2D], PysalError] {
  match j {
    Array(pts_json) => {
      if pts_json.length() < 4 {
        return Err(
          ParseError(
            1,
            ctx + ": GeoJSON LinearRing requires at least 4 positions",
          ),
        )
      }
      let ring : Array[Point2D] = []
      for i = 0; i < pts_json.length(); i = i + 1 {
        match parse_geojson_point(pts_json[i], scale, ctx) {
          Ok(pt) => ring.push(pt)
          Err(err) => return Err(err)
        }
      }
      let first = ring[0]
      let last = ring[ring.length() - 1]
      if euclid_dist(first, last) >
        1.0e-6 * (if scale > 1.0 { scale } else { 1.0 }) {
        return Err(
          ParseError(
            1,
            ctx +
            ": GeoJSON LinearRing must be closed (first position must equal last position)",
          ),
        )
      }
      Ok(ring)
    }
    Null => Err(ParseError(1, ctx + ": expected ring coordinate array"))
    True => Err(ParseError(1, ctx + ": expected ring coordinate array"))
    False => Err(ParseError(1, ctx + ": expected ring coordinate array"))
    Number(_, ..) =>
      Err(ParseError(1, ctx + ": expected ring coordinate array"))
    String(_) => Err(ParseError(1, ctx + ": expected ring coordinate array"))
    Object(_) => Err(ParseError(1, ctx + ": expected ring coordinate array"))
  }
}

///|
/// Signed double area and centroid of a polygon outer ring.
fn ring_area_and_centroid(ring : Array[Point2D]) -> (Double, Point2D) {
  let m = ring.length()
  if m == 0 {
    return (0.0, { x: 0.0, y: 0.0, })
  }
  let mut area2 = 0.0
  let mut cx = 0.0
  let mut cy = 0.0
  for i = 0; i < m - 1; i = i + 1 {
    let p0 = ring[i]
    let p1 = ring[i + 1]
    let cross = p0.x * p1.y - p1.x * p0.y
    area2 = area2 + cross
    cx = cx + (p0.x + p1.x) * cross
    cy = cy + (p0.y + p1.y) * cross
  }
  if area2.abs() > 1.0e-12 {
    (0.5 * area2.abs(), { x: cx / (3.0 * area2), y: cy / (3.0 * area2), })
  } else {
    let mut sx = 0.0
    let mut sy = 0.0
    for i = 0; i < m; i = i + 1 {
      sx = sx + ring[i].x
      sy = sy + ring[i].y
    }
    (0.0, { x: sx / m.to_double(), y: sy / m.to_double(), })
  }
}

///|
/// Shoelace centroid of a polygon outer ring (fallback to vertex mean if degenerate area).
fn ring_centroid(ring : Array[Point2D]) -> Point2D {
  let (_, c) = ring_area_and_centroid(ring)
  c
}

///|
/// Parse a GeoJSON `FeatureCollection` (`Point`, `Polygon`, or `MultiPolygon`) with optional
/// top-level `"coord_unit": "m" | "km" | "ft"` into a canonicalized `SpatialDataset`.
pub fn parse_geojson(text : String) -> Result[SpatialDataset, PysalError] {
  let parsed : Result[Json, Error] = Ok(@json.parse(text)) catch { e => Err(e) }
  let root = match parsed {
    Ok(j) => j
    Err(err) => return Err(ParseError(1, "invalid JSON: " + err.to_string()))
  }
  let obj = match root {
    Object(m) => m
    Null => return Err(ParseError(1, "GeoJSON root must be a JSON object"))
    True => return Err(ParseError(1, "GeoJSON root must be a JSON object"))
    False => return Err(ParseError(1, "GeoJSON root must be a JSON object"))
    Number(_, ..) =>
      return Err(ParseError(1, "GeoJSON root must be a JSON object"))
    String(_) => return Err(ParseError(1, "GeoJSON root must be a JSON object"))
    Array(_) => return Err(ParseError(1, "GeoJSON root must be a JSON object"))
  }
  match obj.get("type") {
    Some(String(t)) =>
      if t != "FeatureCollection" {
        return Err(
          ParseError(
            1,
            "unsupported GeoJSON root type '" +
            t +
            "' (expected FeatureCollection)",
          ),
        )
      }
    Some(_) => return Err(ParseError(1, "GeoJSON 'type' must be a string"))
    None => return Err(ParseError(1, "GeoJSON missing required 'type' field"))
  }
  // Fail closed on unsupported top-level semantic directives (prevent silent unit/CRS blindness)
  let forbidden_keys : Array[String] = [
    "unit", "units", "scale", "crs", "srid", "mode", "datatype", "endian",
  ]
  for fi = 0; fi < forbidden_keys.length(); fi = fi + 1 {
    let fk = forbidden_keys[fi]
    match obj.get(fk) {
      Some(_) =>
        return Err(
          ParseError(
            1,
            "unsupported GeoJSON semantic key '" +
            fk +
            "' (use 'coord_unit': 'm' | 'km' | 'ft' with projected Cartesian coordinates)",
          ),
        )
      None => ()
    }
  }
  let unit = match obj.get("coord_unit") {
    Some(String(u_str)) =>
      match parse_coord_unit_token(u_str, 1) {
        Ok(u) => u
        Err(err) => return Err(err)
      }
    Some(_) =>
      return Err(ParseError(1, "GeoJSON 'coord_unit' must be a string"))
    None => Meters
  }
  let scale = unit.to_meters_factor()
  let features = match obj.get("features") {
    Some(Array(fs)) => fs
    Some(_) =>
      return Err(ParseError(1, "GeoJSON 'features' must be a JSON array"))
    None =>
      return Err(ParseError(1, "GeoJSON missing required 'features' array"))
  }
  if features.length() == 0 {
    return Err(EmptyDataset("GeoJSON FeatureCollection contains zero features"))
  }
  let ids : Array[String] = []
  let points : Array[Point2D] = []
  let polygons : Array[Polygon2D] = []
  let mut seen_point = false
  let mut seen_poly = false
  let mut col_names : Array[String] = []
  let columns : Map[String, Array[Double]] = Map([])
  for idx = 0; idx < features.length(); idx = idx + 1 {
    let ctx = "feature[" + idx.to_string() + "]"
    let fobj = match features[idx] {
      Object(m) => m
      Null => return Err(ParseError(1, ctx + " must be a JSON object"))
      True => return Err(ParseError(1, ctx + " must be a JSON object"))
      False => return Err(ParseError(1, ctx + " must be a JSON object"))
      Number(_, ..) => return Err(ParseError(1, ctx + " must be a JSON object"))
      String(_) => return Err(ParseError(1, ctx + " must be a JSON object"))
      Array(_) => return Err(ParseError(1, ctx + " must be a JSON object"))
    }
    let props = match fobj.get("properties") {
      Some(Object(pm)) => pm
      Some(Null) => (Map([]) : Map[String, Json])
      Some(_) =>
        return Err(ParseError(1, ctx + ".properties must be object or null"))
      None => (Map([]) : Map[String, Json])
    }
    let fid = match fobj.get("id") {
      Some(String(s)) => s
      Some(Number(v, ..)) => v.to_int().to_string()
      Some(_) => return Err(ParseError(1, ctx + ".id must be string or number"))
      None =>
        match props.get("id") {
          Some(String(s)) => s
          Some(Number(v, ..)) => v.to_int().to_string()
          Some(_) => idx.to_string()
          None => idx.to_string()
        }
    }
    let geom = match fobj.get("geometry") {
      Some(Object(gm)) => gm
      Some(_) => return Err(ParseError(1, ctx + ".geometry must be object"))
      None => return Err(ParseError(1, ctx + " missing geometry"))
    }
    let gtype = match geom.get("type") {
      Some(String(s)) => s
      Some(_) =>
        return Err(ParseError(1, ctx + ".geometry.type must be string"))
      None => return Err(ParseError(1, ctx + ".geometry missing type"))
    }
    let coords_j = match geom.get("coordinates") {
      Some(c) => c
      None => return Err(ParseError(1, ctx + ".geometry missing coordinates"))
    }
    if gtype == "Point" {
      if seen_poly {
        return Err(
          ParseError(
            1,
            ctx +
            ": mixed Point and Polygon geometries in one FeatureCollection are disallowed",
          ),
        )
      }
      seen_point = true
      match parse_geojson_point(coords_j, scale, ctx) {
        Ok(pt) => points.push(pt)
        Err(err) => return Err(err)
      }
    } else if gtype == "Polygon" {
      if seen_point {
        return Err(
          ParseError(
            1,
            ctx +
            ": mixed Point and Polygon geometries in one FeatureCollection are disallowed",
          ),
        )
      }
      seen_poly = true
      let rings_json = match coords_j {
        Array(rs) => rs
        Null =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
        True =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
        False =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
        Number(_, ..) =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
        String(_) =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
        Object(_) =>
          return Err(ParseError(1, ctx + ": Polygon coordinates must be array"))
      }
      if rings_json.length() == 0 {
        return Err(ParseError(1, ctx + ": Polygon has zero rings"))
      }
      let rings : Array[Array[Point2D]] = []
      for r = 0; r < rings_json.length(); r = r + 1 {
        match parse_geojson_ring(rings_json[r], scale, ctx) {
          Ok(ring) => rings.push(ring)
          Err(err) => return Err(err)
        }
      }
      points.push(ring_centroid(rings[0]))
      polygons.push({ id: fid, rings, })
    } else if gtype == "MultiPolygon" {
      if seen_point {
        return Err(
          ParseError(
            1,
            ctx +
            ": mixed Point and MultiPolygon geometries in one FeatureCollection are disallowed",
          ),
        )
      }
      seen_poly = true
      let polys_json = match coords_j {
        Array(ps) => ps
        Null =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
        True =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
        False =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
        Number(_, ..) =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
        String(_) =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
        Object(_) =>
          return Err(
            ParseError(1, ctx + ": MultiPolygon coordinates must be array"),
          )
      }
      if polys_json.length() == 0 {
        return Err(ParseError(1, ctx + ": MultiPolygon is empty"))
      }
      let rings : Array[Array[Point2D]] = []
      let mut total_area = 0.0
      let mut w_cx = 0.0
      let mut w_cy = 0.0
      for p = 0; p < polys_json.length(); p = p + 1 {
        let p_rings = match polys_json[p] {
          Array(rs) => rs
          Null =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
          True =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
          False =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
          Number(_, ..) =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
          String(_) =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
          Object(_) =>
            return Err(ParseError(1, ctx + ": invalid MultiPolygon ring list"))
        }
        for r = 0; r < p_rings.length(); r = r + 1 {
          match parse_geojson_ring(p_rings[r], scale, ctx) {
            Ok(ring) => {
              if r == 0 {
                let (a, c) = ring_area_and_centroid(ring)
                total_area = total_area + a
                w_cx = w_cx + a * c.x
                w_cy = w_cy + a * c.y
              }
              rings.push(ring)
            }
            Err(err) => return Err(err)
          }
        }
      }
      if rings.length() == 0 {
        return Err(ParseError(1, ctx + ": MultiPolygon has zero rings"))
      }
      let mp_centroid : Point2D = if total_area > 1.0e-12 {
        { x: w_cx / total_area, y: w_cy / total_area, }
      } else {
        ring_centroid(rings[0])
      }
      points.push(mp_centroid)
      polygons.push({ id: fid, rings, })
    } else {
      return Err(
        ParseError(
          1,
          ctx +
          ": unsupported GeoJSON geometry type '" +
          gtype +
          "' (supported: Point, Polygon, MultiPolygon)",
        ),
      )
    }
    ids.push(fid)
    // Extract numeric properties cleanly and consistently across features
    if idx == 0 {
      let keys : Array[String] = []
      props.each(fn(k, v) {
        if k != "id" {
          match v {
            Number(_, ..) => keys.push(k)
            Null => ()
            True => ()
            False => ()
            String(_) => ()
            Array(_) => ()
            Object(_) => ()
          }
        }
      })
      keys.sort_by(fn(a, b) { a.compare(b) })
      col_names = keys
      for c = 0; c < col_names.length(); c = c + 1 {
        columns.set(col_names[c], [])
      }
    }
    for c = 0; c < col_names.length(); c = c + 1 {
      let cname = col_names[c]
      match props.get(cname) {
        Some(Number(v, ..)) =>
          if v.is_nan() || v.is_inf() {
            return Err(
              ParseError(1, ctx + ": non-finite property '" + cname + "'"),
            )
          } else {
            match columns.get(cname) {
              Some(arr) => arr.push(v)
              None => return Err(ParseError(1, "internal column mismatch"))
            }
          }
        Some(_) =>
          return Err(
            ParseError(
              1,
              ctx +
              ": property '" +
              cname +
              "' must be numeric across all features",
            ),
          )
        None =>
          return Err(
            ParseError(1, ctx + ": missing numeric property '" + cname + "'"),
          )
      }
    }
  }
  Ok({ ids, points, polygons, unit, column_names: col_names, columns, })
}

///|
/// Strict `Bytes` entry point for spatial CSV (UTF-8 / UTF-8 BOM / UTF-16 LE BOM / UTF-16 BE BOM).
pub fn parse_spatial_csv_bytes(
  raw : Bytes,
) -> Result[SpatialDataset, PysalError] {
  match decode_strict_text_bytes(raw) {
    Ok(txt) => parse_spatial_csv(txt)
    Err(err) => Err(err)
  }
}

///|
/// Strict `Bytes` entry point for GeoJSON FeatureCollection (UTF-8 / UTF-16 LE/BE BOM).
pub fn parse_geojson_bytes(raw : Bytes) -> Result[SpatialDataset, PysalError] {
  match decode_strict_text_bytes(raw) {
    Ok(txt) => parse_geojson(txt)
    Err(err) => Err(err)
  }
}

///|
/// Auto-detecting strict `Bytes` spatial parser (GeoJSON if trimmed text starts with `{`, else CSV).
pub fn parse_spatial_bytes(raw : Bytes) -> Result[SpatialDataset, PysalError] {
  match decode_strict_text_bytes(raw) {
    Err(err) => Err(err)
    Ok(txt) => {
      let trimmed = trim_ascii(txt)
      if trimmed.length() == 0 {
        return Err(EmptyDataset("empty spatial input"))
      }
      if trimmed[0].to_int() == 123 {
        parse_geojson(txt)
      } else {
        parse_spatial_csv(txt)
      }
    }
  }
}
