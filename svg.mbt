///|
fn xml_escape(s : String) -> String {
  let buf = StringBuilder(capacity=s.length() + 8)
  for i = 0; i < s.length(); i = i + 1 {
    let code = s[i].to_int()
    if code == 38 {
      buf.write_string("&amp;")
    } else if code == 60 {
      buf.write_string("&lt;")
    } else if code == 62 {
      buf.write_string("&gt;")
    } else if code == 34 {
      buf.write_string("&quot;")
    } else if code == 39 {
      buf.write_string("&#39;")
    } else {
      match Int32::to_char(code) {
        Some(ch) => buf.write_char(ch)
        None => ()
      }
    }
  }
  buf.to_string()
}

///|
fn fmt_fixed(v : Double, decimals : Int32) -> String {
  if v.is_nan() {
    return "NaN"
  }
  if v.is_inf() {
    return if v > 0.0 { "Infinity" } else { "-Infinity" }
  }
  let neg = v < 0.0
  let av = v.abs()
  let mut scale = 1.0
  for _i = 0; _i < decimals; _i = _i + 1 {
    scale = scale * 10.0
  }
  let scaled = (av * scale + 0.5).floor().to_int64()
  let scale_i = scale.to_int64()
  let int_part = scaled / scale_i
  let frac_part = scaled % scale_i
  let buf = StringBuilder()
  if neg && scaled > 0L {
    buf.write_char('-')
  }
  buf.write_string(int_part.to_string())
  if decimals > 0 {
    buf.write_char('.')
    let frac_s = frac_part.to_string()
    let pad = decimals - frac_s.length()
    for _p = 0; _p < pad; _p = _p + 1 {
      buf.write_char('0')
    }
    buf.write_string(frac_s)
  }
  buf.to_string()
}

///|
fn lisa_color(q : LisaQuadrant) -> String {
  match q {
    HH => "#d62728"
    LL => "#1f77b4"
    HL => "#ff7f0e"
    LH => "#17becf"
    NotSignificant => "#9aa5b1"
  }
}

///|
/// Render an offline 3-panel SVG spatial analytics figure:
/// 1. Moran Scatterplot (`z` vs `Wz`) with regression slope `= I_global`,
/// 2. 2D LISA Cluster Choropleth (if polygons present) or Bubble Map (`HH/LL/HL/LH/NS`),
/// 3. Ripley's Besag `L(r) - r` plot with CSR Monte Carlo envelope (when `ripley` is provided,
///    or LISA cluster bar chart when `ripley` is `None`).
pub fn render_spatial_svg(
  title : String,
  dataset : SpatialDataset,
  moran : MoranResult,
  lisa : LisaResult,
  ripley~ : RipleyResult? = None,
) -> String {
  let width = 1140
  let height = 400
  let buf = StringBuilder(capacity=8192)
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " +
    width.to_string() +
    " " +
    height.to_string() +
    "\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\">\n",
  )
  buf.write_string(
    "<rect x=\"0\" y=\"0\" width=\"" +
    width.to_string() +
    "\" height=\"" +
    height.to_string() +
    "\" fill=\"#f8fafc\"/>\n",
  )
  buf.write_string(
    "<text x=\"24\" y=\"30\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"17\" font-weight=\"700\" fill=\"#0f172a\">" +
    xml_escape(title) +
    "</text>\n",
  )
  buf.write_string(
    "<text x=\"24\" y=\"49\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"12\" fill=\"#475569\">n=" +
    dataset.len().to_string() +
    " | Global Moran I=" +
    fmt_fixed(moran.i_stat, 4) +
    " (z=" +
    fmt_fixed(moran.z_norm, 2) +
    ", p_sim=" +
    fmt_fixed(moran.p_sim, 4) +
    ") | LISA HH=" +
    lisa.hh_count.to_string() +
    " LL=" +
    lisa.ll_count.to_string() +
    " HL=" +
    lisa.hl_count.to_string() +
    " LH=" +
    lisa.lh_count.to_string() +
    "</text>\n",
  )
  // --- Panel 1: Moran Scatterplot (x: 24..364, y: 70..350) ---
  let p1_x = 48.0
  let p1_y = 78.0
  let p1_w = 296.0
  let p1_h = 266.0
  buf.write_string(
    "<rect x=\"24\" y=\"64\" width=\"344\" height=\"312\" rx=\"8\" fill=\"#ffffff\" stroke=\"#cbd5e1\"/>\n",
  )
  buf.write_string(
    "<text x=\"40\" y=\"84\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"13\" font-weight=\"600\" fill=\"#1e293b\">Moran Scatterplot (slope = " +
    fmt_fixed(moran.i_stat, 4) +
    ")</text>\n",
  )
  let mut max_abs = 1.0
  for i = 0; i < lisa.n; i = i + 1 {
    let az = lisa.z_values[i].abs()
    let aw = lisa.lag_z_values[i].abs()
    if az > max_abs {
      max_abs = az
    }
    if aw > max_abs {
      max_abs = aw
    }
  }
  max_abs = max_abs * 1.15
  let map_p1_x = fn(v : Double) -> Double {
    p1_x + (v + max_abs) / (2.0 * max_abs) * p1_w
  }
  let map_p1_y = fn(v : Double) -> Double {
    p1_y + 18.0 + (max_abs - v) / (2.0 * max_abs) * (p1_h - 18.0)
  }
  let cx0 = map_p1_x(0.0)
  let cy0 = map_p1_y(0.0)
  buf.write_string(
    "<line x1=\"" +
    fmt_fixed(p1_x, 1) +
    "\" y1=\"" +
    fmt_fixed(cy0, 1) +
    "\" x2=\"" +
    fmt_fixed(p1_x + p1_w, 1) +
    "\" y2=\"" +
    fmt_fixed(cy0, 1) +
    "\" stroke=\"#cbd5e1\" stroke-dasharray=\"4,3\"/>\n",
  )
  buf.write_string(
    "<line x1=\"" +
    fmt_fixed(cx0, 1) +
    "\" y1=\"" +
    fmt_fixed(p1_y + 18.0, 1) +
    "\" x2=\"" +
    fmt_fixed(cx0, 1) +
    "\" y2=\"" +
    fmt_fixed(p1_y + p1_h, 1) +
    "\" stroke=\"#cbd5e1\" stroke-dasharray=\"4,3\"/>\n",
  )
  // Regression line Wz = I * z clipped to [-max_abs, max_abs]
  let lx1 = -max_abs * 0.9
  let ly1 = moran.i_stat * lx1
  let lx2 = max_abs * 0.9
  let ly2 = moran.i_stat * lx2
  let clamp_y = fn(v : Double) -> Double {
    if v > max_abs {
      max_abs
    } else if v < -max_abs {
      -max_abs
    } else {
      v
    }
  }
  buf.write_string(
    "<line x1=\"" +
    fmt_fixed(map_p1_x(lx1), 1) +
    "\" y1=\"" +
    fmt_fixed(map_p1_y(clamp_y(ly1)), 1) +
    "\" x2=\"" +
    fmt_fixed(map_p1_x(lx2), 1) +
    "\" y2=\"" +
    fmt_fixed(map_p1_y(clamp_y(ly2)), 1) +
    "\" stroke=\"#0f172a\" stroke-width=\"2\"/>\n",
  )
  for i = 0; i < lisa.n; i = i + 1 {
    let px = map_p1_x(lisa.z_values[i])
    let py = map_p1_y(lisa.lag_z_values[i])
    buf.write_string(
      "<circle cx=\"" +
      fmt_fixed(px, 1) +
      "\" cy=\"" +
      fmt_fixed(py, 1) +
      "\" r=\"4.2\" fill=\"" +
      lisa_color(lisa.clusters[i]) +
      "\" fill-opacity=\"0.85\" stroke=\"#ffffff\" stroke-width=\"0.8\"/>\n",
    )
  }
  buf.write_string(
    "<text x=\"175\" y=\"365\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"11\" fill=\"#64748b\">Standardized z</text>\n",
  )
  // --- Panel 2: 2D LISA Choropleth / Bubble Map (x: 384..744) ---
  buf.write_string(
    "<rect x=\"384\" y=\"64\" width=\"364\" height=\"312\" rx=\"8\" fill=\"#ffffff\" stroke=\"#cbd5e1\"/>\n",
  )
  buf.write_string(
    "<text x=\"400\" y=\"84\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"13\" font-weight=\"600\" fill=\"#1e293b\">2D LISA Cluster Map (alpha=" +
    fmt_fixed(lisa.alpha, 2) +
    ")</text>\n",
  )
  let p2_x = 408.0
  let p2_y = 98.0
  let p2_w = 316.0
  let p2_h = 232.0
  let mut min_x = @double.max_value
  let mut max_x = -@double.max_value
  let mut min_y = @double.max_value
  let mut max_y = -@double.max_value
  if dataset.polygons.length() == dataset.len() && dataset.polygons.length() > 0 {
    for i = 0; i < dataset.polygons.length(); i = i + 1 {
      let rings = dataset.polygons[i].rings
      for r = 0; r < rings.length(); r = r + 1 {
        for v = 0; v < rings[r].length(); v = v + 1 {
          let pt = rings[r][v]
          if pt.x < min_x {
            min_x = pt.x
          }
          if pt.x > max_x {
            max_x = pt.x
          }
          if pt.y < min_y {
            min_y = pt.y
          }
          if pt.y > max_y {
            max_y = pt.y
          }
        }
      }
    }
  } else {
    for i = 0; i < dataset.points.length(); i = i + 1 {
      let pt = dataset.points[i]
      if pt.x < min_x {
        min_x = pt.x
      }
      if pt.x > max_x {
        max_x = pt.x
      }
      if pt.y < min_y {
        min_y = pt.y
      }
      if pt.y > max_y {
        max_y = pt.y
      }
    }
  }
  let span_x = if max_x - min_x > 1.0e-12 { max_x - min_x } else { 1.0 }
  let span_y = if max_y - min_y > 1.0e-12 { max_y - min_y } else { 1.0 }
  let map_p2_x = fn(x : Double) -> Double { p2_x + (x - min_x) / span_x * p2_w }
  let map_p2_y = fn(y : Double) -> Double { p2_y + (max_y - y) / span_y * p2_h }
  if dataset.polygons.length() == dataset.len() && dataset.polygons.length() > 0 {
    for i = 0; i < dataset.polygons.length(); i = i + 1 {
      let rings = dataset.polygons[i].rings
      for r = 0; r < rings.length(); r = r + 1 {
        let ring = rings[r]
        let pbuf = StringBuilder()
        for v = 0; v < ring.length(); v = v + 1 {
          if v > 0 {
            pbuf.write_char(' ')
          }
          pbuf.write_string(fmt_fixed(map_p2_x(ring[v].x), 1))
          pbuf.write_char(',')
          pbuf.write_string(fmt_fixed(map_p2_y(ring[v].y), 1))
        }
        buf.write_string(
          "<polygon points=\"" +
          pbuf.to_string() +
          "\" fill=\"" +
          lisa_color(lisa.clusters[i]) +
          "\" fill-opacity=\"0.82\" stroke=\"#ffffff\" stroke-width=\"1.2\"/>\n",
        )
      }
    }
  } else {
    let mut max_li = 0.1
    for i = 0; i < lisa.n; i = i + 1 {
      let a = lisa.local_i[i].abs()
      if a > max_li {
        max_li = a
      }
    }
    for i = 0; i < dataset.points.length(); i = i + 1 {
      let pt = dataset.points[i]
      let rad = 4.0 + 7.0 * (lisa.local_i[i].abs() / max_li).sqrt()
      buf.write_string(
        "<circle cx=\"" +
        fmt_fixed(map_p2_x(pt.x), 1) +
        "\" cy=\"" +
        fmt_fixed(map_p2_y(pt.y), 1) +
        "\" r=\"" +
        fmt_fixed(rad, 1) +
        "\" fill=\"" +
        lisa_color(lisa.clusters[i]) +
        "\" fill-opacity=\"0.85\" stroke=\"#ffffff\" stroke-width=\"1\"/>\n",
      )
    }
  }
  // Compact LISA legend at bottom of Panel 2
  let legend : Array[(String, String, Int32)] = [
    ("HH", "#d62728", 408),
    ("LL", "#1f77b4", 468),
    ("HL", "#ff7f0e", 528),
    ("LH", "#17becf", 588),
    ("NS", "#9aa5b1", 648),
  ]
  for k = 0; k < legend.length(); k = k + 1 {
    let (lbl, col, lx) = legend[k]
    buf.write_string(
      "<rect x=\"" +
      lx.to_string() +
      "\" y=\"350\" width=\"10\" height=\"10\" rx=\"2\" fill=\"" +
      col +
      "\"/>\n",
    )
    buf.write_string(
      "<text x=\"" +
      (lx + 14).to_string() +
      "\" y=\"359\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"11\" fill=\"#334155\">" +
      lbl +
      "</text>\n",
    )
  }
  // --- Panel 3: Ripley L(r) - r or LISA summary bars (x: 764..1116) ---
  buf.write_string(
    "<rect x=\"764\" y=\"64\" width=\"352\" height=\"312\" rx=\"8\" fill=\"#ffffff\" stroke=\"#cbd5e1\"/>\n",
  )
  match ripley {
    Some(rip) => {
      buf.write_string(
        "<text x=\"780\" y=\"84\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"13\" font-weight=\"600\" fill=\"#1e293b\">Ripley Besag L(r) - r (" +
        rip.correction.code() +
        ")</text>\n",
      )
      let p3_x = 796.0
      let p3_y = 102.0
      let p3_w = 296.0
      let p3_h = 236.0
      let m = rip.radii.length()
      if m >= 2 {
        let r_min = rip.radii[0]
        let r_max = rip.radii[m - 1]
        let r_span = if r_max - r_min > 1.0e-12 { r_max - r_min } else { 1.0 }
        let mut y_lo = -1.0
        let mut y_hi = 1.0
        for i = 0; i < m; i = i + 1 {
          let v = rip.l_minus_r[i]
          if v < y_lo {
            y_lo = v
          }
          if v > y_hi {
            y_hi = v
          }
          if rip.simulations > 0 {
            if rip.env_low_l_minus_r[i] < y_lo {
              y_lo = rip.env_low_l_minus_r[i]
            }
            if rip.env_high_l_minus_r[i] > y_hi {
              y_hi = rip.env_high_l_minus_r[i]
            }
          }
        }
        let y_pad = 0.1 * (y_hi - y_lo)
        y_lo = y_lo - y_pad
        y_hi = y_hi + y_pad
        let y_span = if y_hi - y_lo > 1.0e-12 { y_hi - y_lo } else { 1.0 }
        let mx = fn(r : Double) -> Double { p3_x + (r - r_min) / r_span * p3_w }
        let my = fn(v : Double) -> Double { p3_y + (y_hi - v) / y_span * p3_h }
        if rip.simulations > 0 {
          let poly = StringBuilder()
          for i = 0; i < m; i = i + 1 {
            if i > 0 {
              poly.write_char(' ')
            }
            poly.write_string(fmt_fixed(mx(rip.radii[i]), 1))
            poly.write_char(',')
            poly.write_string(fmt_fixed(my(rip.env_high_l_minus_r[i]), 1))
          }
          let mut j = m - 1
          while j >= 0 {
            poly.write_char(' ')
            poly.write_string(fmt_fixed(mx(rip.radii[j]), 1))
            poly.write_char(',')
            poly.write_string(fmt_fixed(my(rip.env_low_l_minus_r[j]), 1))
            j = j - 1
          }
          buf.write_string(
            "<polygon points=\"" +
            poly.to_string() +
            "\" fill=\"#cbd5e1\" fill-opacity=\"0.55\"/>\n",
          )
        }
        let y0 = my(0.0)
        buf.write_string(
          "<line x1=\"" +
          fmt_fixed(p3_x, 1) +
          "\" y1=\"" +
          fmt_fixed(y0, 1) +
          "\" x2=\"" +
          fmt_fixed(p3_x + p3_w, 1) +
          "\" y2=\"" +
          fmt_fixed(y0, 1) +
          "\" stroke=\"#64748b\" stroke-dasharray=\"4,3\"/>\n",
        )
        let line_pts = StringBuilder()
        for i = 0; i < m; i = i + 1 {
          if i > 0 {
            line_pts.write_char(' ')
          }
          line_pts.write_string(fmt_fixed(mx(rip.radii[i]), 1))
          line_pts.write_char(',')
          line_pts.write_string(fmt_fixed(my(rip.l_minus_r[i]), 1))
        }
        buf.write_string(
          "<polyline points=\"" +
          line_pts.to_string() +
          "\" fill=\"none\" stroke=\"#2563eb\" stroke-width=\"2.2\"/>\n",
        )
      }
      buf.write_string(
        "<text x=\"890\" y=\"365\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"11\" fill=\"#64748b\">Distance r (m)</text>\n",
      )
    }
    None => {
      buf.write_string(
        "<text x=\"780\" y=\"84\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"13\" font-weight=\"600\" fill=\"#1e293b\">LISA Quadrant Distribution</text>\n",
      )
      let bars : Array[(String, Int32, String)] = [
        ("HH", lisa.hh_count, "#d62728"),
        ("LL", lisa.ll_count, "#1f77b4"),
        ("HL", lisa.hl_count, "#ff7f0e"),
        ("LH", lisa.lh_count, "#17becf"),
        ("NS", lisa.ns_count, "#9aa5b1"),
      ]
      let max_cnt = if lisa.n > 0 { lisa.n.to_double() } else { 1.0 }
      for b = 0; b < bars.length(); b = b + 1 {
        let (lbl, cnt, col) = bars[b]
        let by = 115 + b * 44
        let bw = cnt.to_double() / max_cnt * 210.0
        buf.write_string(
          "<text x=\"784\" y=\"" +
          (by + 17).to_string() +
          "\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"12\" font-weight=\"600\" fill=\"#334155\">" +
          lbl +
          "</text>\n",
        )
        buf.write_string(
          "<rect x=\"820\" y=\"" +
          by.to_string() +
          "\" width=\"" +
          fmt_fixed(bw, 1) +
          "\" height=\"24\" rx=\"4\" fill=\"" +
          col +
          "\"/>\n",
        )
        buf.write_string(
          "<text x=\"" +
          fmt_fixed(828.0 + bw, 1) +
          "\" y=\"" +
          (by + 17).to_string() +
          "\" font-family=\"system-ui,Segoe UI,sans-serif\" font-size=\"12\" fill=\"#334155\">" +
          cnt.to_string() +
          "</text>\n",
        )
      }
    }
  }
  buf.write_string("</svg>\n")
  buf.to_string()
}
