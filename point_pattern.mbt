///|
/// Construct an axis-aligned rectangular bounding box covering `points` with optional relative padding.
pub fn bounding_box_from_points(
  points : Array[Point2D],
  pad_fraction~ : Double = 0.0,
) -> Result[BoundingBox, PysalError] {
  let n = points.length()
  if n == 0 {
    return Err(EmptyDataset("cannot construct bounding box from empty points"))
  }
  if pad_fraction < 0.0 || pad_fraction.is_nan() || pad_fraction.is_inf() {
    return Err(InvalidParameter("pad_fraction must be finite and >= 0"))
  }
  let mut min_x = points[0].x
  let mut max_x = points[0].x
  let mut min_y = points[0].y
  let mut max_y = points[0].y
  for i = 1; i < n; i = i + 1 {
    let p = points[i]
    if p.x < min_x {
      min_x = p.x
    }
    if p.x > max_x {
      max_x = p.x
    }
    if p.y < min_y {
      min_y = p.y
    }
    if p.y > max_y {
      max_y = p.y
    }
  }
  let dx = max_x - min_x
  let dy = max_y - min_y
  let pad_x = if dx > 0.0 { dx * pad_fraction } else { 1.0 }
  let pad_y = if dy > 0.0 { dy * pad_fraction } else { 1.0 }
  Ok({
    min_x: min_x - pad_x,
    min_y: min_y - pad_y,
    max_x: max_x + pad_x,
    max_y: max_y + pad_y,
  })
}

///|
fn validate_bbox(bbox : BoundingBox) -> Result[Double, PysalError] {
  let w = bbox.max_x - bbox.min_x
  let h = bbox.max_y - bbox.min_y
  if w <= 0.0 ||
    h <= 0.0 ||
    w.is_nan() ||
    h.is_nan() ||
    w.is_inf() ||
    h.is_inf() {
    return Err(
      InvalidParameter(
        "bounding box must have finite strictly positive width and height",
      ),
    )
  }
  Ok(w * h)
}

///|
/// Exact fraction `w(p, r) in (0, 1]` of the circumference of circle `(p, r)` lying inside
/// the rectangular study window `bbox` (Ripley 1976 isotropic edge correction).
/// Clips the circle `[0, 2*pi)` against all four rectangle half-planes analytically.
fn isotropic_arc_fraction(
  p : Point2D,
  r : Double,
  bbox : BoundingBox,
) -> Double {
  if r <= 1.0e-15 {
    return 1.0
  }
  let d_left = p.x - bbox.min_x
  let d_right = bbox.max_x - p.x
  let d_bottom = p.y - bbox.min_y
  let d_top = bbox.max_y - p.y
  if d_left >= r && d_right >= r && d_bottom >= r && d_top >= r {
    return 1.0
  }
  let two_pi = 2.0 * @math.PI
  // Collect angular intervals [lo, hi] in [0, 2*pi] that lie OUTSIDE the rectangle
  let outside : Array[(Double, Double)] = []
  let add_outside = fn(center : Double, half_width : Double) -> Unit {
    let mut a = center - half_width
    let mut b = center + half_width
    while a < 0.0 {
      a = a + two_pi
      b = b + two_pi
    }
    while a >= two_pi {
      a = a - two_pi
      b = b - two_pi
    }
    if b <= two_pi {
      outside.push((a, b))
    } else {
      outside.push((a, two_pi))
      outside.push((0.0, b - two_pi))
    }
  }
  // Right wall: x = p.x + r cos(t) > max_x  <=>  cos(t) > d_right / r  <=> |t - 0| < acos(d_right/r)
  if d_right < r {
    let ratio = d_right / r
    if ratio <= -1.0 {
      return 0.0
    }
    add_outside(0.0, @math.acos(ratio))
  }
  // Left wall: cos(t) < -d_left / r  <=>  |t - pi| < acos(d_left/r)
  if d_left < r {
    let ratio = d_left / r
    if ratio <= -1.0 {
      return 0.0
    }
    add_outside(@math.PI, @math.acos(ratio))
  }
  // Top wall: sin(t) > d_top / r  <=>  |t - pi/2| < acos(d_top/r)
  if d_top < r {
    let ratio = d_top / r
    if ratio <= -1.0 {
      return 0.0
    }
    add_outside(0.5 * @math.PI, @math.acos(ratio))
  }
  // Bottom wall: sin(t) < -d_bottom / r  <=>  |t - 3*pi/2| < acos(d_bottom/r)
  if d_bottom < r {
    let ratio = d_bottom / r
    if ratio <= -1.0 {
      return 0.0
    }
    add_outside(1.5 * @math.PI, @math.acos(ratio))
  }
  if outside.length() == 0 {
    return 1.0
  }
  // Merge overlapping angular intervals in [0, 2*pi]
  outside.sort_by(fn(a, b) { a.0.compare(b.0) })
  let mut cur_lo = outside[0].0
  let mut cur_hi = outside[0].1
  let mut out_len = 0.0
  for i = 1; i < outside.length(); i = i + 1 {
    let (lo, hi) = outside[i]
    if lo <= cur_hi {
      if hi > cur_hi {
        cur_hi = hi
      }
    } else {
      out_len = out_len + (cur_hi - cur_lo)
      cur_lo = lo
      cur_hi = hi
    }
  }
  out_len = out_len + (cur_hi - cur_lo)
  let inside_frac = (two_pi - out_len) / two_pi
  if inside_frac < 0.0 {
    0.0
  } else if inside_frac > 1.0 {
    1.0
  } else {
    inside_frac
  }
}

///|
fn eval_ripley_k_single(
  points : Array[Point2D],
  bbox : BoundingBox,
  area : Double,
  radii : Array[Double],
  correction : EdgeCorrection,
) -> (Array[Double], Array[Double]) {
  let n = points.length()
  let m = radii.length()
  let k_vals = Array::make(m, 0.0)
  let l_minus_r = Array::make(m, 0.0)
  let nf = n.to_double()
  // Precompute pairwise distances and border distances
  let border_d = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let p = points[i]
    let dl = p.x - bbox.min_x
    let dr = bbox.max_x - p.x
    let db = p.y - bbox.min_y
    let dt = bbox.max_y - p.y
    let mx = if dl < dr { dl } else { dr }
    let my = if db < dt { db } else { dt }
    border_d[i] = if mx < my { mx } else { my }
  }
  match correction {
    NoneCorrection => {
      let counts = Array::make(m, 0.0)
      for i = 0; i < n; i = i + 1 {
        for j = i + 1; j < n; j = j + 1 {
          let d = euclid_dist(points[i], points[j])
          for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
            if d <= radii[r_idx] {
              counts[r_idx] = counts[r_idx] + 2.0
            }
          }
        }
      }
      let scale = area / (nf * (nf - 1.0))
      for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
        let kv = scale * counts[r_idx]
        k_vals[r_idx] = kv
        l_minus_r[r_idx] = (kv / @math.PI).sqrt() - radii[r_idx]
      }
    }
    Border =>
      // Reduced-sample border estimator: only anchor points i with border_d[i] >= r
      for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
        let r = radii[r_idx]
        let mut n_inner = 0
        let mut pair_cnt = 0.0
        for i = 0; i < n; i = i + 1 {
          if border_d[i] >= r {
            n_inner = n_inner + 1
            for j = 0; j < n; j = j + 1 {
              if i != j && euclid_dist(points[i], points[j]) <= r {
                pair_cnt = pair_cnt + 1.0
              }
            }
          }
        }
        let kv = if n_inner > 0 {
          area / (n_inner.to_double() * (nf - 1.0)) * pair_cnt
        } else {
          0.0
        }
        k_vals[r_idx] = kv
        l_minus_r[r_idx] = (kv / @math.PI).sqrt() - r
      }
    Isotropic => {
      let weighted_counts = Array::make(m, 0.0)
      for i = 0; i < n; i = i + 1 {
        for j = 0; j < n; j = j + 1 {
          if i == j {
            continue
          }
          let d = euclid_dist(points[i], points[j])
          let frac = isotropic_arc_fraction(points[i], d, bbox)
          if frac <= 1.0e-12 {
            continue
          }
          let inv_w = 1.0 / frac
          for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
            if d <= radii[r_idx] {
              weighted_counts[r_idx] = weighted_counts[r_idx] + inv_w
            }
          }
        }
      }
      let scale = area / (nf * (nf - 1.0))
      for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
        let kv = scale * weighted_counts[r_idx]
        k_vals[r_idx] = kv
        l_minus_r[r_idx] = (kv / @math.PI).sqrt() - radii[r_idx]
      }
    }
  }
  (k_vals, l_minus_r)
}

///|
/// 2D Ripley's `K(r)` and Besag's `L(r) - r` with `NoneCorrection`, `Border`, or exact
/// analytical `Isotropic` edge correction plus SplitMix64 CSR Monte Carlo envelopes.
pub fn ripley_k_l(
  points : Array[Point2D],
  bbox : BoundingBox,
  radii : Array[Double],
  correction~ : EdgeCorrection = Isotropic,
  simulations~ : Int32 = 99,
  seed~ : UInt64 = 12345UL,
) -> Result[RipleyResult, PysalError] {
  let n = points.length()
  if n < 3 {
    return Err(EmptyDataset("Ripley's K/L requires at least 3 points"))
  }
  if radii.length() == 0 {
    return Err(InvalidParameter("radii array must be non-empty"))
  }
  if simulations < 0 {
    return Err(InvalidParameter("simulations must be >= 0"))
  }
  let area = match validate_bbox(bbox) {
    Ok(a) => a
    Err(err) => return Err(err)
  }
  for i = 0; i < radii.length(); i = i + 1 {
    if radii[i] <= 0.0 || radii[i].is_nan() || radii[i].is_inf() {
      return Err(InvalidParameter("all radii must be finite and > 0"))
    }
  }
  let (k_values, l_minus_r) = eval_ripley_k_single(
    points, bbox, area, radii, correction,
  )
  let m = radii.length()
  let csr_k = Array::makei(m, fn(i) { @math.PI * radii[i] * radii[i] })
  let env_low = Array::make(m, 0.0)
  let env_high = Array::make(m, 0.0)
  if simulations > 0 {
    let rng = SplitMix64::new(seed)
    let w_box = bbox.max_x - bbox.min_x
    let h_box = bbox.max_y - bbox.min_y
    for i = 0; i < m; i = i + 1 {
      env_low[i] = @double.max_value
      env_high[i] = -@double.max_value
    }
    let sim_pts = Array::make(n, { x: 0.0, y: 0.0, })
    for _s = 0; _s < simulations; _s = _s + 1 {
      for i = 0; i < n; i = i + 1 {
        sim_pts[i] = {
          x: bbox.min_x + rng.next_unit_double() * w_box,
          y: bbox.min_y + rng.next_unit_double() * h_box,
        }
      }
      let (_, sim_lmr) = eval_ripley_k_single(
        sim_pts, bbox, area, radii, correction,
      )
      for i = 0; i < m; i = i + 1 {
        if sim_lmr[i] < env_low[i] {
          env_low[i] = sim_lmr[i]
        }
        if sim_lmr[i] > env_high[i] {
          env_high[i] = sim_lmr[i]
        }
      }
    }
  }
  Ok({
    n,
    area,
    intensity: n.to_double() / area,
    correction,
    radii: radii.copy(),
    k_values,
    l_minus_r,
    csr_k,
    env_low_l_minus_r: env_low,
    env_high_l_minus_r: env_high,
    simulations,
  })
}

///|
fn nearest_neighbor_distances(points : Array[Point2D]) -> Array[Double] {
  let n = points.length()
  let out = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut best = @double.max_value
    for j = 0; j < n; j = j + 1 {
      if i != j {
        let d = euclid_dist(points[i], points[j])
        if d < best {
          best = d
        }
      }
    }
    out[i] = best
  }
  out
}

///|
/// Nearest-neighbor cumulative distribution function `G(r)` vs theoretical CSR `1 - exp(-lambda * pi * r^2)`.
pub fn g_function(
  points : Array[Point2D],
  bbox : BoundingBox,
  radii : Array[Double],
) -> Result[GFunctionResult, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(EmptyDataset("G-function requires at least 2 points"))
  }
  if radii.length() == 0 {
    return Err(InvalidParameter("radii array must be non-empty"))
  }
  let area = match validate_bbox(bbox) {
    Ok(a) => a
    Err(err) => return Err(err)
  }
  let nn = nearest_neighbor_distances(points)
  let lam = n.to_double() / area
  let m = radii.length()
  let g_obs = Array::make(m, 0.0)
  let g_csr = Array::make(m, 0.0)
  let nf = n.to_double()
  for r_idx = 0; r_idx < m; r_idx = r_idx + 1 {
    let r = radii[r_idx]
    if r < 0.0 || r.is_nan() || r.is_inf() {
      return Err(InvalidParameter("radii must be finite and >= 0"))
    }
    let mut cnt = 0
    for i = 0; i < n; i = i + 1 {
      if nn[i] <= r {
        cnt = cnt + 1
      }
    }
    g_obs[r_idx] = cnt.to_double() / nf
    g_csr[r_idx] = 1.0 - @math.exp(-lam * @math.PI * r * r)
  }
  Ok({ n, radii: radii.copy(), g_observed: g_obs, g_csr, })
}

///|
/// Clark & Evans (1954) nearest-neighbor aggregation index `R = d_obs / d_exp`.
/// `R < 1` indicates clustering; `R ~ 1` CSR; `R > 1` regular dispersion.
pub fn clark_evans(
  points : Array[Point2D],
  bbox : BoundingBox,
) -> Result[ClarkEvansResult, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(EmptyDataset("Clark-Evans test requires at least 2 points"))
  }
  let area = match validate_bbox(bbox) {
    Ok(a) => a
    Err(err) => return Err(err)
  }
  let nn = nearest_neighbor_distances(points)
  let mean_nn_obs = vec_mean(nn)
  let nf = n.to_double()
  let intensity = nf / area
  let mean_nn_exp = 0.5 / intensity.sqrt()
  // Exact Clark-Evans SE constant: sqrt((4 - pi) / (4 * pi)) / sqrt(n^2 / area)
  let c_se = ((4.0 - @math.PI) / (4.0 * @math.PI)).sqrt()
  let se = c_se / (nf * nf / area).sqrt()
  let r_index = mean_nn_obs / mean_nn_exp
  let z_stat = if se > 1.0e-30 { (mean_nn_obs - mean_nn_exp) / se } else { 0.0 }
  let p_value = normal_two_sided_p(z_stat)
  Ok({
    n,
    area,
    intensity,
    mean_nn_obs,
    mean_nn_exp,
    r_index,
    se,
    z_stat,
    p_value,
    nearest_distances: nn,
  })
}

///|
fn sample_std_and_iqr(vals : Array[Double]) -> (Double, Double) {
  let n = vals.length()
  if n < 2 {
    return (1.0, 1.0)
  }
  let mean = vec_mean(vals)
  let mut ss = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = vals[i] - mean
    ss = ss + d * d
  }
  let std = (ss / (n - 1).to_double()).sqrt()
  let sorted = vals.copy()
  sorted.sort_by(fn(a, b) { a.compare(b) })
  let quantile = fn(q : Double) -> Double {
    let pos = q * (n - 1).to_double()
    let lo = pos.floor().to_int()
    let hi = if lo + 1 < n { lo + 1 } else { lo }
    let frac = pos - lo.to_double()
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
  }
  let iqr = quantile(0.75) - quantile(0.25)
  (std, iqr)
}

///|
/// 2D Gaussian Kernel Density Estimation on an `nx x ny` regular grid with Scott's,
/// Silverman's (IQR-robust), or manual bandwidth selection.
pub fn kde_2d(
  points : Array[Point2D],
  bbox : BoundingBox,
  nx : Int32,
  ny : Int32,
  rule~ : BandwidthRule = Scott,
) -> Result[Kde2DResult, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(EmptyDataset("2D KDE requires at least 2 points"))
  }
  if nx < 2 || ny < 2 {
    return Err(InvalidParameter("2D KDE grid requires nx >= 2 and ny >= 2"))
  }
  match validate_bbox(bbox) {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let xs = Array::makei(n, fn(i) { points[i].x })
  let ys = Array::makei(n, fn(i) { points[i].y })
  let (sx, iqr_x) = sample_std_and_iqr(xs)
  let (sy, iqr_y) = sample_std_and_iqr(ys)
  let n_pow = @math.pow(n.to_double(), -1.0 / 6.0)
  let (bw_x, bw_y) = match rule {
    Scott => (sx * n_pow, sy * n_pow)
    Silverman => {
      let rx = if iqr_x > 1.0e-12 {
        let s_iqr = iqr_x / 1.34
        if s_iqr < sx {
          s_iqr
        } else {
          sx
        }
      } else {
        sx
      }
      let ry = if iqr_y > 1.0e-12 {
        let s_iqr = iqr_y / 1.34
        if s_iqr < sy {
          s_iqr
        } else {
          sy
        }
      } else {
        sy
      }
      (0.9 * rx * n_pow, 0.9 * ry * n_pow)
    }
    Manual(hx, hy) => (hx, hy)
  }
  if bw_x <= 0.0 ||
    bw_y <= 0.0 ||
    bw_x.is_nan() ||
    bw_y.is_nan() ||
    bw_x.is_inf() ||
    bw_y.is_inf() {
    return Err(
      InvalidParameter(
        "KDE bandwidths must be strictly positive and finite (degenerate point coordinates?)",
      ),
    )
  }
  let dx = (bbox.max_x - bbox.min_x) / (nx - 1).to_double()
  let dy = (bbox.max_y - bbox.min_y) / (ny - 1).to_double()
  let x_grid = Array::makei(nx, fn(i) { bbox.min_x + i.to_double() * dx })
  let y_grid = Array::makei(ny, fn(j) { bbox.min_y + j.to_double() * dy })
  let norm_const = 1.0 / (2.0 * @math.PI * n.to_double() * bw_x * bw_y)
  let density : Array[Array[Double]] = []
  let mut max_d = 0.0
  let mut integral = 0.0
  for j = 0; j < ny; j = j + 1 {
    let gy = y_grid[j]
    let wy_trap = if j == 0 || j == ny - 1 { 0.5 } else { 1.0 }
    let row = Array::make(nx, 0.0)
    for i = 0; i < nx; i = i + 1 {
      let gx = x_grid[i]
      let mut acc = 0.0
      for p = 0; p < n; p = p + 1 {
        let ux = (gx - points[p].x) / bw_x
        let uy = (gy - points[p].y) / bw_y
        acc = acc + @math.exp(-0.5 * (ux * ux + uy * uy))
      }
      let val = norm_const * acc
      row[i] = val
      if val > max_d {
        max_d = val
      }
      let wx_trap = if i == 0 || i == nx - 1 { 0.5 } else { 1.0 }
      integral = integral + val * wx_trap * wy_trap * dx * dy
    }
    density.push(row)
  }
  Ok({
    nx,
    ny,
    x_grid,
    y_grid,
    density,
    bw_x,
    bw_y,
    max_density: max_d,
    integral_approx: integral,
  })
}
