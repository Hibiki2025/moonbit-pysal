///|
fn validate_finite_vector(
  y : Array[Double],
  expected_n : Int32,
  label : String,
) -> Result[Unit, PysalError] {
  if y.length() != expected_n {
    return Err(
      DimensionMismatch(
        label +
        " length " +
        y.length().to_string() +
        " does not match weights dimension " +
        expected_n.to_string(),
      ),
    )
  }
  for i = 0; i < expected_n; i = i + 1 {
    if y[i].is_nan() || y[i].is_inf() {
      return Err(
        InvalidParameter(
          label + " contains non-finite value at index " + i.to_string(),
        ),
      )
    }
  }
  Ok(())
}

///|
/// Global Moran's I spatial autocorrelation statistic (Cliff & Ord 1981 / PySAL `esda.Moran`).
/// Computes exact `I`, analytical expectation `E[I] = -1/(n-1)`, exact Normal (`vi_norm`) and
/// Randomization (`vi_rand`) variances, two-sided p-values, and deterministic SplitMix64 Monte Carlo
/// permutation pseudo-p (`p_sim`).
pub fn moran_global(
  y : Array[Double],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  seed~ : UInt64 = 12345UL,
) -> Result[MoranResult, PysalError] {
  let n = w.n()
  if n < 4 {
    return Err(
      InvalidParameter(
        "Global Moran's I analytical randomization variance requires n >= 4 (got n=" +
        n.to_string() +
        ")",
      ),
    )
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (s0, s1, s2) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let mean_y = vec_mean(y)
  let z = Array::make(n, 0.0)
  let mut z2_sum = 0.0
  let mut z4_sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let zi = y[i] - mean_y
    z[i] = zi
    let zi2 = zi * zi
    z2_sum = z2_sum + zi2
    z4_sum = z4_sum + zi2 * zi2
  }
  if z2_sum <= 1.0e-30 {
    return Err(
      InvalidParameter(
        "Moran's I undefined for constant variable y (zero variance)",
      ),
    )
  }
  let wz = match w.lag(z) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let nf = n.to_double()
  let i_stat = nf / s0 * (dot(z, wz) / z2_sum)
  let ei = -1.0 / (nf - 1.0)
  // Exact Normal variance (Cliff & Ord 1981)
  let s0_sq = s0 * s0
  let ei2_norm = (nf * nf * s1 - nf * s2 + 3.0 * s0_sq) /
    ((nf * nf - 1.0) * s0_sq)
  let vi_norm_raw = ei2_norm - ei * ei
  let vi_norm = if vi_norm_raw > 0.0 { vi_norm_raw } else { 0.0 }
  let se_norm = vi_norm.sqrt()
  let z_norm = if se_norm > 1.0e-30 { (i_stat - ei) / se_norm } else { 0.0 }
  let p_norm = normal_two_sided_p(z_norm)
  // Exact Randomization variance (Cliff & Ord 1981, eq. 2.21)
  let b2 = nf * z4_sum / (z2_sum * z2_sum)
  let num_r = nf * ((nf * nf - 3.0 * nf + 3.0) * s1 - nf * s2 + 3.0 * s0_sq) -
    b2 * ((nf * nf - nf) * s1 - 2.0 * nf * s2 + 6.0 * s0_sq)
  let den_r = (nf - 1.0) * (nf - 2.0) * (nf - 3.0) * s0_sq
  let ei2_rand = num_r / den_r
  let vi_rand_raw = ei2_rand - ei * ei
  let vi_rand = if vi_rand_raw > 0.0 { vi_rand_raw } else { 0.0 }
  let se_rand = vi_rand.sqrt()
  let z_rand = if se_rand > 1.0e-30 { (i_stat - ei) / se_rand } else { 0.0 }
  let p_rand = normal_two_sided_p(z_rand)
  // Deterministic SplitMix64 Monte Carlo permutation inference
  let mut ei_sim = ei
  let mut vi_sim = vi_rand
  let mut z_sim = z_rand
  let mut p_sim = p_rand
  if permutations > 0 {
    let rng = SplitMix64::new(seed)
    let perm_z = z.copy()
    let sims = Array::make(permutations, 0.0)
    let scale = nf / (s0 * z2_sum)
    let mut larger = 0
    let mut sum_sim = 0.0
    for p = 0; p < permutations; p = p + 1 {
      rng.shuffle_doubles(perm_z)
      // Sparse quadratic form perm_z^T W perm_z
      let mut qf = 0.0
      for i = 0; i < n; i = i + 1 {
        let zi = perm_z[i]
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        let mut lag_i = 0.0
        for idx = start; idx < end; idx = idx + 1 {
          lag_i = lag_i + w.values[idx] * perm_z[w.col_idx[idx]]
        }
        qf = qf + zi * lag_i
      }
      let sim_i = scale * qf
      sims[p] = sim_i
      sum_sim = sum_sim + sim_i
      if sim_i >= i_stat {
        larger = larger + 1
      }
    }
    let pf = permutations.to_double()
    ei_sim = sum_sim / pf
    let mut var_acc = 0.0
    for p = 0; p < permutations; p = p + 1 {
      let d = sims[p] - ei_sim
      var_acc = var_acc + d * d
    }
    vi_sim = if permutations > 1 { var_acc / (pf - 1.0) } else { 0.0 }
    let se_sim = vi_sim.sqrt()
    z_sim = if se_sim > 1.0e-30 { (i_stat - ei_sim) / se_sim } else { 0.0 }
    let smaller = permutations - larger
    let tail = if smaller < larger { smaller } else { larger }
    p_sim = (tail + 1).to_double() / (permutations + 1).to_double()
  }
  Ok({
    n,
    i_stat,
    ei,
    vi_norm,
    se_norm,
    z_norm,
    p_norm,
    vi_rand,
    se_rand,
    z_rand,
    p_rand,
    permutations,
    ei_sim,
    vi_sim,
    z_sim,
    p_sim,
    s0,
    s1,
    s2,
  })
}

///|
/// Local Moran's I_i (LISA, Anselin 1995 / PySAL `esda.Moran_Local`) with conditional permutation
/// inference and HH / LL / HL / LH cluster classification.
/// Satisfies the exact algebraic identity `sum(I_i) / S0 == I_global` (hence `mean(I_i) == I_global`
/// for row-standardized island-free weights).
pub fn moran_local(
  y : Array[Double],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  alpha~ : Double = 0.05,
  seed~ : UInt64 = 12345UL,
) -> Result[LisaResult, PysalError] {
  let n = w.n()
  if n < 3 {
    return Err(InvalidParameter("Local Moran's I (LISA) requires n >= 3"))
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  if alpha <= 0.0 || alpha >= 1.0 || alpha.is_nan() {
    return Err(InvalidParameter("significance level alpha must be in (0, 1)"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (s0, _, _) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let mean_y = vec_mean(y)
  let z = Array::make(n, 0.0)
  let mut z2_sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let zi = y[i] - mean_y
    z[i] = zi
    z2_sum = z2_sum + zi * zi
  }
  if z2_sum <= 1.0e-30 {
    return Err(
      InvalidParameter("Local Moran's I undefined for constant variable y"),
    )
  }
  let nf = n.to_double()
  let m2 = z2_sum / nf
  let std_y = m2.sqrt()
  let z_std = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    z_std[i] = z[i] / std_y
  }
  let lag_z_std = match w.lag(z_std) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let local_i = Array::make(n, 0.0)
  let quadrants : Array[LisaQuadrant] = Array::make(n, NotSignificant)
  let mut sum_local_i = 0.0
  for i = 0; i < n; i = i + 1 {
    let li = z_std[i] * lag_z_std[i]
    local_i[i] = li
    sum_local_i = sum_local_i + li
    quadrants[i] = if z_std[i] >= 0.0 && lag_z_std[i] >= 0.0 {
      HH
    } else if z_std[i] < 0.0 && lag_z_std[i] >= 0.0 {
      LH
    } else if z_std[i] < 0.0 && lag_z_std[i] < 0.0 {
      LL
    } else {
      HL
    }
  }
  let global_i_from_local = sum_local_i / s0
  // Conditional permutation holding location i fixed and sampling k_i neighbors without replacement
  let p_sim = Array::make(n, 1.0)
  let z_sim = Array::make(n, 0.0)
  let clusters : Array[LisaQuadrant] = Array::make(n, NotSignificant)
  let rng = SplitMix64::new(seed)
  let mut hh_count = 0
  let mut ll_count = 0
  let mut hl_count = 0
  let mut lh_count = 0
  let mut ns_count = 0
  let pool = Array::make(n - 1, 0)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    let deg = end - start
    if deg == 0 || permutations == 0 {
      p_sim[i] = 1.0
      z_sim[i] = 0.0
      clusters[i] = NotSignificant
      ns_count = ns_count + 1
      continue
    }
    // Build index pool excluding i
    let mut pos = 0
    for j = 0; j < n; j = j + 1 {
      if j != i {
        pool[pos] = j
        pos = pos + 1
      }
    }
    let zi = z_std[i]
    let obs_li = local_i[i]
    let sims = Array::make(permutations, 0.0)
    let mut larger = 0
    let mut sum_s = 0.0
    let pool_len = n - 1
    for p = 0; p < permutations; p = p + 1 {
      // Partial Fisher-Yates to draw `deg` distinct indices without replacement
      let mut lag_sim = 0.0
      for m = 0; m < deg; m = m + 1 {
        let pick = m + rng.next_bounded(pool_len - m)
        let tmp = pool[m]
        pool[m] = pool[pick]
        pool[pick] = tmp
        lag_sim = lag_sim + w.values[start + m] * z_std[pool[m]]
      }
      let li_sim = zi * lag_sim
      sims[p] = li_sim
      sum_s = sum_s + li_sim
      if li_sim >= obs_li {
        larger = larger + 1
      }
    }
    let pf = permutations.to_double()
    let mean_s = sum_s / pf
    let mut var_s = 0.0
    for p = 0; p < permutations; p = p + 1 {
      let d = sims[p] - mean_s
      var_s = var_s + d * d
    }
    let se_s = if permutations > 1 { (var_s / (pf - 1.0)).sqrt() } else { 0.0 }
    z_sim[i] = if se_s > 1.0e-30 { (obs_li - mean_s) / se_s } else { 0.0 }
    let smaller = permutations - larger
    let tail = if smaller < larger { smaller } else { larger }
    let pv = (tail + 1).to_double() / (permutations + 1).to_double()
    p_sim[i] = pv
    if pv <= alpha {
      let q = quadrants[i]
      clusters[i] = q
      match q {
        HH => hh_count = hh_count + 1
        LL => ll_count = ll_count + 1
        HL => hl_count = hl_count + 1
        LH => lh_count = lh_count + 1
        NotSignificant => ns_count = ns_count + 1
      }
    } else {
      clusters[i] = NotSignificant
      ns_count = ns_count + 1
    }
  }
  Ok({
    n,
    local_i,
    z_values: z_std,
    lag_z_values: lag_z_std,
    quadrants,
    clusters,
    p_sim,
    z_sim,
    alpha,
    permutations,
    global_i_from_local,
    hh_count,
    ll_count,
    hl_count,
    lh_count,
    ns_count,
  })
}

///|
/// Global Geary's C spatial autocorrelation statistic (Cliff & Ord 1981 / PySAL `esda.Geary`).
pub fn geary_global(
  y : Array[Double],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  seed~ : UInt64 = 12345UL,
) -> Result[GearyResult, PysalError] {
  let n = w.n()
  if n < 4 {
    return Err(
      InvalidParameter("Geary's C analytical variance requires n >= 4"),
    )
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (s0, s1, s2) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let mean_y = vec_mean(y)
  let mut z2_sum = 0.0
  let mut z4_sum = 0.0
  for i = 0; i < n; i = i + 1 {
    let zi = y[i] - mean_y
    let zi2 = zi * zi
    z2_sum = z2_sum + zi2
    z4_sum = z4_sum + zi2 * zi2
  }
  if z2_sum <= 1.0e-30 {
    return Err(InvalidParameter("Geary's C undefined for constant variable y"))
  }
  let mut num = 0.0
  for i = 0; i < n; i = i + 1 {
    let yi = y[i]
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let diff = yi - y[w.col_idx[p]]
      num = num + w.values[p] * diff * diff
    }
  }
  let nf = n.to_double()
  let c_stat = (nf - 1.0) / (2.0 * s0) * (num / z2_sum)
  let ec = 1.0
  let s0_sq = s0 * s0
  // Exact Normal variance (Cliff & Ord 1981 eq. 2.23)
  let vc_norm_raw = ((2.0 * s1 + s2) * (nf - 1.0) - 4.0 * s0_sq) /
    (2.0 * (nf + 1.0) * s0_sq)
  let vc_norm = if vc_norm_raw > 0.0 { vc_norm_raw } else { 0.0 }
  let se_norm = vc_norm.sqrt()
  let z_norm = if se_norm > 1.0e-30 { (c_stat - ec) / se_norm } else { 0.0 }
  let p_norm = normal_two_sided_p(z_norm)
  // Exact Randomization variance (Cliff & Ord 1981 eq. 2.24)
  let k = nf * z4_sum / (z2_sum * z2_sum)
  let term1 = (nf - 1.0) * s1 * (nf * nf - 3.0 * nf + 3.0 - (nf - 1.0) * k)
  let term2 = -0.25 *
    (nf - 1.0) *
    s2 *
    (nf * nf + 3.0 * nf - 6.0 - (nf * nf - nf + 2.0) * k)
  let term3 = s0_sq * (nf * nf - 3.0 - (nf - 1.0) * (nf - 1.0) * k)
  let vc_rand_raw = (term1 + term2 + term3) /
    (nf * (nf - 2.0) * (nf - 3.0) * s0_sq)
  let vc_rand = if vc_rand_raw > 0.0 { vc_rand_raw } else { 0.0 }
  let se_rand = vc_rand.sqrt()
  let z_rand = if se_rand > 1.0e-30 { (c_stat - ec) / se_rand } else { 0.0 }
  let p_rand = normal_two_sided_p(z_rand)
  // SplitMix64 permutation inference
  let mut ec_sim = ec
  let mut z_sim = z_rand
  let mut p_sim = p_rand
  if permutations > 0 {
    let rng = SplitMix64::new(seed)
    let perm_y = y.copy()
    let sims = Array::make(permutations, 0.0)
    let scale = (nf - 1.0) / (2.0 * s0 * z2_sum)
    let mut larger = 0
    let mut sum_s = 0.0
    for p = 0; p < permutations; p = p + 1 {
      rng.shuffle_doubles(perm_y)
      let mut q = 0.0
      for i = 0; i < n; i = i + 1 {
        let yi = perm_y[i]
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        for idx = start; idx < end; idx = idx + 1 {
          let d = yi - perm_y[w.col_idx[idx]]
          q = q + w.values[idx] * d * d
        }
      }
      let sc = scale * q
      sims[p] = sc
      sum_s = sum_s + sc
      if sc >= c_stat {
        larger = larger + 1
      }
    }
    let pf = permutations.to_double()
    ec_sim = sum_s / pf
    let mut v_acc = 0.0
    for p = 0; p < permutations; p = p + 1 {
      let d = sims[p] - ec_sim
      v_acc = v_acc + d * d
    }
    let se_sim = if permutations > 1 {
      (v_acc / (pf - 1.0)).sqrt()
    } else {
      0.0
    }
    z_sim = if se_sim > 1.0e-30 { (c_stat - ec_sim) / se_sim } else { 0.0 }
    let smaller = permutations - larger
    let tail = if smaller < larger { smaller } else { larger }
    p_sim = (tail + 1).to_double() / (permutations + 1).to_double()
  }
  Ok({
    n,
    c_stat,
    ec,
    vc_norm,
    se_norm,
    z_norm,
    p_norm,
    vc_rand,
    se_rand,
    z_rand,
    p_rand,
    permutations,
    ec_sim,
    z_sim,
    p_sim,
  })
}

///|
/// Getis-Ord General G global high/low-value clustering statistic (Getis & Ord 1992 / PySAL `esda.G`).
/// Requires non-negative values `y_i >= 0` with non-zero pair sum.
pub fn getis_ord_general_g(
  y : Array[Double],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  seed~ : UInt64 = 12345UL,
) -> Result[GetisOrdGResult, PysalError] {
  let n = w.n()
  if n < 4 {
    return Err(
      InvalidParameter(
        "Getis-Ord General G analytical variance requires n >= 4",
      ),
    )
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let mut m1 = 0.0
  let mut m2 = 0.0
  let mut m3 = 0.0
  let mut m4 = 0.0
  for i = 0; i < n; i = i + 1 {
    let yi = y[i]
    if yi < 0.0 {
      return Err(
        InvalidParameter(
          "Getis-Ord General G requires non-negative values (got y[" +
          i.to_string() +
          "] < 0)",
        ),
      )
    }
    let y2 = yi * yi
    m1 = m1 + yi
    m2 = m2 + y2
    m3 = m3 + y2 * yi
    m4 = m4 + y2 * y2
  }
  let denom = m1 * m1 - m2
  if denom <= 1.0e-30 {
    return Err(
      InvalidParameter(
        "Getis-Ord General G denominator (sum y)^2 - sum y^2 is zero",
      ),
    )
  }
  let (s0, s1, s2) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let g_stat = dot(y, wy) / denom
  let nf = n.to_double()
  let eg = s0 / (nf * (nf - 1.0))
  // Exact Getis & Ord (1992) analytical variance under randomization
  let s0_sq = s0 * s0
  let b0 = (nf * nf - 3.0 * nf + 3.0) * s1 - nf * s2 + 3.0 * s0_sq
  let b1 = -((nf * nf - nf) * s1 - 2.0 * nf * s2 + 6.0 * s0_sq)
  let b2 = -(2.0 * nf * s1 - (nf + 3.0) * s2 + 6.0 * s0_sq)
  let b3 = 4.0 * (nf - 1.0) * s1 - 2.0 * (nf + 1.0) * s2 + 8.0 * s0_sq
  let b4 = s1 - s2 + s0_sq
  let eg2_num = b0 * m2 * m2 +
    b1 * m4 +
    b2 * m1 * m1 * m2 +
    b3 * m1 * m3 +
    b4 * m1 * m1 * m1 * m1
  let eg2_den = denom * denom * nf * (nf - 1.0) * (nf - 2.0) * (nf - 3.0)
  let vg_raw = eg2_num / eg2_den - eg * eg
  let vg = if vg_raw > 0.0 { vg_raw } else { 0.0 }
  let se = vg.sqrt()
  let z_norm = if se > 1.0e-30 { (g_stat - eg) / se } else { 0.0 }
  let p_norm = normal_two_sided_p(z_norm)
  let mut p_sim = p_norm
  if permutations > 0 {
    let rng = SplitMix64::new(seed)
    let perm_y = y.copy()
    let mut larger = 0
    for _p = 0; _p < permutations; _p = _p + 1 {
      rng.shuffle_doubles(perm_y)
      let mut q = 0.0
      for i = 0; i < n; i = i + 1 {
        let yi = perm_y[i]
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        let mut lag_i = 0.0
        for idx = start; idx < end; idx = idx + 1 {
          lag_i = lag_i + w.values[idx] * perm_y[w.col_idx[idx]]
        }
        q = q + yi * lag_i
      }
      if q / denom >= g_stat {
        larger = larger + 1
      }
    }
    let smaller = permutations - larger
    let tail = if smaller < larger { smaller } else { larger }
    p_sim = (tail + 1).to_double() / (permutations + 1).to_double()
  }
  Ok({ n, g_stat, eg, vg, se, z_norm, p_norm, permutations, p_sim, })
}

///|
/// Local Getis-Ord `G_i` (excluding self) or `G_i*` (including self) hotspot/coldspot analysis
/// (Ord & Getis 1995 / PySAL `esda.G_Local`).
pub fn getis_ord_local(
  y : Array[Double],
  w : SpatialWeights,
  kind~ : LocalGKind = GiStar,
  alpha~ : Double = 0.05,
) -> Result[LocalGResult, PysalError] {
  let n = w.n()
  if n < 3 {
    return Err(InvalidParameter("Local Getis-Ord G_i / G_i* requires n >= 3"))
  }
  if alpha <= 0.0 || alpha >= 1.0 || alpha.is_nan() {
    return Err(InvalidParameter("significance level alpha must be in (0, 1)"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let mut sum_y = 0.0
  let mut sum_y2 = 0.0
  for i = 0; i < n; i = i + 1 {
    if y[i] < 0.0 {
      return Err(
        InvalidParameter(
          "Local Getis-Ord G_i / G_i* requires non-negative values",
        ),
      )
    }
    sum_y = sum_y + y[i]
    sum_y2 = sum_y2 + y[i] * y[i]
  }
  let nf = n.to_double()
  let y_bar = sum_y / nf
  let var_pop = sum_y2 / nf - y_bar * y_bar
  if var_pop <= 1.0e-30 {
    return Err(
      InvalidParameter("Local Getis-Ord undefined for constant variable y"),
    )
  }
  let s_pop = var_pop.sqrt()
  let g_local = Array::make(n, 0.0)
  let z_scores = Array::make(n, 0.0)
  let p_values = Array::make(n, 1.0)
  let clusters : Array[LocalGCluster] = Array::make(n, NotSignificant)
  let mut hotspot_count = 0
  let mut coldspot_count = 0
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    let deg = end - start
    match kind {
      GiStar => {
        // Construct self-included row weights consistent with PySAL G_Local(star=True):
        // Binary adds w_ii = 1.0; RowStandardized adds equal self share and re-normalizes to sum=1.
        let mut raw_row_sum = 0.0
        for p = start; p < end; p = p + 1 {
          raw_row_sum = raw_row_sum + w.values[p]
        }
        let w_ii_raw = match w.transform {
          Binary => 1.0
          RowStandardized =>
            if deg > 0 {
              raw_row_sum / deg.to_double()
            } else {
              1.0
            }
          VarianceStabilizing =>
            if deg > 0 {
              raw_row_sum / deg.to_double()
            } else {
              1.0
            }
          Spectral => if deg > 0 { raw_row_sum / deg.to_double() } else { 1.0 }
        }
        let scale = match w.transform {
          RowStandardized => 1.0 / (raw_row_sum + w_ii_raw)
          Binary => 1.0
          VarianceStabilizing => 1.0
          Spectral => 1.0
        }
        let w_ii = w_ii_raw * scale
        let mut wy_i = w_ii * y[i]
        let mut wi = w_ii
        let mut s1i = w_ii * w_ii
        for p = start; p < end; p = p + 1 {
          let wij = w.values[p] * scale
          wy_i = wy_i + wij * y[w.col_idx[p]]
          wi = wi + wij
          s1i = s1i + wij * wij
        }
        g_local[i] = if sum_y > 1.0e-30 { wy_i / sum_y } else { 0.0 }
        let var_term = (nf * s1i - wi * wi) / (nf - 1.0)
        let denom = s_pop * (if var_term > 0.0 { var_term.sqrt() } else { 0.0 })
        let zi = if denom > 1.0e-30 { (wy_i - y_bar * wi) / denom } else { 0.0 }
        z_scores[i] = zi
        let pv = normal_two_sided_p(zi)
        p_values[i] = pv
        if pv <= alpha {
          if zi > 0.0 {
            clusters[i] = Hotspot
            hotspot_count = hotspot_count + 1
          } else {
            clusters[i] = Coldspot
            coldspot_count = coldspot_count + 1
          }
        } else {
          clusters[i] = NotSignificant
        }
      }
      Gi => {
        if deg == 0 {
          g_local[i] = 0.0
          z_scores[i] = 0.0
          p_values[i] = 1.0
          clusters[i] = NotSignificant
          continue
        }
        let mut wy_i = 0.0
        let mut wi = 0.0
        let mut s1i = 0.0
        for p = start; p < end; p = p + 1 {
          let wij = w.values[p]
          wy_i = wy_i + wij * y[w.col_idx[p]]
          wi = wi + wij
          s1i = s1i + wij * wij
        }
        let sum_excl = sum_y - y[i]
        let sum2_excl = sum_y2 - y[i] * y[i]
        let n1 = nf - 1.0
        let y_bar_i = sum_excl / n1
        let var_i = sum2_excl / n1 - y_bar_i * y_bar_i
        let s_i = if var_i > 0.0 { var_i.sqrt() } else { 0.0 }
        g_local[i] = if sum_excl > 1.0e-30 { wy_i / sum_excl } else { 0.0 }
        let var_term = (n1 * s1i - wi * wi) / (nf - 2.0)
        let denom = s_i * (if var_term > 0.0 { var_term.sqrt() } else { 0.0 })
        let zi = if denom > 1.0e-30 {
          (wy_i - y_bar_i * wi) / denom
        } else {
          0.0
        }
        z_scores[i] = zi
        let pv = normal_two_sided_p(zi)
        p_values[i] = pv
        if pv <= alpha {
          if zi > 0.0 {
            clusters[i] = Hotspot
            hotspot_count = hotspot_count + 1
          } else {
            clusters[i] = Coldspot
            coldspot_count = coldspot_count + 1
          }
        } else {
          clusters[i] = NotSignificant
        }
      }
    }
  }
  Ok({
    n,
    kind,
    g_local,
    z_scores,
    p_values,
    clusters,
    alpha,
    hotspot_count,
    coldspot_count,
  })
}

///|
/// Binary Join Counts (BB, WW, BW) spatial autocorrelation under non-free sampling
/// (Cliff & Ord 1981 eq. 2.13-2.15 / PySAL `esda.Join_Counts`).
pub fn join_counts(
  binary_y : Array[Int32],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  seed~ : UInt64 = 12345UL,
) -> Result[JoinCountsResult, PysalError] {
  let n = w.n()
  if n < 4 {
    return Err(
      InvalidParameter("Join Counts analytical variance requires n >= 4"),
    )
  }
  if binary_y.length() != n {
    return Err(
      DimensionMismatch("binary_y length does not match weights dimension"),
    )
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  let mut n_black = 0
  for i = 0; i < n; i = i + 1 {
    let v = binary_y[i]
    if v != 0 && v != 1 {
      return Err(
        InvalidParameter(
          "join_counts requires binary 0/1 indicators (got " +
          v.to_string() +
          " at index " +
          i.to_string() +
          ")",
        ),
      )
    }
    if v == 1 {
      n_black = n_black + 1
    }
  }
  let n_white = n - n_black
  let (s0, s1, s2) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let mut bb2 = 0.0
  let mut ww2 = 0.0
  let mut bw2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let xi = binary_y[i]
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let xj = binary_y[w.col_idx[p]]
      let wij = w.values[p]
      if xi == 1 && xj == 1 {
        bb2 = bb2 + wij
      } else if xi == 0 && xj == 0 {
        ww2 = ww2 + wij
      } else {
        bw2 = bw2 + wij
      }
    }
  }
  let bb = 0.5 * bb2
  let ww = 0.5 * ww2
  let bw = 0.5 * bw2
  let total_joins = 0.5 * s0
  let nf = n.to_double()
  let nb = n_black.to_double()
  let nw = n_white.to_double()
  let n2 = nf * (nf - 1.0)
  let n3 = n2 * (nf - 2.0)
  let n4 = n3 * (nf - 3.0)
  let nb2 = nb * (nb - 1.0)
  let nb3 = nb2 * (nb - 2.0)
  let nb4 = nb3 * (nb - 3.0)
  let nw2 = nw * (nw - 1.0)
  let nw3 = nw2 * (nw - 2.0)
  let nw4 = nw3 * (nw - 3.0)
  let e_bb = 0.5 * s0 * nb2 / n2
  let e_ww = 0.5 * s0 * nw2 / n2
  let e_bw = s0 * nb * nw / n2
  let s0_sq = s0 * s0
  let v_bb_raw = 0.25 *
    (s1 * nb2 / n2 + (s2 - 2.0 * s1) * nb3 / n3 + (s0_sq + s1 - s2) * nb4 / n4) -
    e_bb * e_bb
  let v_ww_raw = 0.25 *
    (s1 * nw2 / n2 + (s2 - 2.0 * s1) * nw3 / n3 + (s0_sq + s1 - s2) * nw4 / n4) -
    e_ww * e_ww
  let v_bw_raw = 0.25 *
    (
      2.0 * s1 * nb * nw / n2 +
      (s2 - 2.0 * s1) * nb * nw * (nb + nw - 2.0) / n3 +
      4.0 * (s0_sq + s1 - s2) * nb2 * nw2 / n4
    ) -
    e_bw * e_bw
  let v_bb = if v_bb_raw > 0.0 { v_bb_raw } else { 0.0 }
  let v_ww = if v_ww_raw > 0.0 { v_ww_raw } else { 0.0 }
  let v_bw = if v_bw_raw > 0.0 { v_bw_raw } else { 0.0 }
  let z_bb = if v_bb > 1.0e-30 { (bb - e_bb) / v_bb.sqrt() } else { 0.0 }
  let z_ww = if v_ww > 1.0e-30 { (ww - e_ww) / v_ww.sqrt() } else { 0.0 }
  let z_bw = if v_bw > 1.0e-30 { (bw - e_bw) / v_bw.sqrt() } else { 0.0 }
  let p_bb = normal_two_sided_p(z_bb)
  let p_ww = normal_two_sided_p(z_ww)
  let p_bw = normal_two_sided_p(z_bw)
  let mut p_sim_bb = p_bb
  let mut p_sim_bw = p_bw
  if permutations > 0 {
    let rng = SplitMix64::new(seed)
    let perm = binary_y.copy()
    let mut ge_bb = 0
    let mut ge_bw = 0
    for _p = 0; _p < permutations; _p = _p + 1 {
      rng.shuffle_ints(perm)
      let mut s_bb = 0.0
      let mut s_bw = 0.0
      for i = 0; i < n; i = i + 1 {
        let xi = perm[i]
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        for idx = start; idx < end; idx = idx + 1 {
          let xj = perm[w.col_idx[idx]]
          let wij = w.values[idx]
          if xi == 1 && xj == 1 {
            s_bb = s_bb + wij
          } else if xi != xj {
            s_bw = s_bw + wij
          }
        }
      }
      if 0.5 * s_bb >= bb {
        ge_bb = ge_bb + 1
      }
      if 0.5 * s_bw >= bw {
        ge_bw = ge_bw + 1
      }
    }
    let tail_bb = if permutations - ge_bb < ge_bb {
      permutations - ge_bb
    } else {
      ge_bb
    }
    let tail_bw = if permutations - ge_bw < ge_bw {
      permutations - ge_bw
    } else {
      ge_bw
    }
    p_sim_bb = (tail_bb + 1).to_double() / (permutations + 1).to_double()
    p_sim_bw = (tail_bw + 1).to_double() / (permutations + 1).to_double()
  }
  Ok({
    n,
    n_black,
    n_white,
    bb,
    ww,
    bw,
    e_bb,
    v_bb,
    z_bb,
    p_bb,
    e_ww,
    v_ww,
    z_ww,
    p_ww,
    e_bw,
    v_bw,
    z_bw,
    p_bw,
    permutations,
    p_sim_bb,
    p_sim_bw,
    total_joins,
  })
}

///|
/// Bivariate Global Moran's I (`esda.Moran_BV`): measures spatial correlation between
/// standardized `x_i` and the spatial lag of standardized `y`, `(W z_y)_i`.
/// Satisfies `I_xy = (n / S0) * (z_x^T W z_y) / sqrt((z_x^T z_x) * (z_y^T z_y))`,
/// reducing identically to univariate `moran_global` when `x == y`.
pub fn moran_bivariate(
  x : Array[Double],
  y : Array[Double],
  w : SpatialWeights,
  permutations~ : Int32 = 999,
  seed~ : UInt64 = 12345UL,
) -> Result[MoranBivariateResult, PysalError] {
  let n = w.n()
  if n < 4 {
    return Err(InvalidParameter("Bivariate Moran's I requires n >= 4"))
  }
  if permutations < 0 {
    return Err(InvalidParameter("permutations must be >= 0"))
  }
  match validate_finite_vector(x, n, "x") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (s0, _, _) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("spatial weights have zero total sum S0"))
  }
  let mean_x = vec_mean(x)
  let mean_y = vec_mean(y)
  let dx = Array::make(n, 0.0)
  let dy = Array::make(n, 0.0)
  let mut dx2 = 0.0
  let mut dy2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let xi = x[i] - mean_x
    let yi = y[i] - mean_y
    dx[i] = xi
    dy[i] = yi
    dx2 = dx2 + xi * xi
    dy2 = dy2 + yi * yi
  }
  if dx2 <= 1.0e-30 || dy2 <= 1.0e-30 {
    return Err(
      InvalidParameter(
        "Bivariate Moran's I undefined for constant x or y (zero variance)",
      ),
    )
  }
  let nf = n.to_double()
  let sx = (dx2 / nf).sqrt()
  let sy = (dy2 / nf).sqrt()
  let zx = Array::makei(n, fn(i) { dx[i] / sx })
  let zy = Array::makei(n, fn(i) { dy[i] / sy })
  let wzy = match w.lag(zy) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let i_stat = dot(zx, wzy) / s0
  let mut ei_sim = 0.0
  let mut vi_sim = 0.0
  let mut z_sim = 0.0
  let mut p_sim = 1.0
  if permutations > 0 {
    let rng = SplitMix64::new(seed)
    let perm_zy = zy.copy()
    let sims = Array::make(permutations, 0.0)
    let mut larger = 0
    let mut sum_s = 0.0
    for p = 0; p < permutations; p = p + 1 {
      rng.shuffle_doubles(perm_zy)
      let mut qf = 0.0
      for i = 0; i < n; i = i + 1 {
        let zxi = zx[i]
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        let mut lag_i = 0.0
        for idx = start; idx < end; idx = idx + 1 {
          lag_i = lag_i + w.values[idx] * perm_zy[w.col_idx[idx]]
        }
        qf = qf + zxi * lag_i
      }
      let si = qf / s0
      sims[p] = si
      sum_s = sum_s + si
      if si >= i_stat {
        larger = larger + 1
      }
    }
    let pf = permutations.to_double()
    ei_sim = sum_s / pf
    let mut v_acc = 0.0
    for p = 0; p < permutations; p = p + 1 {
      let d = sims[p] - ei_sim
      v_acc = v_acc + d * d
    }
    vi_sim = if permutations > 1 { v_acc / (pf - 1.0) } else { 0.0 }
    let se_sim = vi_sim.sqrt()
    z_sim = if se_sim > 1.0e-30 { (i_stat - ei_sim) / se_sim } else { 0.0 }
    let smaller = permutations - larger
    let tail = if smaller < larger { smaller } else { larger }
    p_sim = (tail + 1).to_double() / (permutations + 1).to_double()
  }
  Ok({ n, i_stat, permutations, ei_sim, vi_sim, z_sim, p_sim, s0, })
}
