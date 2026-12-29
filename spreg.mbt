///|
fn build_design_matrix(
  n : Int32,
  x_cols : Array[Array[Double]],
  feature_names : Array[String],
  add_intercept : Bool,
) -> Result[(Array[Array[Double]], Array[String]), PysalError] {
  let cols : Array[Array[Double]] = []
  let names : Array[String] = []
  if add_intercept {
    cols.push(Array::make(n, 1.0))
    names.push("intercept")
  }
  for j = 0; j < x_cols.length(); j = j + 1 {
    if x_cols[j].length() != n {
      return Err(
        DimensionMismatch(
          "covariate column " +
          j.to_string() +
          " length differs from y length " +
          n.to_string(),
        ),
      )
    }
    for i = 0; i < n; i = i + 1 {
      if x_cols[j][i].is_nan() || x_cols[j][i].is_inf() {
        return Err(
          InvalidParameter(
            "non-finite value in covariate column " +
            j.to_string() +
            " at row " +
            i.to_string(),
          ),
        )
      }
    }
    cols.push(x_cols[j].copy())
    if j < feature_names.length() {
      names.push(feature_names[j])
    } else {
      names.push("x" + (j + 1).to_string())
    }
  }
  if cols.length() == 0 {
    return Err(
      InvalidParameter("design matrix must contain at least one column"),
    )
  }
  Ok((cols, names))
}

///|
fn compute_xb(
  x_cols : Array[Array[Double]],
  beta : Array[Double],
) -> Array[Double] {
  let k = x_cols.length()
  let n = if k > 0 { x_cols[0].length() } else { 0 }
  let out = Array::make(n, 0.0)
  for j = 0; j < k; j = j + 1 {
    let bj = beta[j]
    let col = x_cols[j]
    for i = 0; i < n; i = i + 1 {
      out[i] = out[i] + bj * col[i]
    }
  }
  out
}

///|
/// Ordinary Least Squares (OLS) regression with Householder QR numerical stability.
pub fn ols_fit(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  feature_names~ : Array[String] = [],
  add_intercept~ : Bool = true,
) -> Result[OlsResult, PysalError] {
  let n = y.length()
  if n < 3 {
    return Err(EmptyDataset("OLS requires at least 3 observations"))
  }
  for i = 0; i < n; i = i + 1 {
    if y[i].is_nan() || y[i].is_inf() {
      return Err(InvalidParameter("non-finite y value at row " + i.to_string()))
    }
  }
  let (design, names) = match
    build_design_matrix(n, x_cols, feature_names, add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  if n <= k {
    return Err(
      InvalidParameter(
        "OLS requires n > k (got n=" +
        n.to_string() +
        ", k=" +
        k.to_string() +
        ")",
      ),
    )
  }
  let (beta, xtx_inv) = match ols_qr_solve(design, y) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let fitted = compute_xb(design, beta)
  let residuals = Array::makei(n, fn(i) { y[i] - fitted[i] })
  let rss = dot(residuals, residuals)
  let nf = n.to_double()
  let kf = k.to_double()
  let df = n - k
  let sigma2_ml = rss / nf
  let sigma2_unbiased = rss / df.to_double()
  let mean_y = vec_mean(y)
  let mut tss = 0.0
  for i = 0; i < n; i = i + 1 {
    let dy = y[i] - mean_y
    tss = tss + dy * dy
  }
  let r2 = if tss > 1.0e-30 { 1.0 - rss / tss } else { 0.0 }
  let adj_r2 = if tss > 1.0e-30 && df > 0 {
    1.0 - (1.0 - r2) * (nf - 1.0) / (nf - kf)
  } else {
    0.0
  }
  let log_lik = if sigma2_ml > 1.0e-300 {
    -0.5 * nf * (@math.ln(2.0 * @math.PI) + 1.0 + @math.ln(sigma2_ml))
  } else {
    0.0
  }
  // PySAL spreg.OLS AIC = -2 * logll + 2 * k
  let aic = -2.0 * log_lik + 2.0 * kf
  let std_err = Array::make(k, 0.0)
  let t_stats = Array::make(k, 0.0)
  let p_values = Array::make(k, 1.0)
  for j = 0; j < k; j = j + 1 {
    let v = sigma2_unbiased * xtx_inv.get(j, j)
    let se = if v > 0.0 { v.sqrt() } else { 0.0 }
    std_err[j] = se
    let ts = if se > 1.0e-30 { beta[j] / se } else { 0.0 }
    t_stats[j] = ts
    p_values[j] = student_t_two_sided_p(ts, df)
  }
  Ok({
    n,
    k,
    feature_names: names,
    beta,
    std_err,
    t_stats,
    p_values,
    fitted,
    residuals,
    rss,
    sigma2_ml,
    sigma2_unbiased,
    r2,
    adj_r2,
    log_lik,
    aic,
  })
}

///|
/// Spatial specification diagnostics on OLS residuals (Cliff & Ord 1981 Moran_Res +
/// Anselin, Bera, Florax & Yoon 1996 LM-Error, LM-Lag, Robust LM-Error, Robust LM-Lag, SARMA).
pub fn ols_spatial_diagnostics(
  ols : OlsResult,
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  add_intercept~ : Bool = true,
) -> Result[LmDiagnostics, PysalError] {
  let n = ols.n
  if w.n() != n {
    return Err(
      DimensionMismatch("weights dimension does not match OLS observations"),
    )
  }
  let (design, _) = match build_design_matrix(n, x_cols, [], add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  if k != ols.k {
    return Err(DimensionMismatch("design column count does not match OLS k"))
  }
  let (_, xtx_inv) = match ols_qr_solve(design, ols.fitted) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  // Build projection matrix M = I - X (X^T X)^{-1} X^T
  // First compute A_mat = X (X^T X)^{-1} (n x k)
  let x_xtx_inv = DenseMatrix::zeros(n, k)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < k; j = j + 1 {
      let mut s = 0.0
      for m = 0; m < k; m = m + 1 {
        s = s + design[m][i] * xtx_inv.get(m, j)
      }
      x_xtx_inv.set(i, j, s)
    }
  }
  let m_mat = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut h_ij = 0.0
      for c = 0; c < k; c = c + 1 {
        h_ij = h_ij + x_xtx_inv.get(i, c) * design[c][j]
      }
      m_mat.set(i, j, m_mat.get(i, j) - h_ij)
    }
  }
  let w_dense = w.to_dense()
  // Compute MW (n x n)
  let mw = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < n; j = j + 1 {
      let mut s = 0.0
      for p = 0; p < n; p = p + 1 {
        let w_pj = w_dense.get(p, j)
        if w_pj != 0.0 {
          s = s + m_mat.get(i, p) * w_pj
        }
      }
      mw.set(i, j, s)
    }
  }
  let mut tr_mw = 0.0
  let mut tr_mwmw = 0.0
  let mut tr_mwmwt = 0.0
  for i = 0; i < n; i = i + 1 {
    tr_mw = tr_mw + mw.get(i, i)
    for j = 0; j < n; j = j + 1 {
      let mw_ij = mw.get(i, j)
      tr_mwmw = tr_mwmw + mw_ij * mw.get(j, i)
      tr_mwmwt = tr_mwmwt + mw_ij * mw_ij
    }
  }
  let (s0, _, _) = w.s0_s1_s2()
  if s0 <= 1.0e-15 {
    return Err(InvalidParameter("weights have zero total sum S0"))
  }
  let e = ols.residuals
  let we = match w.lag(e) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let e_sq = dot(e, e)
  if e_sq <= 1.0e-30 {
    return Err(InvalidParameter("OLS residuals have zero variance"))
  }
  let nf = n.to_double()
  let df = (n - k).to_double()
  let moran_res_i = nf / s0 * (dot(e, we) / e_sq)
  // Exact Cliff & Ord (1981) Moran's I of OLS residuals moments
  let moran_res_ei = -nf * tr_mw / (s0 * df)
  let ei2_res = nf *
    nf /
    (s0 * s0) *
    (tr_mwmwt + tr_mwmw + tr_mw * tr_mw) /
    (df * (df + 2.0))
  let vi_raw = ei2_res - moran_res_ei * moran_res_ei
  let moran_res_vi = if vi_raw > 0.0 { vi_raw } else { 0.0 }
  let moran_res_z = if moran_res_vi > 1.0e-30 {
    (moran_res_i - moran_res_ei) / moran_res_vi.sqrt()
  } else {
    0.0
  }
  let moran_res_p = normal_two_sided_p(moran_res_z)
  // Anselin et al. (1996) Lagrange Multiplier tests
  let trace_t = w.trace_wtw_plus_ww()
  let sigma2 = e_sq / nf
  let y_hat = ols.fitted
  let y = Array::makei(n, fn(i) { y_hat[i] + e[i] })
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let wy_hat = match w.lag(y_hat) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  // M * (W X beta_hat)
  let m_wy_hat = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut s = 0.0
    for j = 0; j < n; j = j + 1 {
      s = s + m_mat.get(i, j) * wy_hat[j]
    }
    m_wy_hat[i] = s
  }
  let d_quad = dot(wy_hat, m_wy_hat) / sigma2
  let d_total = d_quad + trace_t // n * J
  let r_e = dot(e, we) / sigma2
  let r_y = dot(e, wy) / sigma2
  let lm_error = if trace_t > 1.0e-30 { r_e * r_e / trace_t } else { 0.0 }
  let lm_lag = if d_total > 1.0e-30 { r_y * r_y / d_total } else { 0.0 }
  let t_over_d = if d_total > 1.0e-30 { trace_t / d_total } else { 0.0 }
  let rlm_err_den = trace_t * (1.0 - t_over_d)
  let rlm_error = if rlm_err_den > 1.0e-30 {
    let diff = r_e - t_over_d * r_y
    diff * diff / rlm_err_den
  } else {
    0.0
  }
  let rlm_lag = if d_quad > 1.0e-30 {
    let diff = r_y - r_e
    diff * diff / d_quad
  } else {
    0.0
  }
  let sarma = lm_error + rlm_lag
  Ok({
    moran_res_i,
    moran_res_ei,
    moran_res_vi,
    moran_res_z,
    moran_res_p,
    lm_error,
    lm_error_p: chi2_df1_sf(lm_error),
    lm_lag,
    lm_lag_p: chi2_df1_sf(lm_lag),
    rlm_error,
    rlm_error_p: chi2_df1_sf(rlm_error),
    rlm_lag,
    rlm_lag_p: chi2_df1_sf(rlm_lag),
    sarma,
    sarma_p: chi2_df2_sf(sarma),
    trace_t,
  })
}

///|
/// Compute valid open spatial parameter interval `(1/lambda_min, 1/lambda_max)`
/// from exact real eigenvalues of `W`.
fn spatial_param_bounds(
  w : SpatialWeights,
) -> Result[(Double, Double), PysalError] {
  let eigs = match real_eigenvalues(w.to_dense()) {
    Ok(e) => e
    Err(err) => return Err(err)
  }
  let mut min_real = @double.max_value
  let mut max_real = -@double.max_value
  let mut found_real = false
  for i = 0; i < eigs.length(); i = i + 1 {
    let (re, im) = eigs[i]
    if im.abs() < 1.0e-8 {
      found_real = true
      if re < min_real {
        min_real = re
      }
      if re > max_real {
        max_real = re
      }
    }
  }
  if !found_real {
    return Err(
      ConvergenceError("no real eigenvalues found for weights matrix W"),
    )
  }
  let lo = if min_real < -1.0e-9 { 1.0 / min_real } else { -0.99 }
  let hi = if max_real > 1.0e-9 { 1.0 / max_real } else { 0.99 }
  if lo >= hi {
    return Err(
      InvalidParameter("degenerate spatial eigenvalue domain for weights W"),
    )
  }
  Ok((lo, hi))
}

///|
/// Exact `ln(|I - param * W|)` via LU decomposition with partial pivoting, requiring `det > 0`.
fn log_det_i_minus_param_w(
  w : SpatialWeights,
  param : Double,
) -> Result[Double, PysalError] {
  let n = w.n()
  let a = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a.set(i, j, a.get(i, j) - param * w.values[p])
    }
  }
  match lu_decompose(a) {
    Err(err) => Err(err)
    Ok(fac) => {
      let (sign, log_abs) = fac.signed_log_det()
      if sign <= 0.0 {
        Err(
          InvalidParameter(
            "non-positive determinant det(I - param*W) <= 0 at param=" +
            param.to_string(),
          ),
        )
      } else {
        Ok(log_abs)
      }
    }
  }
}

///|
/// Compute exact trace `tr(W * (I - param * W)^{-1})` via LU inversion of `I - param * W`.
fn trace_w_ainv(
  w : SpatialWeights,
  param : Double,
) -> Result[Double, PysalError] {
  let n = w.n()
  let a = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a.set(i, j, a.get(i, j) - param * w.values[p])
    }
  }
  let fac = match lu_decompose(a) {
    Ok(f) => f
    Err(err) => return Err(err)
  }
  let (sign, _) = fac.signed_log_det()
  if sign <= 0.0 {
    return Err(
      InvalidParameter("non-positive determinant det(I - param*W) <= 0"),
    )
  }
  let a_inv = match fac.inverse() {
    Ok(m) => m
    Err(err) => return Err(err)
  }
  let mut tr = 0.0
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      tr = tr + w.values[p] * a_inv.get(w.col_idx[p], i)
    }
  }
  Ok(tr)
}

///|
/// Exact analytical first-order score `d(ll_c)/d(rho)` for SAR concentrated ML.
fn sar_analytical_score(
  n : Int32,
  e0_e0 : Double,
  e0_el : Double,
  el_el : Double,
  w : SpatialWeights,
  rho : Double,
) -> Result[Double, PysalError] {
  let sse = e0_e0 - 2.0 * rho * e0_el + rho * rho * el_el
  if sse <= 1.0e-300 {
    return Err(SingularMatrix("zero SAR residual variance"))
  }
  let tr_b = match trace_w_ainv(w, rho) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  Ok(n.to_double() * (e0_el - rho * el_el) / sse - tr_b)
}

///|
/// Exact analytical first-order score `d(ll_c)/d(lambda)` for SEM concentrated ML (via envelope theorem).
fn sem_analytical_score(
  y : Array[Double],
  wy : Array[Double],
  design : Array[Array[Double]],
  wx : Array[Array[Double]],
  w : SpatialWeights,
  lam : Double,
) -> Result[Double, PysalError] {
  let n = y.length()
  let k = design.length()
  let y_s = spatially_filter_vec(y, wy, lam)
  let x_s : Array[Array[Double]] = []
  for j = 0; j < k; j = j + 1 {
    x_s.push(spatially_filter_vec(design[j], wx[j], lam))
  }
  let (b_s, _) = match ols_qr_solve(x_s, y_s) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let xb = compute_xb(design, b_s)
  let wxb = compute_xb(wx, b_s)
  let mut num = 0.0
  let mut sse = 0.0
  for i = 0; i < n; i = i + 1 {
    let wu_i = wy[i] - wxb[i]
    let eps_i = y[i] - xb[i] - lam * wu_i
    num = num + eps_i * wu_i
    sse = sse + eps_i * eps_i
  }
  if sse <= 1.0e-300 {
    return Err(SingularMatrix("zero SEM residual variance"))
  }
  let tr_b = match trace_w_ainv(w, lam) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  Ok(n.to_double() * num / sse - tr_b)
}

///|
/// Evaluate exact SAR concentrated log-likelihood at a specified `rho`.
pub fn sar_log_likelihood_at(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  rho : Double,
  add_intercept~ : Bool = true,
) -> Result[Double, PysalError] {
  let n = y.length()
  if w.n() != n {
    return Err(DimensionMismatch("weights dimension differs from y"))
  }
  let (design, _) = match build_design_matrix(n, x_cols, [], add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let (b0, _) = match ols_qr_solve(design, y) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let (bl, _) = match ols_qr_solve(design, wy) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let xb0 = compute_xb(design, b0)
  let xbl = compute_xb(design, bl)
  let mut sse = 0.0
  for i = 0; i < n; i = i + 1 {
    let ei = y[i] - xb0[i] - rho * (wy[i] - xbl[i])
    sse = sse + ei * ei
  }
  let nf = n.to_double()
  let sigma2 = sse / nf
  if sigma2 <= 1.0e-300 {
    return Err(SingularMatrix("zero SAR residual variance"))
  }
  let ld = match log_det_i_minus_param_w(w, rho) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  Ok(-0.5 * nf * (@math.ln(2.0 * @math.PI) + 1.0 + @math.ln(sigma2)) + ld)
}

///|
/// Spatial Autoregressive Lag Model (`SAR`: `y = rho W y + X beta + eps`) via exact
/// concentrated Maximum Likelihood (Ord 1975 / Anselin 1988 / PySAL `spreg.ML_Lag`),
/// returning exact Fisher Information SEs and LeSage & Pace (2009) spillover impacts.
pub fn sar_ml(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  feature_names~ : Array[String] = [],
  add_intercept~ : Bool = true,
) -> Result[SarResult, PysalError] {
  let n = y.length()
  if n < 4 || w.n() != n {
    return Err(
      DimensionMismatch("SAR ML requires n >= 4 matching weights dimension"),
    )
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (design, names) = match
    build_design_matrix(n, x_cols, feature_names, add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  if n <= k + 1 {
    return Err(InvalidParameter("SAR ML requires n > k + 1"))
  }
  let (rho_min, rho_max) = match spatial_param_bounds(w) {
    Ok(b) => b
    Err(err) => return Err(err)
  }
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let (b0, _) = match ols_qr_solve(design, y) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let (bl, _) = match ols_qr_solve(design, wy) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let xb0 = compute_xb(design, b0)
  let xbl = compute_xb(design, bl)
  let e0 = Array::makei(n, fn(i) { y[i] - xb0[i] })
  let el = Array::makei(n, fn(i) { wy[i] - xbl[i] })
  let e0_e0 = dot(e0, e0)
  let e0_el = dot(e0, el)
  let el_el = dot(el, el)
  let nf = n.to_double()
  let const_ll = -0.5 * nf * (@math.ln(2.0 * @math.PI) + 1.0)
  let neg_ll = fn(rho : Double) -> Double {
    let sse = e0_e0 - 2.0 * rho * e0_el + rho * rho * el_el
    if sse <= 1.0e-300 {
      return 1.0e30
    }
    match log_det_i_minus_param_w(w, rho) {
      Ok(ld) => -(const_ll - 0.5 * nf * @math.ln(sse / nf) + ld)
      Err(_) => 1.0e30
    }
  }
  // Coarse grid search on (rho_min + margin, rho_max - margin) then Brent 1D refinement
  let margin = 1.0e-4 * (rho_max - rho_min)
  let lo = rho_min + margin
  let hi = rho_max - margin
  let grid_steps = 40
  let mut best_idx = 0
  let mut best_val = 1.0e30
  let grid_pts = Array::make(grid_steps + 1, 0.0)
  for g = 0; g <= grid_steps; g = g + 1 {
    let r = lo + (hi - lo) * g.to_double() / grid_steps.to_double()
    grid_pts[g] = r
    let v = neg_ll(r)
    if v < best_val {
      best_val = v
      best_idx = g
    }
  }
  let b_lo = if best_idx > 0 { grid_pts[best_idx - 1] } else { lo }
  let b_hi = if best_idx < grid_steps { grid_pts[best_idx + 1] } else { hi }
  let (rho_brent, neg_ll_brent) = brent_minimize(
    b_lo, b_hi, 1.0e-12, 120, neg_ll,
  )
  // Polish to full IEEE-754 machine precision (~1e-15) via exact analytical score root d(ll_c)/d(rho) = 0
  let mut rho_hat = rho_brent
  let mut neg_ll_opt = neg_ll_brent
  let score_fn = fn(r : Double) -> Double {
    match sar_analytical_score(n, e0_e0, e0_el, el_el, w, r) {
      Ok(s) => s
      Err(_) => @double.not_a_number
    }
  }
  let deltas : Array[Double] = [1.0e-4, 5.0e-3]
  for d_idx = 0; d_idx < deltas.length(); d_idx = d_idx + 1 {
    let delta = deltas[d_idx]
    let r_a = if rho_brent - delta > lo { rho_brent - delta } else { lo }
    let r_b = if rho_brent + delta < hi { rho_brent + delta } else { hi }
    if r_b > r_a {
      match brent_root(r_a, r_b, 1.0e-15, 80, score_fn) {
        Some(r_root) => {
          let v_root = neg_ll(r_root)
          if !v_root.is_nan() && v_root <= neg_ll_opt + 1.0e-13 {
            rho_hat = r_root
            neg_ll_opt = v_root
          }
          break
        }
        None => ()
      }
    }
  }
  let log_lik = -neg_ll_opt
  let log_det = match log_det_i_minus_param_w(w, rho_hat) {
    Ok(ld) => ld
    Err(err) => return Err(err)
  }
  let beta = Array::makei(k, fn(j) { b0[j] - rho_hat * bl[j] })
  let residuals = Array::makei(n, fn(i) { e0[i] - rho_hat * el[i] })
  let sigma2 = dot(residuals, residuals) / nf
  // Exact inverse A^{-1} = (I - rho_hat W)^{-1} for predictions, Fisher info, and spillover impacts
  let a_mat = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a_mat.set(i, j, a_mat.get(i, j) - rho_hat * w.values[p])
    }
  }
  let a_lu = match lu_decompose(a_mat) {
    Ok(f) => f
    Err(err) => return Err(err)
  }
  let a_inv = match a_lu.inverse() {
    Ok(m) => m
    Err(err) => return Err(err)
  }
  let xb = compute_xb(design, beta)
  let fitted = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut s = 0.0
    for j = 0; j < n; j = j + 1 {
      s = s + a_inv.get(i, j) * xb[j]
    }
    fitted[i] = s
  }
  let r_corr = pearson_corr(y, fitted)
  let pseudo_r2 = r_corr * r_corr
  // PySAL spreg.ML_Lag AIC = -2 * logll + 2 * (k + 1)  [parameters: k betas + rho; note PySAL counts k+1]
  // Note: standard information criterion with sigma2 is 2*(k+2); PySAL spreg uses 2*(k+1) for ML_Lag?
  // Let's check: in PySAL spreg/diagnostics.py `akaike(reg)`: `-2*reg.logll + 2*reg.k` where `reg.k = k_x + 1` (includes W_y)!
  let aic = -2.0 * log_lik + 2.0 * (k + 1).to_double()
  // Build B = W * A^{-1} (n x n) for exact Anselin (1988) asymptotic variance-covariance matrix
  let b_mat = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for j = 0; j < n; j = j + 1 {
      let mut s = 0.0
      for p = start; p < end; p = p + 1 {
        s = s + w.values[p] * a_inv.get(w.col_idx[p], j)
      }
      b_mat.set(i, j, s)
    }
  }
  let mut tr_b = 0.0
  let mut tr_btb_plus_bb = 0.0
  for i = 0; i < n; i = i + 1 {
    tr_b = tr_b + b_mat.get(i, i)
    for j = 0; j < n; j = j + 1 {
      let bij = b_mat.get(i, j)
      tr_btb_plus_bb = tr_btb_plus_bb + bij * bij + bij * b_mat.get(j, i)
    }
  }
  let b_xb = match w.lag(fitted) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  // Information matrix of size (k + 2) x (k + 2) for [beta_0..beta_{k-1}, rho, sigma2]
  let p_dim = k + 2
  let info = DenseMatrix::zeros(p_dim, p_dim)
  for a = 0; a < k; a = a + 1 {
    for b = 0; b < k; b = b + 1 {
      info.set(a, b, dot(design[a], design[b]) / sigma2)
    }
    let x_bxb = dot(design[a], b_xb) / sigma2
    info.set(a, k, x_bxb)
    info.set(k, a, x_bxb)
  }
  info.set(k, k, tr_btb_plus_bb + dot(b_xb, b_xb) / sigma2)
  info.set(k, k + 1, tr_b / sigma2)
  info.set(k + 1, k, tr_b / sigma2)
  info.set(k + 1, k + 1, nf / (2.0 * sigma2 * sigma2))
  let beta_se = Array::make(k, 0.0)
  let beta_z = Array::make(k, 0.0)
  let beta_p = Array::make(k, 1.0)
  let mut rho_se = 0.0
  let mut rho_z = 0.0
  let mut rho_p = 1.0
  match lu_decompose(info) {
    Ok(lu_info) =>
      match lu_info.inverse() {
        Ok(vcov) => {
          for j = 0; j < k; j = j + 1 {
            let vj = vcov.get(j, j)
            let se = if vj > 0.0 { vj.sqrt() } else { 0.0 }
            beta_se[j] = se
            let zj = if se > 1.0e-30 { beta[j] / se } else { 0.0 }
            beta_z[j] = zj
            beta_p[j] = normal_two_sided_p(zj)
          }
          let vr = vcov.get(k, k)
          rho_se = if vr > 0.0 { vr.sqrt() } else { 0.0 }
          rho_z = if rho_se > 1.0e-30 { rho_hat / rho_se } else { 0.0 }
          rho_p = normal_two_sided_p(rho_z)
        }
        Err(err) => return Err(err)
      }
    Err(err) => return Err(err)
  }
  // LeSage & Pace (2009) direct, indirect, total spillover impacts
  let mut tr_ainv = 0.0
  let mut sum_ainv = 0.0
  for i = 0; i < n; i = i + 1 {
    tr_ainv = tr_ainv + a_inv.get(i, i)
    for j = 0; j < n; j = j + 1 {
      sum_ainv = sum_ainv + a_inv.get(i, j)
    }
  }
  let mean_diag = tr_ainv / nf
  let mean_total = sum_ainv / nf
  let impacts : Array[SpilloverImpact] = []
  let start_j = if add_intercept { 1 } else { 0 }
  for j = start_j; j < k; j = j + 1 {
    let bj = beta[j]
    let direct = bj * mean_diag
    let total = bj * mean_total
    let indirect = total - direct
    impacts.push({ feature_name: names[j], beta: bj, direct, indirect, total, })
  }
  Ok({
    n,
    k,
    feature_names: names,
    rho: rho_hat,
    rho_se,
    rho_z,
    rho_p,
    rho_min,
    rho_max,
    beta,
    beta_se,
    beta_z,
    beta_p,
    sigma2,
    log_lik,
    aic,
    pseudo_r2,
    log_det,
    fitted,
    residuals,
    impacts,
  })
}

///|
fn spatially_filter_vec(
  v : Array[Double],
  w_v : Array[Double],
  lam : Double,
) -> Array[Double] {
  let n = v.length()
  Array::makei(n, fn(i) { v[i] - lam * w_v[i] })
}

///|
/// Evaluate exact SEM concentrated log-likelihood at a specified `lambda`.
pub fn sem_log_likelihood_at(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  lambda : Double,
  add_intercept~ : Bool = true,
) -> Result[Double, PysalError] {
  let n = y.length()
  if w.n() != n {
    return Err(DimensionMismatch("weights dimension differs from y"))
  }
  let (design, _) = match build_design_matrix(n, x_cols, [], add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let wx : Array[Array[Double]] = []
  for j = 0; j < k; j = j + 1 {
    match w.lag(design[j]) {
      Ok(v) => wx.push(v)
      Err(err) => return Err(err)
    }
  }
  let y_star = spatially_filter_vec(y, wy, lambda)
  let x_star : Array[Array[Double]] = []
  for j = 0; j < k; j = j + 1 {
    x_star.push(spatially_filter_vec(design[j], wx[j], lambda))
  }
  let (beta, _) = match ols_qr_solve(x_star, y_star) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let fit_star = compute_xb(x_star, beta)
  let mut sse = 0.0
  for i = 0; i < n; i = i + 1 {
    let e = y_star[i] - fit_star[i]
    sse = sse + e * e
  }
  let nf = n.to_double()
  let sigma2 = sse / nf
  if sigma2 <= 1.0e-300 {
    return Err(SingularMatrix("zero SEM residual variance"))
  }
  let ld = match log_det_i_minus_param_w(w, lambda) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  Ok(-0.5 * nf * (@math.ln(2.0 * @math.PI) + 1.0 + @math.ln(sigma2)) + ld)
}

///|
/// Spatial Error Model (`SEM`: `y = X beta + u, u = lambda W u + eps`) via exact
/// concentrated Maximum Likelihood (Anselin 1988 / PySAL `spreg.ML_Error`).
pub fn sem_ml(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  feature_names~ : Array[String] = [],
  add_intercept~ : Bool = true,
) -> Result[SemResult, PysalError] {
  let n = y.length()
  if n < 4 || w.n() != n {
    return Err(
      DimensionMismatch("SEM ML requires n >= 4 matching weights dimension"),
    )
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (design, names) = match
    build_design_matrix(n, x_cols, feature_names, add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  if n <= k + 1 {
    return Err(InvalidParameter("SEM ML requires n > k + 1"))
  }
  let (lam_min, lam_max) = match spatial_param_bounds(w) {
    Ok(b) => b
    Err(err) => return Err(err)
  }
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => return Err(err)
  }
  let wx : Array[Array[Double]] = []
  for j = 0; j < k; j = j + 1 {
    match w.lag(design[j]) {
      Ok(v) => wx.push(v)
      Err(err) => return Err(err)
    }
  }
  let nf = n.to_double()
  let const_ll = -0.5 * nf * (@math.ln(2.0 * @math.PI) + 1.0)
  let neg_ll = fn(lam : Double) -> Double {
    let y_s = spatially_filter_vec(y, wy, lam)
    let x_s : Array[Array[Double]] = []
    for j = 0; j < k; j = j + 1 {
      x_s.push(spatially_filter_vec(design[j], wx[j], lam))
    }
    match ols_qr_solve(x_s, y_s) {
      Err(_) => 1.0e30
      Ok((b_s, _)) => {
        let fit_s = compute_xb(x_s, b_s)
        let mut sse = 0.0
        for i = 0; i < n; i = i + 1 {
          let e = y_s[i] - fit_s[i]
          sse = sse + e * e
        }
        if sse <= 1.0e-300 {
          return 1.0e30
        }
        match log_det_i_minus_param_w(w, lam) {
          Ok(ld) => -(const_ll - 0.5 * nf * @math.ln(sse / nf) + ld)
          Err(_) => 1.0e30
        }
      }
    }
  }
  let margin = 1.0e-4 * (lam_max - lam_min)
  let lo = lam_min + margin
  let hi = lam_max - margin
  let grid_steps = 40
  let mut best_idx = 0
  let mut best_val = 1.0e30
  let grid_pts = Array::make(grid_steps + 1, 0.0)
  for g = 0; g <= grid_steps; g = g + 1 {
    let r = lo + (hi - lo) * g.to_double() / grid_steps.to_double()
    grid_pts[g] = r
    let v = neg_ll(r)
    if v < best_val {
      best_val = v
      best_idx = g
    }
  }
  let b_lo = if best_idx > 0 { grid_pts[best_idx - 1] } else { lo }
  let b_hi = if best_idx < grid_steps { grid_pts[best_idx + 1] } else { hi }
  let (lam_brent, neg_ll_brent) = brent_minimize(
    b_lo, b_hi, 1.0e-12, 120, neg_ll,
  )
  // Polish to full IEEE-754 machine precision (~1e-15) via exact analytical score root d(ll_c)/d(lambda) = 0
  let mut lam_hat = lam_brent
  let mut neg_ll_opt = neg_ll_brent
  let score_fn = fn(l : Double) -> Double {
    match sem_analytical_score(y, wy, design, wx, w, l) {
      Ok(s) => s
      Err(_) => @double.not_a_number
    }
  }
  let deltas : Array[Double] = [1.0e-4, 5.0e-3]
  for d_idx = 0; d_idx < deltas.length(); d_idx = d_idx + 1 {
    let delta = deltas[d_idx]
    let l_a = if lam_brent - delta > lo { lam_brent - delta } else { lo }
    let l_b = if lam_brent + delta < hi { lam_brent + delta } else { hi }
    if l_b > l_a {
      match brent_root(l_a, l_b, 1.0e-15, 80, score_fn) {
        Some(l_root) => {
          let v_root = neg_ll(l_root)
          if !v_root.is_nan() && v_root <= neg_ll_opt + 1.0e-13 {
            lam_hat = l_root
            neg_ll_opt = v_root
          }
          break
        }
        None => ()
      }
    }
  }
  let log_lik = -neg_ll_opt
  let log_det = match log_det_i_minus_param_w(w, lam_hat) {
    Ok(ld) => ld
    Err(err) => return Err(err)
  }
  let y_star = spatially_filter_vec(y, wy, lam_hat)
  let x_star : Array[Array[Double]] = []
  for j = 0; j < k; j = j + 1 {
    x_star.push(spatially_filter_vec(design[j], wx[j], lam_hat))
  }
  let (beta, xst_inv) = match ols_qr_solve(x_star, y_star) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let fitted = compute_xb(design, beta)
  let u_residuals = Array::makei(n, fn(i) { y[i] - fitted[i] })
  let fit_star = compute_xb(x_star, beta)
  let eps_residuals = Array::makei(n, fn(i) { y_star[i] - fit_star[i] })
  let sigma2 = dot(eps_residuals, eps_residuals) / nf
  let r_corr = pearson_corr(y, fitted)
  let pseudo_r2 = r_corr * r_corr
  let aic = -2.0 * log_lik + 2.0 * (k + 1).to_double()
  // Exact Fisher Information SEs for beta and lambda (Anselin 1988)
  let beta_se = Array::make(k, 0.0)
  let beta_z = Array::make(k, 0.0)
  let beta_p = Array::make(k, 1.0)
  for j = 0; j < k; j = j + 1 {
    let vj = sigma2 * xst_inv.get(j, j)
    let se = if vj > 0.0 { vj.sqrt() } else { 0.0 }
    beta_se[j] = se
    let zj = if se > 1.0e-30 { beta[j] / se } else { 0.0 }
    beta_z[j] = zj
    beta_p[j] = normal_two_sided_p(zj)
  }
  let a_mat = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a_mat.set(i, j, a_mat.get(i, j) - lam_hat * w.values[p])
    }
  }
  let a_lu = match lu_decompose(a_mat) {
    Ok(f) => f
    Err(err) => return Err(err)
  }
  let a_inv = match a_lu.inverse() {
    Ok(m) => m
    Err(err) => return Err(err)
  }
  let b_mat = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for j = 0; j < n; j = j + 1 {
      let mut s = 0.0
      for p = start; p < end; p = p + 1 {
        s = s + w.values[p] * a_inv.get(w.col_idx[p], j)
      }
      b_mat.set(i, j, s)
    }
  }
  let mut tr_b = 0.0
  let mut tr_btb_plus_bb = 0.0
  for i = 0; i < n; i = i + 1 {
    tr_b = tr_b + b_mat.get(i, i)
    for j = 0; j < n; j = j + 1 {
      let bij = b_mat.get(i, j)
      tr_btb_plus_bb = tr_btb_plus_bb + bij * bij + bij * b_mat.get(j, i)
    }
  }
  let eff_info = tr_btb_plus_bb - 2.0 / nf * tr_b * tr_b
  let lambda_se = if eff_info > 1.0e-30 { (1.0 / eff_info).sqrt() } else { 0.0 }
  let lambda_z = if lambda_se > 1.0e-30 { lam_hat / lambda_se } else { 0.0 }
  let lambda_p = normal_two_sided_p(lambda_z)
  Ok({
    n,
    k,
    feature_names: names,
    lambda: lam_hat,
    lambda_se,
    lambda_z,
    lambda_p,
    lambda_min: lam_min,
    lambda_max: lam_max,
    beta,
    beta_se,
    beta_z,
    beta_p,
    sigma2,
    log_lik,
    aic,
    pseudo_r2,
    log_det,
    fitted,
    u_residuals,
    eps_residuals,
  })
}

///|
/// Spatial Durbin Model (`SDM`: `y = rho W y + alpha + X beta + W X theta + eps`)
/// estimated by exact score-refined concentrated Maximum Likelihood with exact
/// LeSage & Pace (2009) impacts `S_k(W) = (I - rho W)^{-1} (I beta_k + W theta_k)`.
pub fn sdm_ml(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  feature_names~ : Array[String] = [],
) -> Result[SdmResult, PysalError] {
  let n = y.length()
  let k_x = x_cols.length()
  if n < 5 || w.n() != n {
    return Err(
      DimensionMismatch("SDM ML requires n >= 5 matching weights dimension"),
    )
  }
  if k_x == 0 {
    return Err(InvalidParameter("SDM ML requires at least 1 covariate column"))
  }
  let base_names : Array[String] = []
  let aug_cols : Array[Array[Double]] = []
  let aug_names : Array[String] = []
  for j = 0; j < k_x; j = j + 1 {
    let fname = if j < feature_names.length() {
      feature_names[j]
    } else {
      "x" + (j + 1).to_string()
    }
    base_names.push(fname)
    aug_cols.push(x_cols[j])
    aug_names.push(fname)
  }
  for j = 0; j < k_x; j = j + 1 {
    match w.lag(x_cols[j]) {
      Ok(wxj) => {
        aug_cols.push(wxj)
        aug_names.push("W_" + base_names[j])
      }
      Err(err) => return Err(err)
    }
  }
  let sar = match
    sar_ml(y, aug_cols, w, feature_names=aug_names, add_intercept=true) {
    Ok(r) => r
    Err(err) => return Err(err)
  }
  // Compute exact A^{-1} = (I - rho W)^{-1} and B = W A^{-1} = A^{-1} W for SDM impacts
  let a_mat = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a_mat.set(i, j, a_mat.get(i, j) - sar.rho * w.values[p])
    }
  }
  let a_lu = match lu_decompose(a_mat) {
    Ok(f) => f
    Err(err) => return Err(err)
  }
  let a_inv = match a_lu.inverse() {
    Ok(m) => m
    Err(err) => return Err(err)
  }
  let nf = n.to_double()
  let mut tr_ainv = 0.0
  let mut sum_ainv = 0.0
  let mut tr_b = 0.0
  let mut sum_b = 0.0
  for i = 0; i < n; i = i + 1 {
    tr_ainv = tr_ainv + a_inv.get(i, i)
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for j = 0; j < n; j = j + 1 {
      sum_ainv = sum_ainv + a_inv.get(i, j)
      let mut bij = 0.0
      for p = start; p < end; p = p + 1 {
        bij = bij + w.values[p] * a_inv.get(w.col_idx[p], j)
      }
      if i == j {
        tr_b = tr_b + bij
      }
      sum_b = sum_b + bij
    }
  }
  let mean_diag_a = tr_ainv / nf
  let mean_total_a = sum_ainv / nf
  let mean_diag_b = tr_b / nf
  let mean_total_b = sum_b / nf
  let intercept = sar.beta[0]
  let beta : Array[Double] = []
  let theta : Array[Double] = []
  let impacts : Array[SpilloverImpact] = []
  for j = 0; j < k_x; j = j + 1 {
    let bj = sar.beta[1 + j]
    let tj = sar.beta[1 + k_x + j]
    beta.push(bj)
    theta.push(tj)
    let direct = bj * mean_diag_a + tj * mean_diag_b
    let total = bj * mean_total_a + tj * mean_total_b
    let indirect = total - direct
    impacts.push({
      feature_name: base_names[j],
      beta: bj,
      direct,
      indirect,
      total,
    })
  }
  Ok({
    n,
    k_x,
    feature_names: base_names,
    rho: sar.rho,
    rho_se: sar.rho_se,
    rho_z: sar.rho_z,
    rho_p: sar.rho_p,
    rho_min: sar.rho_min,
    rho_max: sar.rho_max,
    intercept,
    beta,
    theta,
    sigma2: sar.sigma2,
    log_lik: sar.log_lik,
    aic: sar.aic,
    pseudo_r2: sar.pseudo_r2,
    log_det: sar.log_det,
    fitted: sar.fitted,
    residuals: sar.residuals,
    impacts,
  })
}

///|
/// Geographically Weighted Regression (`GWR`, Fotheringham, Brunsdon & Charlton 2002 / PySAL `mgwr`)
/// at a specified fixed distance bandwidth or adaptive `k`-nearest-neighbor count.
pub fn gwr_fit(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  points : Array[Point2D],
  bandwidth : Double,
  kernel~ : KernelKind = Bisquare,
  mode~ : GwrKernelMode = AdaptiveKnn,
  feature_names~ : Array[String] = [],
  add_intercept~ : Bool = true,
) -> Result[GwrResult, PysalError] {
  let n = y.length()
  if n < 4 || points.length() != n {
    return Err(
      DimensionMismatch("GWR requires n >= 4 matching coordinates length"),
    )
  }
  if bandwidth <= 0.0 || bandwidth.is_nan() || bandwidth.is_inf() {
    return Err(InvalidParameter("GWR bandwidth must be finite and > 0"))
  }
  match validate_finite_vector(y, n, "y") {
    Err(err) => return Err(err)
    Ok(_) => ()
  }
  let (design, names) = match
    build_design_matrix(n, x_cols, feature_names, add_intercept) {
    Ok(pair) => pair
    Err(err) => return Err(err)
  }
  let k = design.length()
  let k_adapt = match mode {
    AdaptiveKnn => {
      let kk = bandwidth.round().to_int()
      if kk < k + 1 || kk > n {
        return Err(
          InvalidParameter(
            "adaptive GWR k must satisfy k_params + 1 <= k <= n (got " +
            kk.to_string() +
            ")",
          ),
        )
      }
      kk
    }
    FixedDistance => 0
  }
  // Precompute pairwise distance matrix (n x n)
  let dist_mat = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      let d = euclid_dist(points[i], points[j])
      dist_mat.set(i, j, d)
      dist_mat.set(j, i, d)
    }
  }
  let local_betas : Array[Array[Double]] = []
  let fitted = Array::make(n, 0.0)
  let residuals = Array::make(n, 0.0)
  let hat_diag = Array::make(n, 0.0)
  let mut tr_s = 0.0
  let mut tr_sts = 0.0
  let all_weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let bw_i = match mode {
      FixedDistance => bandwidth
      AdaptiveKnn => {
        let row_d = Array::makei(n, fn(j) { dist_mat.get(i, j) })
        row_d.sort_by(fn(a, b) { a.compare(b) })
        let d_k = row_d[k_adapt - 1]
        // Tiny multiplier for Bisquare so the k-th neighbor has non-zero support matching mgwr
        match kernel {
          Gaussian => if d_k > 1.0e-12 { d_k } else { 1.0e-12 }
          Bisquare => if d_k > 1.0e-12 { d_k * 1.0000001 } else { 1.0e-12 }
        }
      }
    }
    let wi = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      wi[j] = eval_kernel_weight(dist_mat.get(i, j), bw_i, kernel)
    }
    all_weights.push(wi)
    // Weighted least squares: (X^T W_i X) beta_i = X^T W_i y
    let xtwx = DenseMatrix::zeros(k, k)
    let xtwy = Array::make(k, 0.0)
    for a = 0; a < k; a = a + 1 {
      let col_a = design[a]
      let mut sy = 0.0
      for p = 0; p < n; p = p + 1 {
        let w_p = wi[p]
        if w_p > 0.0 {
          sy = sy + col_a[p] * w_p * y[p]
        }
      }
      xtwy[a] = sy
      for b = a; b < k; b = b + 1 {
        let col_b = design[b]
        let mut s = 0.0
        for p = 0; p < n; p = p + 1 {
          let w_p = wi[p]
          if w_p > 0.0 {
            s = s + col_a[p] * w_p * col_b[p]
          }
        }
        xtwx.set(a, b, s)
        xtwx.set(b, a, s)
      }
    }
    let lu_w = match lu_decompose(xtwx) {
      Ok(f) => f
      Err(err) => return Err(err)
    }
    let beta_i = match lu_w.solve_vec(xtwy) {
      Ok(b) => b
      Err(err) => return Err(err)
    }
    local_betas.push(beta_i)
    let mut y_hat_i = 0.0
    let xi = Array::make(k, 0.0)
    for c = 0; c < k; c = c + 1 {
      let xic = design[c][i]
      xi[c] = xic
      y_hat_i = y_hat_i + xic * beta_i[c]
    }
    fitted[i] = y_hat_i
    residuals[i] = y[i] - y_hat_i
    // Hat matrix row s_i^T = x_i^T (X^T W_i X)^{-1} X^T W_i
    let xi_inv = match lu_w.solve_vec(xi) {
      Ok(v) => v
      Err(err) => return Err(err)
    }
    let mut row_sq = 0.0
    for j = 0; j < n; j = j + 1 {
      let wj = wi[j]
      if wj > 0.0 {
        let mut dot_xj = 0.0
        for c = 0; c < k; c = c + 1 {
          dot_xj = dot_xj + xi_inv[c] * design[c][j]
        }
        let s_ij = dot_xj * wj
        if j == i {
          hat_diag[i] = s_ij
          tr_s = tr_s + s_ij
        }
        row_sq = row_sq + s_ij * s_ij
      }
    }
    tr_sts = tr_sts + row_sq
  }
  let nf = n.to_double()
  let rss = dot(residuals, residuals)
  let sigma2 = rss / nf
  let mean_y = vec_mean(y)
  let mut tss = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y[i] - mean_y
    tss = tss + d * d
  }
  let r2 = if tss > 1.0e-30 { 1.0 - rss / tss } else { 0.0 }
  // Exact Hurvich et al. (1998) / PySAL mgwr AIC & AICc
  let aic_base = if sigma2 > 1.0e-300 {
    nf * @math.ln(sigma2) + nf * @math.ln(2.0 * @math.PI)
  } else {
    -1.0e12
  }
  let aic = aic_base + nf + 2.0 * tr_s
  let aicc_den = nf - 2.0 - tr_s
  let aicc = if aicc_den > 1.0e-9 {
    aic_base + nf * (nf + tr_s) / aicc_den
  } else {
    1.0e30
  }
  // Exact local weighted R^2_i (Fotheringham et al. 2002 / PySAL mgwr)
  let local_r2 = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let wi = all_weights[i]
    let mut w_sum = 0.0
    let mut wy_sum = 0.0
    for j = 0; j < n; j = j + 1 {
      w_sum = w_sum + wi[j]
      wy_sum = wy_sum + wi[j] * y[j]
    }
    let y_bar_w = if w_sum > 1.0e-30 { wy_sum / w_sum } else { mean_y }
    let mut tss_i = 0.0
    let mut rss_i = 0.0
    for j = 0; j < n; j = j + 1 {
      let wj = wi[j]
      if wj > 0.0 {
        let dt = y[j] - y_bar_w
        let dr = y[j] - fitted[j]
        tss_i = tss_i + wj * dt * dt
        rss_i = rss_i + wj * dr * dr
      }
    }
    local_r2[i] = if tss_i > 1.0e-30 { 1.0 - rss_i / tss_i } else { 0.0 }
  }
  Ok({
    n,
    k,
    feature_names: names,
    kernel,
    mode,
    bandwidth: match mode {
      AdaptiveKnn => k_adapt.to_double()
      FixedDistance => bandwidth
    },
    local_betas,
    fitted,
    residuals,
    local_r2,
    hat_diag,
    tr_s,
    tr_sts,
    rss,
    sigma2,
    r2,
    aicc,
    aic,
  })
}

///|
/// Automatic Golden-Section AICc optimal bandwidth selector for GWR (fixed distance or adaptive KNN).
pub fn gwr_select_bandwidth(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  points : Array[Point2D],
  kernel~ : KernelKind = Bisquare,
  mode~ : GwrKernelMode = AdaptiveKnn,
  feature_names~ : Array[String] = [],
  add_intercept~ : Bool = true,
) -> Result[GwrResult, PysalError] {
  let n = y.length()
  if n < 6 || points.length() != n {
    return Err(
      DimensionMismatch(
        "GWR AICc bandwidth selection requires n >= 6 matching coordinates length",
      ),
    )
  }
  let k_params = x_cols.length() + (if add_intercept { 1 } else { 0 })
  match mode {
    AdaptiveKnn => {
      let lo_k = if k_params + 4 < n { k_params + 4 } else { k_params + 2 }
      let hi_k = n
      if lo_k >= hi_k {
        return Err(
          InvalidParameter(
            "too few observations for adaptive GWR bandwidth search",
          ),
        )
      }
      let (best_k, _) = golden_section_minimize_int(lo_k, hi_k, fn(kk : Int32) {
        match
          gwr_fit(
            y,
            x_cols,
            points,
            kk.to_double(),
            kernel~,
            mode=AdaptiveKnn,
            feature_names~,
            add_intercept~,
          ) {
          Ok(res) => res.aicc
          Err(_) => 1.0e30
        }
      })
      gwr_fit(
        y,
        x_cols,
        points,
        best_k.to_double(),
        kernel~,
        mode=AdaptiveKnn,
        feature_names~,
        add_intercept~,
      )
    }
    FixedDistance => {
      // Determine natural distance scale [d_lo, d_hi] from pairwise distances
      let mut max_d = 0.0
      let mut min_pos = @double.max_value
      for i = 0; i < n; i = i + 1 {
        let mut nth = @double.max_value
        for j = 0; j < n; j = j + 1 {
          if i != j {
            let d = euclid_dist(points[i], points[j])
            if d > max_d {
              max_d = d
            }
            if d > 1.0e-12 && d < nth {
              nth = d
            }
          }
        }
        if nth < min_pos {
          min_pos = nth
        }
      }
      if max_d <= 1.0e-12 {
        return Err(
          InvalidParameter(
            "all coordinates coincide; cannot select fixed GWR bandwidth",
          ),
        )
      }
      let lo_bw = if min_pos * 0.5 > max_d * 0.02 {
        min_pos * 0.5
      } else {
        max_d * 0.02
      }
      let hi_bw = max_d * 1.5
      let (best_bw, _) = golden_section_minimize(lo_bw, hi_bw, 1.0e-6, 60, fn(
        bw : Double,
      ) {
        match
          gwr_fit(
            y,
            x_cols,
            points,
            bw,
            kernel~,
            mode=FixedDistance,
            feature_names~,
            add_intercept~,
          ) {
          Ok(res) => res.aicc
          Err(_) => 1.0e30
        }
      })
      gwr_fit(
        y,
        x_cols,
        points,
        best_bw,
        kernel~,
        mode=FixedDistance,
        feature_names~,
        add_intercept~,
      )
    }
  }
}
