///|
fn make_check(
  name : String,
  measured : Double,
  tolerance : Double,
  ok_cond : Bool,
  detail : String,
) -> AuditCheck {
  let valid_num = !measured.is_nan() && !measured.is_inf()
  { name, passed: valid_num && ok_cond, measured, tolerance, detail, }
}

///|
fn finalize_certificate(
  scope : String,
  checks : Array[AuditCheck],
) -> AuditCertificate {
  let mut passed = 0
  let mut failed = 0
  for i = 0; i < checks.length(); i = i + 1 {
    if checks[i].passed {
      passed = passed + 1
    } else {
      failed = failed + 1
    }
  }
  {
    scope,
    certified: failed == 0 && passed > 0,
    passed_count: passed,
    failed_count: failed,
    checks,
  }
}

///|
/// Independent verification certificate for ESDA outputs (`MoranResult`, `LisaResult`, optional `GearyResult`).
/// Recomputes weight invariants (`S0/S1/S2`, row sums), Global Moran's `I` and analytical variances,
/// exact LISA-to-Global identity `sum(I_i) / S0 == I_global`, and optional Geary's `C` from scratch.
/// Fails closed (`certified = false`) if any output field was tampered or inconsistent.
pub fn audit_esda(
  y : Array[Double],
  w : SpatialWeights,
  moran : MoranResult,
  lisa : LisaResult,
  geary~ : GearyResult? = None,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let n = w.n()
  // 1. Dimension & coverage check
  let dim_ok = n >= 4 &&
    y.length() == n &&
    moran.n == n &&
    lisa.n == n &&
    lisa.local_i.length() == n
  checks.push(
    make_check(
      "esda_dimension_coverage",
      n.to_double(),
      4.0,
      dim_ok,
      "n=" + n.to_string() + ", y.len=" + y.length().to_string(),
    ),
  )
  if !dim_ok {
    return finalize_certificate("esda", checks)
  }
  // 2. Weight row-sum & S0/S1/S2 invariants
  let (s0, s1, s2) = w.s0_s1_s2()
  let mut max_row_err = 0.0
  let mut non_island_rows = 0
  for i = 0; i < n; i = i + 1 {
    let rs = w.row_sum(i)
    if rs > 0.0 {
      non_island_rows = non_island_rows + 1
      match w.get_transform() {
        RowStandardized => {
          let err = (rs - 1.0).abs()
          if err > max_row_err {
            max_row_err = err
          }
        }
        Binary => ()
        VarianceStabilizing => ()
        Spectral => ()
      }
    }
  }
  checks.push(
    make_check(
      "weights_row_sum_invariant",
      max_row_err,
      1.0e-12,
      s0 > 0.0 && non_island_rows > 0 && max_row_err <= 1.0e-12,
      "transform=" + w.get_transform().code() + ", S0=" + s0.to_string(),
    ),
  )
  let s_err = (s0 - moran.s0).abs() +
    (s1 - moran.s1).abs() +
    (s2 - moran.s2).abs()
  checks.push(
    make_check(
      "weights_s0_s1_s2_parity",
      s_err,
      1.0e-11,
      s_err <= 1.0e-11,
      "recomputed S0/S1/S2 drift vs MoranResult",
    ),
  )
  // 3. Independent Global Moran's I & analytical expectation/variance recomputation
  let mean_y = vec_mean(y)
  let z = Array::makei(n, fn(i) { y[i] - mean_y })
  let z2 = dot(z, z)
  let mut qf = 0.0
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    let mut lag_i = 0.0
    for p = start; p < end; p = p + 1 {
      lag_i = lag_i + w.values[p] * z[w.col_idx[p]]
    }
    qf = qf + z[i] * lag_i
  }
  let nf = n.to_double()
  let i_ref = if z2 > 1.0e-30 && s0 > 1.0e-30 {
    nf / s0 * (qf / z2)
  } else {
    @double.not_a_number
  }
  let i_drift = (moran.i_stat - i_ref).abs()
  checks.push(
    make_check(
      "moran_i_recomputation",
      i_drift,
      1.0e-12,
      i_drift <= 1.0e-12,
      "reported=" + moran.i_stat.to_string() + ", ref=" + i_ref.to_string(),
    ),
  )
  let ei_ref = -1.0 / (nf - 1.0)
  let ei_drift = (moran.ei - ei_ref).abs()
  let s0_sq = s0 * s0
  let vi_norm_ref = (nf * nf * s1 - nf * s2 + 3.0 * s0_sq) /
    ((nf * nf - 1.0) * s0_sq) -
    ei_ref * ei_ref
  let vi_drift = (moran.vi_norm - vi_norm_ref).abs()
  let z_norm_ref = if vi_norm_ref > 1.0e-30 {
    (i_ref - ei_ref) / vi_norm_ref.sqrt()
  } else {
    0.0
  }
  let p_norm_ref = normal_two_sided_p(z_norm_ref)
  let moment_drift = ei_drift +
    vi_drift +
    (moran.z_norm - z_norm_ref).abs() +
    (moran.p_norm - p_norm_ref).abs()
  checks.push(
    make_check(
      "moran_analytical_moments",
      moment_drift,
      1.0e-11,
      moment_drift <= 1.0e-11 &&
      moran.p_norm >= 0.0 &&
      moran.p_norm <= 1.0 &&
      moran.p_rand >= 0.0 &&
      moran.p_rand <= 1.0 &&
      moran.p_sim > 0.0 &&
      moran.p_sim <= 1.0,
      "E[I]/V_N[I]/z_N/p_N drift=" + moment_drift.to_string(),
    ),
  )
  // 4. Exact LISA-to-Global identity: sum_i(I_i) / S0 == I_global (and per-element recomputation)
  let m2 = z2 / nf
  let mut sum_lisa = 0.0
  let mut max_lisa_elem_err = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_lisa = sum_lisa + lisa.local_i[i]
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    let mut lag_z = 0.0
    for p = start; p < end; p = p + 1 {
      lag_z = lag_z + w.values[p] * z[w.col_idx[p]]
    }
    let li_ref = z[i] * lag_z / m2
    let e = (lisa.local_i[i] - li_ref).abs()
    if e > max_lisa_elem_err {
      max_lisa_elem_err = e
    }
  }
  let lisa_global_identity_err = (sum_lisa / s0 - moran.i_stat).abs() +
    (lisa.global_i_from_local - moran.i_stat).abs()
  checks.push(
    make_check(
      "lisa_to_global_identity",
      lisa_global_identity_err,
      1.0e-12,
      lisa_global_identity_err <= 1.0e-12,
      "sum(I_i)/S0=" +
      (sum_lisa / s0).to_string() +
      " vs global I=" +
      moran.i_stat.to_string(),
    ),
  )
  checks.push(
    make_check(
      "lisa_element_recomputation",
      max_lisa_elem_err,
      1.0e-12,
      max_lisa_elem_err <= 1.0e-12 &&
      lisa.hh_count +
      lisa.ll_count +
      lisa.hl_count +
      lisa.lh_count +
      lisa.ns_count ==
      n,
      "max |I_i - ref|=" + max_lisa_elem_err.to_string(),
    ),
  )
  // 5. Optional Geary's C independent check
  match geary {
    None => ()
    Some(gr) => {
      let mut num = 0.0
      for i = 0; i < n; i = i + 1 {
        let start = w.row_ptr[i]
        let end = w.row_ptr[i + 1]
        for p = start; p < end; p = p + 1 {
          let d = y[i] - y[w.col_idx[p]]
          num = num + w.values[p] * d * d
        }
      }
      let c_ref = (nf - 1.0) / (2.0 * s0) * (num / z2)
      let c_err = (gr.c_stat - c_ref).abs()
      checks.push(
        make_check(
          "geary_c_recomputation",
          c_err,
          1.0e-12,
          c_err <= 1.0e-12 && gr.c_stat >= 0.0,
          "reported C=" + gr.c_stat.to_string() + ", ref=" + c_ref.to_string(),
        ),
      )
    }
  }
  finalize_certificate("esda", checks)
}

///|
/// Independent verification certificate for spatial econometric models (`OLS`, `LM`, `SAR`, `SEM`).
/// Checks OLS residual orthogonality (`X^T e = 0`), Anselin SARMA algebraic identity,
/// exact `ln|I - param W|` recomputation, SAR/SEM residual equations, first-order ML optimality
/// (`|dL/drho| ~ 0`, `|dL/dlambda| ~ 0`), and LeSage-Pace spillover conservation (`Direct + Indirect == Total`).
pub fn audit_spreg(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  w : SpatialWeights,
  ols : OlsResult,
  lm : LmDiagnostics,
  sar : SarResult,
  sem : SemResult,
  add_intercept~ : Bool = true,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let n = y.length()
  let (design, _) = match build_design_matrix(n, x_cols, [], add_intercept) {
    Ok(pair) => pair
    Err(err) => {
      checks.push(
        make_check("spreg_design_valid", 1.0, 0.0, false, err.message()),
      )
      return finalize_certificate("spreg", checks)
    }
  }
  let k = design.length()
  let dim_ok = w.n() == n &&
    ols.n == n &&
    sar.n == n &&
    sem.n == n &&
    ols.k == k &&
    sar.k == k &&
    sem.k == k &&
    ols.beta.length() == k &&
    sar.beta.length() == k &&
    sem.beta.length() == k
  checks.push(
    make_check(
      "spreg_dimension_parity",
      n.to_double(),
      4.0,
      dim_ok,
      "n=" + n.to_string() + ", k=" + k.to_string(),
    ),
  )
  if !dim_ok {
    return finalize_certificate("spreg", checks)
  }
  let wy = match w.lag(y) {
    Ok(v) => v
    Err(err) => {
      checks.push(make_check("spreg_wy_lag", 1.0, 0.0, false, err.message()))
      return finalize_certificate("spreg", checks)
    }
  }
  // 1. OLS normal equation orthogonality ||X^T e||_inf & residual equation
  let ols_xb = compute_xb(design, ols.beta)
  let mut max_ols_res_err = 0.0
  let mut max_ols_orth = 0.0
  for i = 0; i < n; i = i + 1 {
    let e_ref = y[i] - ols_xb[i]
    let d = (ols.residuals[i] - e_ref).abs()
    if d > max_ols_res_err {
      max_ols_res_err = d
    }
  }
  for j = 0; j < k; j = j + 1 {
    let g = dot(design[j], ols.residuals).abs()
    if g > max_ols_orth {
      max_ols_orth = g
    }
  }
  checks.push(
    make_check(
      "ols_orthogonality",
      max_ols_orth + max_ols_res_err,
      1.0e-8,
      max_ols_orth <= 1.0e-8 && max_ols_res_err <= 1.0e-10,
      "||X^T e||_inf=" +
      max_ols_orth.to_string() +
      ", res_err=" +
      max_ols_res_err.to_string(),
    ),
  )
  // 2. Anselin (1996) SARMA algebraic identity: LM_err + RLM_lag == LM_lag + RLM_err == SARMA
  let sarma_alt1 = lm.lm_error + lm.rlm_lag
  let sarma_alt2 = lm.lm_lag + lm.rlm_error
  let sarma_err = (sarma_alt1 - sarma_alt2).abs() +
    (lm.sarma - sarma_alt1).abs()
  checks.push(
    make_check(
      "lm_sarma_identity",
      sarma_err,
      1.0e-10,
      sarma_err <= 1.0e-10 && lm.lm_error >= 0.0 && lm.lm_lag >= 0.0,
      "LM_err+RLM_lag=" +
      sarma_alt1.to_string() +
      " vs LM_lag+RLM_err=" +
      sarma_alt2.to_string(),
    ),
  )
  // 3. SAR domain, log-det, residual equation & X^T e_SAR orthogonality
  let sar_in_domain = sar.rho > sar.rho_min && sar.rho < sar.rho_max
  let sar_ld_err = match log_det_i_minus_param_w(w, sar.rho) {
    Ok(ld_ref) => (sar.log_det - ld_ref).abs()
    Err(_) => 1.0e9
  }
  let sar_xb = compute_xb(design, sar.beta)
  let mut max_sar_res_err = 0.0
  let mut max_sar_orth = 0.0
  for i = 0; i < n; i = i + 1 {
    let e_ref = y[i] - sar.rho * wy[i] - sar_xb[i]
    let d = (sar.residuals[i] - e_ref).abs()
    if d > max_sar_res_err {
      max_sar_res_err = d
    }
  }
  for j = 0; j < k; j = j + 1 {
    let g = dot(design[j], sar.residuals).abs()
    if g > max_sar_orth {
      max_sar_orth = g
    }
  }
  checks.push(
    make_check(
      "sar_residuals_and_logdet",
      sar_ld_err + max_sar_res_err + max_sar_orth,
      1.0e-8,
      sar_in_domain &&
      sar_ld_err <= 1.0e-10 &&
      max_sar_res_err <= 1.0e-10 &&
      max_sar_orth <= 1.0e-8,
      "rho=" +
      sar.rho.to_string() +
      ", ld_err=" +
      sar_ld_err.to_string() +
      ", orth=" +
      max_sar_orth.to_string(),
    ),
  )
  // 4. SAR exact concentrated log-likelihood parity & first-order ML optimality dL/drho ~ 0
  let h_step = 1.0e-5
  let sar_ll_ref = sar_log_likelihood_at(y, x_cols, w, sar.rho, add_intercept~)
  let sar_ll_p = sar_log_likelihood_at(
    y,
    x_cols,
    w,
    sar.rho + h_step,
    add_intercept~,
  )
  let sar_ll_m = sar_log_likelihood_at(
    y,
    x_cols,
    w,
    sar.rho - h_step,
    add_intercept~,
  )
  let (sar_ll_err, sar_grad) = match (sar_ll_ref, sar_ll_p, sar_ll_m) {
    (Ok(l0), Ok(lp), Ok(lm_v)) =>
      ((sar.log_lik - l0).abs(), ((lp - lm_v) / (2.0 * h_step)).abs())
    _ => (1.0e9, 1.0e9)
  }
  checks.push(
    make_check(
      "sar_ml_first_order_optimality",
      sar_grad,
      1.0e-3,
      sar_ll_err <= 1.0e-9 && sar_grad <= 1.0e-3,
      "ll_err=" + sar_ll_err.to_string() + ", |dL/drho|=" + sar_grad.to_string(),
    ),
  )
  // 5. SAR LeSage & Pace spillover conservation (Direct + Indirect == Total)
  let mut max_spill_err = 0.0
  for j = 0; j < sar.impacts.length(); j = j + 1 {
    let imp = sar.impacts[j]
    let d = (imp.direct + imp.indirect - imp.total).abs()
    if d > max_spill_err {
      max_spill_err = d
    }
  }
  checks.push(
    make_check(
      "sar_spillover_conservation",
      max_spill_err,
      1.0e-12,
      max_spill_err <= 1.0e-12 &&
      sar.impacts.length() == (if add_intercept { k - 1 } else { k }),
      "max |direct + indirect - total|=" + max_spill_err.to_string(),
    ),
  )
  // 6. SEM domain, log-det, GLS orthogonality & exact filtered residual equation
  let sem_in_domain = sem.lambda > sem.lambda_min && sem.lambda < sem.lambda_max
  let sem_ld_err = match log_det_i_minus_param_w(w, sem.lambda) {
    Ok(ld_ref) => (sem.log_det - ld_ref).abs()
    Err(_) => 1.0e9
  }
  let sem_xb = compute_xb(design, sem.beta)
  let u_ref = Array::makei(n, fn(i) { y[i] - sem_xb[i] })
  let wu_ref = match w.lag(u_ref) {
    Ok(v) => v
    Err(_) => Array::make(n, @double.not_a_number)
  }
  let mut max_sem_res_err = 0.0
  for i = 0; i < n; i = i + 1 {
    let eps_ref = u_ref[i] - sem.lambda * wu_ref[i]
    let d = (sem.eps_residuals[i] - eps_ref).abs() +
      (sem.u_residuals[i] - u_ref[i]).abs()
    if d > max_sem_res_err {
      max_sem_res_err = d
    }
  }
  let mut max_sem_orth = 0.0
  for j = 0; j < k; j = j + 1 {
    match w.lag(design[j]) {
      Ok(wxj) => {
        let xs = spatially_filter_vec(design[j], wxj, sem.lambda)
        let g = dot(xs, sem.eps_residuals).abs()
        if g > max_sem_orth {
          max_sem_orth = g
        }
      }
      Err(_) => max_sem_orth = 1.0e9
    }
  }
  checks.push(
    make_check(
      "sem_residuals_and_gls_orthogonality",
      sem_ld_err + max_sem_res_err + max_sem_orth,
      1.0e-8,
      sem_in_domain &&
      sem_ld_err <= 1.0e-10 &&
      max_sem_res_err <= 1.0e-10 &&
      max_sem_orth <= 1.0e-8,
      "lambda=" +
      sem.lambda.to_string() +
      ", ld_err=" +
      sem_ld_err.to_string() +
      ", gls_orth=" +
      max_sem_orth.to_string(),
    ),
  )
  // 7. SEM exact log-likelihood parity & first-order ML optimality dL/dlambda ~ 0
  let sem_ll_ref = sem_log_likelihood_at(
    y,
    x_cols,
    w,
    sem.lambda,
    add_intercept~,
  )
  let sem_ll_p = sem_log_likelihood_at(
    y,
    x_cols,
    w,
    sem.lambda + h_step,
    add_intercept~,
  )
  let sem_ll_m = sem_log_likelihood_at(
    y,
    x_cols,
    w,
    sem.lambda - h_step,
    add_intercept~,
  )
  let (sem_ll_err, sem_grad) = match (sem_ll_ref, sem_ll_p, sem_ll_m) {
    (Ok(l0), Ok(lp), Ok(lm_v)) =>
      ((sem.log_lik - l0).abs(), ((lp - lm_v) / (2.0 * h_step)).abs())
    _ => (1.0e9, 1.0e9)
  }
  checks.push(
    make_check(
      "sem_ml_first_order_optimality",
      sem_grad,
      1.0e-3,
      sem_ll_err <= 1.0e-9 && sem_grad <= 1.0e-3,
      "ll_err=" +
      sem_ll_err.to_string() +
      ", |dL/dlambda|=" +
      sem_grad.to_string(),
    ),
  )
  finalize_certificate("spreg", checks)
}
