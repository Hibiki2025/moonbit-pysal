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
  // 2. Weight transform invariants (R row sums, B unit weights, V S0=n, S positive S0) & S0/S1/S2
  let (s0, s1, s2) = w.s0_s1_s2()
  let mut max_transform_err = 0.0
  let mut non_island_rows = 0
  for i = 0; i < n; i = i + 1 {
    let rs = w.row_sum(i)
    if rs > 0.0 {
      non_island_rows = non_island_rows + 1
      match w.get_transform() {
        RowStandardized => {
          let err = (rs - 1.0).abs()
          if err > max_transform_err {
            max_transform_err = err
          }
        }
        Binary => {
          let start = w.row_ptr[i]
          let end = w.row_ptr[i + 1]
          for p = start; p < end; p = p + 1 {
            if w.values[p] <= 0.0 ||
              w.values[p].is_nan() ||
              w.values[p].is_inf() {
              max_transform_err = 1.0
            }
          }
        }
        VarianceStabilizing => ()
        Spectral => ()
      }
    }
  }
  match w.get_transform() {
    VarianceStabilizing => {
      let s0_err = (s0 - n.to_double()).abs()
      if s0_err > max_transform_err {
        max_transform_err = s0_err
      }
    }
    Binary => ()
    RowStandardized => ()
    Spectral => ()
  }
  checks.push(
    make_check(
      "weights_row_sum_invariant",
      max_transform_err,
      1.0e-11,
      s0 > 0.0 && non_island_rows > 0 && max_transform_err <= 1.0e-11,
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
  let mut z2 = 0.0
  let mut z4 = 0.0
  for i = 0; i < n; i = i + 1 {
    let zi2 = z[i] * z[i]
    z2 = z2 + zi2
    z4 = z4 + zi2 * zi2
  }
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
  let vi_norm_raw = (nf * nf * s1 - nf * s2 + 3.0 * s0_sq) /
    ((nf * nf - 1.0) * s0_sq) -
    ei_ref * ei_ref
  let vi_norm_ref = if vi_norm_raw > 0.0 { vi_norm_raw } else { 0.0 }
  let vi_drift = (moran.vi_norm - vi_norm_ref).abs()
  let z_norm_ref = if vi_norm_ref > 1.0e-30 {
    (i_ref - ei_ref) / vi_norm_ref.sqrt()
  } else {
    0.0
  }
  let p_norm_ref = normal_two_sided_p(z_norm_ref)
  // Independent Randomization variance (Cliff & Ord 1981 eq. 2.21)
  let b2 = nf * z4 / (z2 * z2)
  let vi_rand_raw = (
      nf * ((nf * nf - 3.0 * nf + 3.0) * s1 - nf * s2 + 3.0 * s0_sq) -
      b2 * ((nf * nf - nf) * s1 - 2.0 * nf * s2 + 6.0 * s0_sq)
    ) /
    ((nf - 1.0) * (nf - 2.0) * (nf - 3.0) * s0_sq) -
    ei_ref * ei_ref
  let vi_rand_ref = if vi_rand_raw > 0.0 { vi_rand_raw } else { 0.0 }
  let z_rand_ref = if vi_rand_ref > 1.0e-30 {
    (i_ref - ei_ref) / vi_rand_ref.sqrt()
  } else {
    0.0
  }
  let p_rand_ref = normal_two_sided_p(z_rand_ref)
  let moment_drift = ei_drift +
    vi_drift +
    (moran.z_norm - z_norm_ref).abs() +
    (moran.p_norm - p_norm_ref).abs() +
    (moran.vi_rand - vi_rand_ref).abs() +
    (moran.z_rand - z_rand_ref).abs() +
    (moran.p_rand - p_rand_ref).abs()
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
      "E[I]/V_N/V_R/z/p drift=" + moment_drift.to_string(),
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
  // 5. Optional Geary's C independent check (C + Normal & Randomization variances)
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
      let vc_norm_raw = ((2.0 * s1 + s2) * (nf - 1.0) - 4.0 * s0_sq) /
        (2.0 * (nf + 1.0) * s0_sq)
      let vc_norm_ref = if vc_norm_raw > 0.0 { vc_norm_raw } else { 0.0 }
      let term1 = (nf - 1.0) * s1 * (nf * nf - 3.0 * nf + 3.0 - (nf - 1.0) * b2)
      let term2 = -0.25 *
        (nf - 1.0) *
        s2 *
        (nf * nf + 3.0 * nf - 6.0 - (nf * nf - nf + 2.0) * b2)
      let term3 = s0_sq * (nf * nf - 3.0 - (nf - 1.0) * (nf - 1.0) * b2)
      let vc_rand_raw = (term1 + term2 + term3) /
        (nf * (nf - 2.0) * (nf - 3.0) * s0_sq)
      let vc_rand_ref = if vc_rand_raw > 0.0 { vc_rand_raw } else { 0.0 }
      let c_err = (gr.c_stat - c_ref).abs() +
        (gr.vc_norm - vc_norm_ref).abs() +
        (gr.vc_rand - vc_rand_ref).abs()
      checks.push(
        make_check(
          "geary_c_recomputation",
          c_err,
          1.0e-11,
          c_err <= 1.0e-11 && gr.c_stat >= 0.0,
          "reported C=" +
          gr.c_stat.to_string() +
          ", ref=" +
          c_ref.to_string() +
          ", total_drift=" +
          c_err.to_string(),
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
  // 4. SAR exact concentrated log-likelihood parity & exact analytical score dL/drho == 0
  let sar_ll_ref = sar_log_likelihood_at(y, x_cols, w, sar.rho, add_intercept~)
  let sar_score_res : Result[Double, PysalError] = match
    (ols_qr_solve(design, y), ols_qr_solve(design, wy)) {
    (Ok((b0, _)), Ok((bl, _))) => {
      let xb0 = compute_xb(design, b0)
      let xbl = compute_xb(design, bl)
      let e0 = Array::makei(n, fn(i) { y[i] - xb0[i] })
      let el = Array::makei(n, fn(i) { wy[i] - xbl[i] })
      sar_analytical_score(n, dot(e0, e0), dot(e0, el), dot(el, el), w, sar.rho)
    }
    (Err(err), _) => Err(err)
    (Ok(_), Err(err)) => Err(err)
  }
  let (sar_ll_err, sar_grad) = match (sar_ll_ref, sar_score_res) {
    (Ok(l0), Ok(sc)) => ((sar.log_lik - l0).abs(), sc.abs())
    _ => (1.0e9, 1.0e9)
  }
  checks.push(
    make_check(
      "sar_ml_first_order_optimality",
      sar_grad,
      1.0e-6,
      sar_ll_err <= 1.0e-9 && sar_grad <= 1.0e-6,
      "ll_err=" + sar_ll_err.to_string() + ", |dL/drho|=" + sar_grad.to_string(),
    ),
  )
  // 5. SAR LeSage & Pace spillover independent recomputation & conservation
  let a_sar = DenseMatrix::identity(n)
  for i = 0; i < n; i = i + 1 {
    let start = w.row_ptr[i]
    let end = w.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = w.col_idx[p]
      a_sar.set(i, j, a_sar.get(i, j) - sar.rho * w.values[p])
    }
  }
  let mut max_spill_err = 0.0
  let expected_imp_len = if add_intercept { k - 1 } else { k }
  match lu_decompose(a_sar) {
    Ok(fac) =>
      match fac.inverse() {
        Ok(a_inv) => {
          let mut tr_ainv = 0.0
          let mut sum_ainv = 0.0
          for i = 0; i < n; i = i + 1 {
            tr_ainv = tr_ainv + a_inv.get(i, i)
            for j = 0; j < n; j = j + 1 {
              sum_ainv = sum_ainv + a_inv.get(i, j)
            }
          }
          let mean_d = tr_ainv / n.to_double()
          let mean_t = sum_ainv / n.to_double()
          let start_j = if add_intercept { 1 } else { 0 }
          for j = 0; j < sar.impacts.length(); j = j + 1 {
            let imp = sar.impacts[j]
            let bj = sar.beta[start_j + j]
            let ref_d = bj * mean_d
            let ref_t = bj * mean_t
            let ref_ind = ref_t - ref_d
            let d = (imp.direct + imp.indirect - imp.total).abs() +
              (imp.direct - ref_d).abs() +
              (imp.indirect - ref_ind).abs() +
              (imp.total - ref_t).abs()
            if d > max_spill_err {
              max_spill_err = d
            }
          }
        }
        Err(_) => max_spill_err = 1.0e9
      }
    Err(_) => max_spill_err = 1.0e9
  }
  checks.push(
    make_check(
      "sar_spillover_conservation",
      max_spill_err,
      1.0e-10,
      max_spill_err <= 1.0e-10 && sar.impacts.length() == expected_imp_len,
      "max spillover drift vs exact (I - rho W)^-1=" + max_spill_err.to_string(),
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
  // 7. SEM exact log-likelihood parity & exact analytical score dL/dlambda == 0
  let sem_ll_ref = sem_log_likelihood_at(
    y,
    x_cols,
    w,
    sem.lambda,
    add_intercept~,
  )
  let wx_audit : Array[Array[Double]] = []
  let mut wx_ok = true
  for j = 0; j < k; j = j + 1 {
    match w.lag(design[j]) {
      Ok(v) => wx_audit.push(v)
      Err(_) => wx_ok = false
    }
  }
  let sem_score_res : Result[Double, PysalError] = if wx_ok {
    sem_analytical_score(y, wy, design, wx_audit, w, sem.lambda)
  } else {
    Err(DimensionMismatch("failed to compute W X for SEM score audit"))
  }
  let (sem_ll_err, sem_grad) = match (sem_ll_ref, sem_score_res) {
    (Ok(l0), Ok(sc)) => ((sem.log_lik - l0).abs(), sc.abs())
    _ => (1.0e9, 1.0e9)
  }
  checks.push(
    make_check(
      "sem_ml_first_order_optimality",
      sem_grad,
      1.0e-6,
      sem_ll_err <= 1.0e-9 && sem_grad <= 1.0e-6,
      "ll_err=" +
      sem_ll_err.to_string() +
      ", |dL/dlambda|=" +
      sem_grad.to_string(),
    ),
  )
  finalize_certificate("spreg", checks)
}

///|
/// Independent verification certificate for Geographically Weighted Regression (`GwrResult`).
/// Recomputes every local weighted normal equation `X^T W_i (y - X beta_i) == 0`,
/// effective degrees of freedom `tr(S)` and `tr(S^T S)`, `RSS`, `R^2`, and Hurvich `AICc`
/// from scratch, failing closed if any local parameter or goodness-of-fit metric was tampered.
pub fn audit_gwr(
  y : Array[Double],
  x_cols : Array[Array[Double]],
  points : Array[Point2D],
  gwr : GwrResult,
  add_intercept~ : Bool = true,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let n = y.length()
  let (design, _) = match build_design_matrix(n, x_cols, [], add_intercept) {
    Ok(pair) => pair
    Err(err) => {
      checks.push(
        make_check("gwr_design_valid", 1.0, 0.0, false, err.message()),
      )
      return finalize_certificate("gwr", checks)
    }
  }
  let k = design.length()
  let dim_ok = n >= 4 &&
    points.length() == n &&
    gwr.n == n &&
    gwr.k == k &&
    gwr.local_betas.length() == n &&
    gwr.fitted.length() == n &&
    gwr.residuals.length() == n &&
    gwr.bandwidth > 0.0 &&
    !gwr.bandwidth.is_nan()
  checks.push(
    make_check(
      "gwr_dimension_parity",
      n.to_double(),
      4.0,
      dim_ok,
      "n=" + n.to_string() + ", k=" + k.to_string(),
    ),
  )
  if !dim_ok {
    return finalize_certificate("gwr", checks)
  }
  // Independently recompute local WLS orthogonality, fitted values, residuals, and hat matrix traces
  let mut max_orth = 0.0
  let mut max_fit_err = 0.0
  let mut tr_s_ref = 0.0
  let mut tr_sts_ref = 0.0
  let k_adapt = gwr.bandwidth.round().to_int()
  for i = 0; i < n; i = i + 1 {
    if gwr.local_betas[i].length() != k {
      checks.push(
        make_check(
          "gwr_local_beta_length",
          1.0,
          0.0,
          false,
          "local_betas[" + i.to_string() + "] length mismatch",
        ),
      )
      return finalize_certificate("gwr", checks)
    }
    let dists = Array::makei(n, fn(j) { euclid_dist(points[i], points[j]) })
    let bw_i = match gwr.mode {
      FixedDistance => gwr.bandwidth
      AdaptiveKnn => {
        if k_adapt < k + 1 || k_adapt > n {
          checks.push(
            make_check(
              "gwr_bandwidth_valid", 1.0, 0.0, false, "invalid adaptive k",
            ),
          )
          return finalize_certificate("gwr", checks)
        }
        let sorted = dists.copy()
        sorted.sort_by(fn(a, b) { a.compare(b) })
        let d_k = sorted[k_adapt - 1]
        match gwr.kernel {
          Gaussian => if d_k > 1.0e-12 { d_k } else { 1.0e-12 }
          Bisquare => if d_k > 1.0e-12 { d_k * 1.0000001 } else { 1.0e-12 }
        }
      }
    }
    let wi = Array::makei(n, fn(j) {
      eval_kernel_weight(dists[j], bw_i, gwr.kernel)
    })
    let bi = gwr.local_betas[i]
    // Verify fitted_i = x_i^T beta_i and residual_i = y_i - fitted_i
    let mut fit_i = 0.0
    for c = 0; c < k; c = c + 1 {
      fit_i = fit_i + design[c][i] * bi[c]
    }
    let fe = (gwr.fitted[i] - fit_i).abs() +
      (gwr.residuals[i] - (y[i] - fit_i)).abs()
    if fe > max_fit_err {
      max_fit_err = fe
    }
    // Verify weighted normal equation X^T W_i (y - X beta_i) == 0
    let xtwx = DenseMatrix::zeros(k, k)
    for a = 0; a < k; a = a + 1 {
      let mut grad_a = 0.0
      for j = 0; j < n; j = j + 1 {
        let wj = wi[j]
        if wj > 0.0 {
          let mut xj_bi = 0.0
          for c = 0; c < k; c = c + 1 {
            xj_bi = xj_bi + design[c][j] * bi[c]
          }
          grad_a = grad_a + design[a][j] * wj * (y[j] - xj_bi)
        }
      }
      if grad_a.abs() > max_orth {
        max_orth = grad_a.abs()
      }
      for b = a; b < k; b = b + 1 {
        let mut s = 0.0
        for j = 0; j < n; j = j + 1 {
          let wj = wi[j]
          if wj > 0.0 {
            s = s + design[a][j] * wj * design[b][j]
          }
        }
        xtwx.set(a, b, s)
        xtwx.set(b, a, s)
      }
    }
    let xi = Array::makei(k, fn(c) { design[c][i] })
    match lu_decompose(xtwx) {
      Ok(fac) =>
        match fac.solve_vec(xi) {
          Ok(xi_inv) => {
            let mut row_sq = 0.0
            for j = 0; j < n; j = j + 1 {
              let wj = wi[j]
              if wj > 0.0 {
                let mut d_xj = 0.0
                for c = 0; c < k; c = c + 1 {
                  d_xj = d_xj + xi_inv[c] * design[c][j]
                }
                let s_ij = d_xj * wj
                if j == i {
                  tr_s_ref = tr_s_ref + s_ij
                }
                row_sq = row_sq + s_ij * s_ij
              }
            }
            tr_sts_ref = tr_sts_ref + row_sq
          }
          Err(_) => tr_s_ref = @double.not_a_number
        }
      Err(_) => tr_s_ref = @double.not_a_number
    }
  }
  checks.push(
    make_check(
      "gwr_local_wls_orthogonality",
      max_orth + max_fit_err,
      1.0e-7,
      max_orth <= 1.0e-7 && max_fit_err <= 1.0e-10,
      "max ||X^T W_i e_i||=" +
      max_orth.to_string() +
      ", fit_err=" +
      max_fit_err.to_string(),
    ),
  )
  let nf = n.to_double()
  let rss_ref = dot(gwr.residuals, gwr.residuals)
  let sigma2_ref = rss_ref / nf
  let mean_y = vec_mean(y)
  let mut tss = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y[i] - mean_y
    tss = tss + d * d
  }
  let r2_ref = if tss > 1.0e-30 { 1.0 - rss_ref / tss } else { 0.0 }
  let aic_base = if sigma2_ref > 1.0e-300 {
    nf * @math.ln(sigma2_ref) + nf * @math.ln(2.0 * @math.PI)
  } else {
    -1.0e12
  }
  let aicc_den = nf - 2.0 - tr_s_ref
  let aicc_ref = if aicc_den > 1.0e-9 {
    aic_base + nf * (nf + tr_s_ref) / aicc_den
  } else {
    1.0e30
  }
  let trace_err = (gwr.tr_s - tr_s_ref).abs() + (gwr.tr_sts - tr_sts_ref).abs()
  checks.push(
    make_check(
      "gwr_hat_matrix_traces",
      trace_err,
      1.0e-10,
      trace_err <= 1.0e-10,
      "tr(S) & tr(S^T S) drift=" + trace_err.to_string(),
    ),
  )
  let gof_err = (gwr.rss - rss_ref).abs() +
    (gwr.r2 - r2_ref).abs() +
    (gwr.aicc - aicc_ref).abs()
  checks.push(
    make_check(
      "gwr_rss_r2_aicc_recomputation",
      gof_err,
      1.0e-9,
      gof_err <= 1.0e-9,
      "RSS/R2/AICc drift=" + gof_err.to_string(),
    ),
  )
  finalize_certificate("gwr", checks)
}
