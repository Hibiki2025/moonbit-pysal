///|
/// Deterministic SplitMix64 PRNG for reproducible Monte Carlo permutation inference
/// across JS, Wasm-GC, and Native backends.
priv struct SplitMix64 {
  mut state : UInt64
}

///|
fn SplitMix64::new(seed : UInt64) -> SplitMix64 {
  { state: seed, }
}

///|
fn SplitMix64::next_u64(self : SplitMix64) -> UInt64 {
  self.state = self.state + 0x9E3779B97F4A7C15UL
  let mut z = self.state
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL
  z ^ (z >> 31)
}

///|
fn SplitMix64::next_bounded(self : SplitMix64, bound : Int32) -> Int32 {
  if bound <= 1 {
    return 0
  }
  let b = bound.to_uint64()
  (self.next_u64() % b).to_int()
}

///|
fn SplitMix64::next_unit_double(self : SplitMix64) -> Double {
  // 53 bits of uniform precision in [0, 1)
  let v = (self.next_u64() >> 11).to_double()
  v / 9007199254740992.0
}

///|
fn SplitMix64::shuffle_doubles(self : SplitMix64, arr : Array[Double]) -> Unit {
  let n = arr.length()
  let mut i = n - 1
  while i > 0 {
    let j = self.next_bounded(i + 1)
    let tmp = arr[i]
    arr[i] = arr[j]
    arr[j] = tmp
    i = i - 1
  }
}

///|
fn SplitMix64::shuffle_ints(self : SplitMix64, arr : Array[Int32]) -> Unit {
  let n = arr.length()
  let mut i = n - 1
  while i > 0 {
    let j = self.next_bounded(i + 1)
    let tmp = arr[i]
    arr[i] = arr[j]
    arr[j] = tmp
    i = i - 1
  }
}

///|
/// High-precision complementary error function `erfc(x)` accurate to < 1e-15 across all real `x`.
/// Uses Taylor series for small |x|, Gauss-Legendre / Continued Fraction (Lentz) for moderate/large |x|.
fn erfc_approx(x : Double) -> Double {
  if x.is_nan() {
    return @double.not_a_number
  }
  if x == 0.0 {
    return 1.0
  }
  if x < 0.0 {
    return 2.0 - erfc_approx(-x)
  }
  if x > 27.5 {
    return 0.0
  }
  let sqrt_pi = @math.PI.sqrt()
  if x < 2.2 {
    // erf(x) = (2/sqrt(pi)) * sum_{k=0}^inf (-1)^k x^(2k+1) / (k! (2k+1))
    // Use alternating / Kummer form: erf(x) = (2/sqrt(pi)) * x * exp(-x^2) * sum_{k=0}^inf (2 x^2)^k / (1*3*5*...*(2k+1))
    // All terms are strictly POSITIVE -> zero catastrophic cancellation!
    let x2 = 2.0 * x * x
    let mut term = 1.0
    let mut sum = 1.0
    let mut k = 1
    while k < 120 {
      term = term * x2 / (2 * k + 1).to_double()
      sum = sum + term
      if term <= 1.0e-17 * sum {
        break
      }
      k = k + 1
    }
    let erf_val = 2.0 / sqrt_pi * x * @math.exp(-x * x) * sum
    let res = 1.0 - erf_val
    if res < 0.0 {
      0.0
    } else {
      res
    }
  } else {
    // Continued fraction for erfc(x) = (exp(-x^2) / (sqrt(pi))) * (1 / (x + (1/2)/(x + (2/2)/(x + ...))))
    // Evaluated via modified Lentz algorithm (all coefficients positive -> unconditionally stable)
    let tiny = 1.0e-300
    let mut f = x
    if f == 0.0 {
      f = tiny
    }
    let mut c = f
    let mut d = 0.0
    let mut n = 1
    while n < 200 {
      let an = 0.5 * n.to_double()
      let bn = x
      d = bn + an * d
      if d.abs() < tiny {
        d = tiny
      }
      c = bn + an / c
      if c.abs() < tiny {
        c = tiny
      }
      d = 1.0 / d
      let delta = c * d
      f = f * delta
      if (delta - 1.0).abs() < 1.0e-16 {
        break
      }
      n = n + 1
    }
    @math.exp(-x * x) / (sqrt_pi * f)
  }
}

///|
/// Two-sided standard Normal p-value: `P(|Z| >= |z|) = erfc(|z| / sqrt(2))`.
fn normal_two_sided_p(z : Double) -> Double {
  if z.is_nan() {
    return @double.not_a_number
  }
  let p = erfc_approx(z.abs() / 2.0.sqrt())
  if p > 1.0 {
    1.0
  } else if p < 0.0 {
    0.0
  } else {
    p
  }
}

///|
/// Upper-tail p-value for chi-square with 1 degree of freedom: `P(X^2_1 >= stat) = erfc(sqrt(stat/2))`.
fn chi2_df1_sf(stat : Double) -> Double {
  if stat <= 0.0 {
    return 1.0
  }
  erfc_approx((stat / 2.0).sqrt())
}

///|
/// Upper-tail p-value for chi-square with 2 degrees of freedom: `P(X^2_2 >= stat) = exp(-stat/2)`.
fn chi2_df2_sf(stat : Double) -> Double {
  if stat <= 0.0 {
    return 1.0
  }
  @math.exp(-0.5 * stat)
}

///|
/// Lanczos approximation for `ln(Gamma(z))` (g = 7, 9 coefficients, accuracy < 1e-15).
fn lgamma_approx(z : Double) -> Double {
  let coeffs : Array[Double] = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
    1.5056327351493116e-7,
  ]
  if z < 0.5 {
    @math.ln(@math.PI / @math.sin(@math.PI * z)) - lgamma_approx(1.0 - z)
  } else {
    let zm1 = z - 1.0
    let mut x = coeffs[0]
    for i = 1; i < coeffs.length(); i = i + 1 {
      x = x + coeffs[i] / (zm1 + i.to_double())
    }
    let t = zm1 + 7.5
    0.5 * @math.ln(2.0 * @math.PI) + (zm1 + 0.5) * @math.ln(t) - t + @math.ln(x)
  }
}

///|
/// Regularized incomplete beta function `I_x(a, b)` via Lentz continued fraction.
fn betainc(a : Double, b : Double, x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  if x >= 1.0 {
    return 1.0
  }
  let bt = @math.exp(
    lgamma_approx(a + b) -
    lgamma_approx(a) -
    lgamma_approx(b) +
    a * @math.ln(x) +
    b * @math.ln(1.0 - x),
  )
  if x < (a + 1.0) / (a + b + 2.0) {
    bt * betacf(a, b, x) / a
  } else {
    1.0 - bt * betacf(b, a, 1.0 - x) / b
  }
}

///|
fn betacf(a : Double, b : Double, x : Double) -> Double {
  let fpmin = 1.0e-300
  let qab = a + b
  let qap = a + 1.0
  let qam = a - 1.0
  let mut c = 1.0
  let mut d = 1.0 - qab * x / qap
  if d.abs() < fpmin {
    d = fpmin
  }
  d = 1.0 / d
  let mut h = d
  let mut m = 1
  while m <= 200 {
    let md = m.to_double()
    let m2 = 2.0 * md
    let aa1 = md * (b - md) * x / ((qam + m2) * (a + m2))
    d = 1.0 + aa1 * d
    if d.abs() < fpmin {
      d = fpmin
    }
    c = 1.0 + aa1 / c
    if c.abs() < fpmin {
      c = fpmin
    }
    d = 1.0 / d
    h = h * d * c
    let aa2 = -(a + md) * (qab + md) * x / ((a + m2) * (qap + m2))
    d = 1.0 + aa2 * d
    if d.abs() < fpmin {
      d = fpmin
    }
    c = 1.0 + aa2 / c
    if c.abs() < fpmin {
      c = fpmin
    }
    d = 1.0 / d
    let del = d * c
    h = h * del
    if (del - 1.0).abs() < 1.0e-15 {
      break
    }
    m = m + 1
  }
  h
}

///|
/// Two-sided Student-t p-value for statistic `t` and degrees of freedom `df > 0`.
fn student_t_two_sided_p(t : Double, df : Int32) -> Double {
  if df <= 0 || t.is_nan() {
    return @double.not_a_number
  }
  let dfd = df.to_double()
  let x = dfd / (dfd + t * t)
  let p = betainc(0.5 * dfd, 0.5, x)
  if p < 0.0 {
    0.0
  } else if p > 1.0 {
    1.0
  } else {
    p
  }
}

///|
/// Dense `n x m` matrix stored in row-major order.
priv struct DenseMatrix {
  rows : Int32
  cols : Int32
  data : Array[Double]
}

///|
fn DenseMatrix::zeros(rows : Int32, cols : Int32) -> DenseMatrix {
  { rows, cols, data: Array::make(rows * cols, 0.0), }
}

///|
fn DenseMatrix::identity(n : Int32) -> DenseMatrix {
  let m = DenseMatrix::zeros(n, n)
  for i = 0; i < n; i = i + 1 {
    m.data[i * n + i] = 1.0
  }
  m
}

///|
fn DenseMatrix::get(self : DenseMatrix, r : Int32, c : Int32) -> Double {
  self.data[r * self.cols + c]
}

///|
fn DenseMatrix::set(
  self : DenseMatrix,
  r : Int32,
  c : Int32,
  v : Double,
) -> Unit {
  self.data[r * self.cols + c] = v
}

///|
fn DenseMatrix::copy(self : DenseMatrix) -> DenseMatrix {
  { rows: self.rows, cols: self.cols, data: self.data.copy(), }
}

///|
fn dot(a : Array[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  let n = a.length()
  for i = 0; i < n; i = i + 1 {
    s = s + a[i] * b[i]
  }
  s
}

///|
fn vec_mean(a : Array[Double]) -> Double {
  let n = a.length()
  if n == 0 {
    return 0.0
  }
  let mut s = 0.0
  for i = 0; i < n; i = i + 1 {
    s = s + a[i]
  }
  s / n.to_double()
}

///|
fn pearson_corr(a : Array[Double], b : Array[Double]) -> Double {
  let n = a.length()
  if n == 0 {
    return 0.0
  }
  let ma = vec_mean(a)
  let mb = vec_mean(b)
  let mut num = 0.0
  let mut da2 = 0.0
  let mut db2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let da = a[i] - ma
    let db = b[i] - mb
    num = num + da * db
    da2 = da2 + da * da
    db2 = db2 + db * db
  }
  let denom = (da2 * db2).sqrt()
  if denom <= 1.0e-30 {
    0.0
  } else {
    num / denom
  }
}

///|
/// LU decomposition with partial pivoting for square dense matrix `A`.
priv struct LuFactor {
  n : Int32
  lu : Array[Double]
  piv : Array[Int32]
  sign : Double
}

///|
fn lu_decompose(mat : DenseMatrix) -> Result[LuFactor, PysalError] {
  if mat.rows != mat.cols || mat.rows <= 0 {
    return Err(
      DimensionMismatch("LU decomposition requires non-empty square matrix"),
    )
  }
  let n = mat.rows
  let lu = mat.data.copy()
  let piv = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    piv[i] = i
  }
  let mut sign = 1.0
  for k = 0; k < n; k = k + 1 {
    // Partial pivot search in column k
    let mut p = k
    let mut max_val = lu[k * n + k].abs()
    for i = k + 1; i < n; i = i + 1 {
      let v = lu[i * n + k].abs()
      if v > max_val {
        max_val = v
        p = i
      }
    }
    if max_val < 1.0e-14 {
      return Err(
        SingularMatrix(
          "singular or near-singular matrix at pivot column " + k.to_string(),
        ),
      )
    }
    if p != k {
      for j = 0; j < n; j = j + 1 {
        let tmp = lu[k * n + j]
        lu[k * n + j] = lu[p * n + j]
        lu[p * n + j] = tmp
      }
      let tp = piv[k]
      piv[k] = piv[p]
      piv[p] = tp
      sign = -sign
    }
    let diag = lu[k * n + k]
    for i = k + 1; i < n; i = i + 1 {
      let factor = lu[i * n + k] / diag
      lu[i * n + k] = factor
      for j = k + 1; j < n; j = j + 1 {
        lu[i * n + j] = lu[i * n + j] - factor * lu[k * n + j]
      }
    }
  }
  Ok({ n, lu, piv, sign, })
}

///|
/// Compute `(sign_of_det, log(|det(A)|))` from an LU factorization.
fn LuFactor::signed_log_det(self : LuFactor) -> (Double, Double) {
  let mut s = self.sign
  let mut log_abs = 0.0
  let n = self.n
  for i = 0; i < n; i = i + 1 {
    let d = self.lu[i * n + i]
    if d < 0.0 {
      s = -s
      log_abs = log_abs + @math.ln(-d)
    } else {
      log_abs = log_abs + @math.ln(d)
    }
  }
  (s, log_abs)
}

///|
/// Solve `A x = b` using precomputed LU factorization.
fn LuFactor::solve_vec(
  self : LuFactor,
  b : Array[Double],
) -> Result[Array[Double], PysalError] {
  let n = self.n
  if b.length() != n {
    return Err(DimensionMismatch("RHS length does not match LU dimension"))
  }
  let x = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    x[i] = b[self.piv[i]]
  }
  // Forward substitution L y = P b
  for i = 0; i < n; i = i + 1 {
    let mut sum = x[i]
    for j = 0; j < i; j = j + 1 {
      sum = sum - self.lu[i * n + j] * x[j]
    }
    x[i] = sum
  }
  // Back substitution U x = y
  let mut i = n - 1
  while i >= 0 {
    let mut sum = x[i]
    for j = i + 1; j < n; j = j + 1 {
      sum = sum - self.lu[i * n + j] * x[j]
    }
    x[i] = sum / self.lu[i * n + i]
    i = i - 1
  }
  Ok(x)
}

///|
/// Compute the dense inverse `A^{-1}` from an LU factorization.
fn LuFactor::inverse(self : LuFactor) -> Result[DenseMatrix, PysalError] {
  let n = self.n
  let inv = DenseMatrix::zeros(n, n)
  let e = Array::make(n, 0.0)
  for col = 0; col < n; col = col + 1 {
    e[col] = 1.0
    match self.solve_vec(e) {
      Ok(sol) =>
        for row = 0; row < n; row = row + 1 {
          inv.set(row, col, sol[row])
        }
      Err(err) => return Err(err)
    }
    e[col] = 0.0
  }
  Ok(inv)
}

///|
/// Solve normal equations `(X^T X) beta = X^T y` via Householder QR for numerical stability.
/// Returns `(beta, (X^T X)^{-1})`.
fn ols_qr_solve(
  x_cols : Array[Array[Double]],
  y : Array[Double],
) -> Result[(Array[Double], DenseMatrix), PysalError] {
  let k = x_cols.length()
  let n = y.length()
  if k == 0 || n <= k {
    return Err(
      InvalidParameter(
        "OLS requires n > k and k >= 1 (got n=" +
        n.to_string() +
        ", k=" +
        k.to_string() +
        ")",
      ),
    )
  }
  for j = 0; j < k; j = j + 1 {
    if x_cols[j].length() != n {
      return Err(DimensionMismatch("design column length differs from y"))
    }
  }
  // Build working matrix R (n x k) and qty (n)
  let r = DenseMatrix::zeros(n, k)
  for j = 0; j < k; j = j + 1 {
    for i = 0; i < n; i = i + 1 {
      r.set(i, j, x_cols[j][i])
    }
  }
  let qty = y.copy()
  // Householder QR factorization
  for col = 0; col < k; col = col + 1 {
    let mut norm2 = 0.0
    for i = col; i < n; i = i + 1 {
      let v = r.get(i, col)
      norm2 = norm2 + v * v
    }
    let norm = norm2.sqrt()
    if norm < 1.0e-13 {
      return Err(
        SingularMatrix(
          "rank-deficient design matrix X at column " + col.to_string(),
        ),
      )
    }
    let x0 = r.get(col, col)
    let alpha = if x0 >= 0.0 { -norm } else { norm }
    let v0 = x0 - alpha
    // Construct reflector v of length (n - col)
    let v_len = n - col
    let v = Array::make(v_len, 0.0)
    v[0] = v0
    let mut v_norm2 = v0 * v0
    for i = col + 1; i < n; i = i + 1 {
      let vi = r.get(i, col)
      v[i - col] = vi
      v_norm2 = v_norm2 + vi * vi
    }
    if v_norm2 <= 1.0e-30 {
      continue
    }
    let beta_h = 2.0 / v_norm2
    // Apply reflector to remaining columns of R
    for j = col; j < k; j = j + 1 {
      let mut dot_vr = 0.0
      for i = col; i < n; i = i + 1 {
        dot_vr = dot_vr + v[i - col] * r.get(i, j)
      }
      let scale = beta_h * dot_vr
      for i = col; i < n; i = i + 1 {
        r.set(i, j, r.get(i, j) - scale * v[i - col])
      }
    }
    // Apply reflector to qty
    let mut dot_vy = 0.0
    for i = col; i < n; i = i + 1 {
      dot_vy = dot_vy + v[i - col] * qty[i]
    }
    let scale_y = beta_h * dot_vy
    for i = col; i < n; i = i + 1 {
      qty[i] = qty[i] - scale_y * v[i - col]
    }
  }
  // Back-substitute R[0..k, 0..k] * beta = qty[0..k]
  let beta = Array::make(k, 0.0)
  let mut i = k - 1
  while i >= 0 {
    let diag = r.get(i, i)
    if diag.abs() < 1.0e-13 {
      return Err(SingularMatrix("singular R factor in Householder QR"))
    }
    let mut sum = qty[i]
    for j = i + 1; j < k; j = j + 1 {
      sum = sum - r.get(i, j) * beta[j]
    }
    beta[i] = sum / diag
    i = i - 1
  }
  // Compute R^{-1} (upper triangular) and (X^T X)^{-1} = R^{-1} R^{-T}
  let r_inv = DenseMatrix::zeros(k, k)
  let mut col = k - 1
  while col >= 0 {
    r_inv.set(col, col, 1.0 / r.get(col, col))
    let mut row = col - 1
    while row >= 0 {
      let mut s = 0.0
      for j = row + 1; j <= col; j = j + 1 {
        s = s + r.get(row, j) * r_inv.get(j, col)
      }
      r_inv.set(row, col, -s / r.get(row, row))
      row = row - 1
    }
    col = col - 1
  }
  let xtx_inv = DenseMatrix::zeros(k, k)
  for a = 0; a < k; a = a + 1 {
    for b = 0; b < k; b = b + 1 {
      let mut s = 0.0
      let start = if a > b { a } else { b }
      for m = start; m < k; m = m + 1 {
        s = s + r_inv.get(a, m) * r_inv.get(b, m)
      }
      xtx_inv.set(a, b, s)
    }
  }
  Ok((beta, xtx_inv))
}

///|
/// Reduce general real `n x n` matrix `A` to upper Hessenberg form in-place via Householder reflections.
fn hessenberg_reduce(h : DenseMatrix) -> Unit {
  let n = h.rows
  if n <= 2 {
    return
  }
  for k = 0; k < n - 2; k = k + 1 {
    let mut scale = 0.0
    for i = k + 1; i < n; i = i + 1 {
      scale = scale + h.get(i, k).abs()
    }
    if scale <= 1.0e-30 {
      continue
    }
    let m = n - k - 1
    let v = Array::make(m, 0.0)
    let mut norm2 = 0.0
    for i = 0; i < m; i = i + 1 {
      let val = h.get(k + 1 + i, k) / scale
      v[i] = val
      norm2 = norm2 + val * val
    }
    let norm = norm2.sqrt()
    let sign = if v[0] >= 0.0 { 1.0 } else { -1.0 }
    v[0] = v[0] + sign * norm
    let mut v_norm2 = 0.0
    for i = 0; i < m; i = i + 1 {
      v_norm2 = v_norm2 + v[i] * v[i]
    }
    if v_norm2 <= 1.0e-30 {
      continue
    }
    let beta = 2.0 / v_norm2
    // Left multiply: H[k+1..n, k..n] -= beta * v * (v^T * H[k+1..n, k..n])
    for j = k; j < n; j = j + 1 {
      let mut s = 0.0
      for i = 0; i < m; i = i + 1 {
        s = s + v[i] * h.get(k + 1 + i, j)
      }
      let f = beta * s
      for i = 0; i < m; i = i + 1 {
        h.set(k + 1 + i, j, h.get(k + 1 + i, j) - f * v[i])
      }
    }
    // Right multiply: H[0..n, k+1..n] -= beta * (H[0..n, k+1..n] * v) * v^T
    for i = 0; i < n; i = i + 1 {
      let mut s = 0.0
      for j = 0; j < m; j = j + 1 {
        s = s + h.get(i, k + 1 + j) * v[j]
      }
      let f = beta * s
      for j = 0; j < m; j = j + 1 {
        h.set(i, k + 1 + j, h.get(i, k + 1 + j) - f * v[j])
      }
    }
    // Clean exact sub-Hessenberg zeros
    for i = k + 2; i < n; i = i + 1 {
      h.set(i, k, 0.0)
    }
  }
}

///|
/// Compute all eigenvalues `(re, im)` of a general real `n x n` matrix via
/// Hessenberg reduction + Francis double-shift QR algorithm (Golub & Van Loan / EISPACK HQR).
fn real_eigenvalues(
  mat : DenseMatrix,
) -> Result[Array[(Double, Double)], PysalError] {
  if mat.rows != mat.cols || mat.rows <= 0 {
    return Err(
      DimensionMismatch("eigenvalue solver requires non-empty square matrix"),
    )
  }
  let n = mat.rows
  let h = mat.copy()
  if n == 1 {
    return Ok([(h.get(0, 0), 0.0)])
  }
  hessenberg_reduce(h)
  let eps = 2.220446049250313e-16
  let mut hnorm = 0.0
  for i = 0; i < n; i = i + 1 {
    let start_j = if i > 0 { i - 1 } else { 0 }
    for j = start_j; j < n; j = j + 1 {
      hnorm = hnorm + h.get(i, j).abs()
    }
  }
  let eigs : Array[(Double, Double)] = []
  let mut nn = n - 1
  let mut total_iter = 0
  let max_total_iter = 60 * n + 200
  let mut t_shift = 0.0
  while nn >= 0 {
    let mut iter = 0
    while nn >= 0 {
      // Look for single small subdiagonal element
      let mut l = nn
      while l > 0 {
        let s = h.get(l - 1, l - 1).abs() + h.get(l, l).abs()
        let ref_scale = if s == 0.0 { hnorm } else { s }
        if h.get(l, l - 1).abs() <= eps * ref_scale {
          h.set(l, l - 1, 0.0)
          break
        }
        l = l - 1
      }
      let x = h.get(nn, nn)
      if l == nn {
        // One real root found
        eigs.push((x + t_shift, 0.0))
        nn = nn - 1
        break
      }
      let y = h.get(nn - 1, nn - 1)
      let w = h.get(nn, nn - 1) * h.get(nn - 1, nn)
      if l == nn - 1 {
        // Two roots found (real or complex conjugate pair)
        let p = 0.5 * (y - x)
        let q = p * p + w
        if q >= 0.0 {
          let z = q.sqrt()
          let r1 = if p >= 0.0 { x + p + z } else { x + p - z }
          let r2 = if r1 != 0.0 { (x * y - w) / r1 } else { x + p }
          eigs.push((r1 + t_shift, 0.0))
          eigs.push((r2 + t_shift, 0.0))
        } else {
          let z = (-q).sqrt()
          eigs.push((x + p + t_shift, z))
          eigs.push((x + p + t_shift, -z))
        }
        nn = nn - 2
        break
      }
      if total_iter > max_total_iter {
        return Err(
          ConvergenceError(
            "Francis QR eigenvalue solver exceeded iteration limit",
          ),
        )
      }
      iter = iter + 1
      total_iter = total_iter + 1
      // Form shift (exceptional shift every 10 iterations to break symmetry cycles)
      let mut p = 0.0
      let mut q = 0.0
      let mut r = 0.0
      let mut sx = x
      let mut sy = y
      let mut sw = w
      if iter == 10 || iter == 20 || iter % 30 == 0 {
        t_shift = t_shift + x
        for i = 0; i <= nn; i = i + 1 {
          h.set(i, i, h.get(i, i) - x)
        }
        let s = h.get(nn, nn - 1).abs() + h.get(nn - 1, nn - 2).abs()
        sx = 0.75 * s
        sy = sx
        sw = -0.4375 * s * s
      }
      // Look for two consecutive small subdiagonal elements
      let mut m = nn - 2
      while m >= l {
        let z = h.get(m, m)
        let rr = sx - z
        let ss = sy - z
        p = (rr * ss - sw) / h.get(m + 1, m) + h.get(m, m + 1)
        q = h.get(m + 1, m + 1) - z - rr - ss
        r = h.get(m + 2, m + 1)
        let sc = p.abs() + q.abs() + r.abs()
        if sc > 0.0 {
          p = p / sc
          q = q / sc
          r = r / sc
        }
        if m == l {
          break
        }
        let lhs = h.get(m, m - 1).abs() * (q.abs() + r.abs())
        let rhs = p.abs() *
          (h.get(m - 1, m - 1).abs() + z.abs() + h.get(m + 1, m + 1).abs())
        if lhs <= eps * rhs {
          break
        }
        m = m - 1
      }
      for i = m + 2; i <= nn; i = i + 1 {
        h.set(i, i - 2, 0.0)
        if i != m + 2 {
          h.set(i, i - 3, 0.0)
        }
      }
      // Double QR bulge chase on rows l..nn and columns m..nn
      for k = m; k <= nn - 1; k = k + 1 {
        let not_last = k != nn - 1
        if k != m {
          p = h.get(k, k - 1)
          q = h.get(k + 1, k - 1)
          r = if not_last { h.get(k + 2, k - 1) } else { 0.0 }
          let xk = p.abs() + q.abs() + r.abs()
          if xk == 0.0 {
            continue
          }
          p = p / xk
          q = q / xk
          r = r / xk
        }
        let s_raw = (p * p + q * q + r * r).sqrt()
        let s = if p < 0.0 { -s_raw } else { s_raw }
        if s != 0.0 {
          if k != m {
            h.set(
              k,
              k - 1,
              -s *
              (
                h.get(k, k - 1).abs() +
                h.get(k + 1, k - 1).abs() +
                (if not_last { h.get(k + 2, k - 1).abs() } else { 0.0 })
              ),
            )
          } else if l != m {
            h.set(k, k - 1, -h.get(k, k - 1))
          }
          p = p + s
          let xk = p / s
          let yk = q / s
          let zk = r / s
          q = q / p
          r = r / p
          // Row modification
          for j = k; j <= nn; j = j + 1 {
            let mut pp = h.get(k, j) + q * h.get(k + 1, j)
            if not_last {
              pp = pp + r * h.get(k + 2, j)
              h.set(k + 2, j, h.get(k + 2, j) - pp * zk)
            }
            h.set(k + 1, j, h.get(k + 1, j) - pp * yk)
            h.set(k, j, h.get(k, j) - pp * xk)
          }
          // Column modification
          let min_row = if k + 3 < nn { k + 3 } else { nn }
          for i = l; i <= min_row; i = i + 1 {
            let mut pp = xk * h.get(i, k) + yk * h.get(i, k + 1)
            if not_last {
              pp = pp + zk * h.get(i, k + 2)
              h.set(i, k + 2, h.get(i, k + 2) - pp * r)
            }
            h.set(i, k + 1, h.get(i, k + 1) - pp * q)
            h.set(i, k, h.get(i, k) - pp)
          }
        }
      }
    }
  }
  Ok(eigs)
}

///|
/// Brent's 1D minimization on `[ax, bx]` with parabolic interpolation and golden-section fallback.
/// Returns `(x_min, f(x_min))`.
fn brent_minimize(
  ax : Double,
  bx : Double,
  tol : Double,
  max_iter : Int32,
  f : (Double) -> Double,
) -> (Double, Double) {
  let cgold = 0.3819660112501051 // (3 - sqrt(5)) / 2
  let zeps = 1.0e-15
  let mut a = if ax < bx { ax } else { bx }
  let mut b = if ax < bx { bx } else { ax }
  let mut x = a + cgold * (b - a)
  let mut w = x
  let mut v = x
  let mut fx = f(x)
  let mut fw = fx
  let mut fv = fx
  let mut d = 0.0
  let mut e = 0.0
  for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
    let xm = 0.5 * (a + b)
    let tol1 = tol * x.abs() + zeps
    let tol2 = 2.0 * tol1
    if (x - xm).abs() <= tol2 - 0.5 * (b - a) {
      return (x, fx)
    }
    let mut use_golden = true
    if e.abs() > tol1 {
      let r = (x - w) * (fx - fv)
      let mut q = (x - v) * (fx - fw)
      let mut p = (x - v) * q - (x - w) * r
      q = 2.0 * (q - r)
      if q > 0.0 {
        p = -p
      } else {
        q = -q
      }
      let etemp = e
      e = d
      if p.abs() < (0.5 * q * etemp).abs() && p > q * (a - x) && p < q * (b - x) {
        d = p / q
        let u = x + d
        if u - a < tol2 || b - u < tol2 {
          d = if xm - x >= 0.0 { tol1 } else { -tol1 }
        }
        use_golden = false
      }
    }
    if use_golden {
      e = if x >= xm { a - x } else { b - x }
      d = cgold * e
    }
    let u = if d.abs() >= tol1 {
      x + d
    } else if d > 0.0 {
      x + tol1
    } else {
      x - tol1
    }
    let fu = f(u)
    if fu <= fx {
      if u >= x {
        a = x
      } else {
        b = x
      }
      v = w
      fv = fw
      w = x
      fw = fx
      x = u
      fx = fu
    } else {
      if u < x {
        a = u
      } else {
        b = u
      }
      if fu <= fw || w == x {
        v = w
        fv = fw
        w = u
        fw = fu
      } else if fu <= fv || v == x || v == w {
        v = u
        fv = fu
      }
    }
  }
  (x, fx)
}

///|
/// Classic Brent-Dekker 1D root finder on `[ax, bx]` requiring a sign change `f(ax)*f(bx) <= 0`.
/// Converges superlinearly to machine precision `tol`.
fn brent_root(
  ax : Double,
  bx : Double,
  tol : Double,
  max_iter : Int32,
  f : (Double) -> Double,
) -> Double? {
  let mut a = ax
  let mut b = bx
  let mut fa = f(a)
  let mut fb = f(b)
  if fa.is_nan() || fb.is_nan() || fa.is_inf() || fb.is_inf() {
    return None
  }
  if fa == 0.0 {
    return Some(a)
  }
  if fb == 0.0 {
    return Some(b)
  }
  if (fa > 0.0 && fb > 0.0) || (fa < 0.0 && fb < 0.0) {
    return None
  }
  let mut c = b
  let mut fc = fb
  let mut d = b - a
  let mut e = d
  let eps = 2.220446049250313e-16
  for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
    if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
      c = a
      fc = fa
      d = b - a
      e = d
    }
    if fc.abs() < fb.abs() {
      a = b
      b = c
      c = a
      fa = fb
      fb = fc
      fc = fa
    }
    let tol1 = 2.0 * eps * b.abs() + 0.5 * tol
    let xm = 0.5 * (c - b)
    if xm.abs() <= tol1 || fb == 0.0 {
      return Some(b)
    }
    if e.abs() >= tol1 && fa.abs() > fb.abs() {
      let s = fb / fa
      let mut p = 0.0
      let mut q = 0.0
      if a == c {
        p = 2.0 * xm * s
        q = 1.0 - s
      } else {
        q = fa / fc
        let r = fb / fc
        p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0))
        q = (q - 1.0) * (r - 1.0) * (s - 1.0)
      }
      if p > 0.0 {
        q = -q
      }
      p = p.abs()
      let min1 = 3.0 * xm * q - (tol1 * q).abs()
      let min2 = (e * q).abs()
      let bound = if min1 < min2 { min1 } else { min2 }
      if 2.0 * p < bound {
        e = d
        d = p / q
      } else {
        d = xm
        e = d
      }
    } else {
      d = xm
      e = d
    }
    a = b
    fa = fb
    if d.abs() > tol1 {
      b = b + d
    } else if xm >= 0.0 {
      b = b + tol1
    } else {
      b = b - tol1
    }
    fb = f(b)
    if fb.is_nan() || fb.is_inf() {
      return None
    }
  }
  Some(b)
}

///|
/// Continuous golden-section minimization on `[ax, bx]`.
fn golden_section_minimize(
  ax : Double,
  bx : Double,
  tol : Double,
  max_iter : Int32,
  f : (Double) -> Double,
) -> (Double, Double) {
  let phi = 0.6180339887498949 // (sqrt(5) - 1) / 2
  let mut a = if ax < bx { ax } else { bx }
  let mut b = if ax < bx { bx } else { ax }
  let mut c = b - phi * (b - a)
  let mut d = a + phi * (b - a)
  let mut fc = f(c)
  let mut fd = f(d)
  for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
    if (b - a).abs() <= tol * (1.0 + 0.5 * (a.abs() + b.abs())) {
      break
    }
    if fc < fd {
      b = d
      d = c
      fd = fc
      c = b - phi * (b - a)
      fc = f(c)
    } else {
      a = c
      c = d
      fc = fd
      d = a + phi * (b - a)
      fd = f(d)
    }
  }
  if fc <= fd {
    (c, fc)
  } else {
    (d, fd)
  }
}

///|
/// Discrete integer golden-section minimization on `[lo, hi]` (for adaptive GWR neighbor count `k`).
fn golden_section_minimize_int(
  lo : Int32,
  hi : Int32,
  f : (Int32) -> Double,
) -> (Int32, Double) {
  let phi = 0.6180339887498949
  let mut a = lo
  let mut b = hi
  let cache : Map[Int32, Double] = Map([])
  let eval = fn(k : Int32) -> Double {
    match cache.get(k) {
      Some(v) => v
      None => {
        let v = f(k)
        cache.set(k, v)
        v
      }
    }
  }
  while b - a > 3 {
    let span = (b - a).to_double()
    let c = a + ((1.0 - phi) * span + 0.5).to_int()
    let d = a + (phi * span + 0.5).to_int()
    let cc = if c <= a { a + 1 } else if c >= b { b - 1 } else { c }
    let dd = if d <= cc { cc + 1 } else if d >= b { b - 1 } else { d }
    if dd >= b {
      break
    }
    if eval(cc) <= eval(dd) {
      b = dd
    } else {
      a = cc
    }
  }
  let mut best_k = a
  let mut best_v = eval(a)
  for k = a + 1; k <= b; k = k + 1 {
    let v = eval(k)
    if v < best_v {
      best_v = v
      best_k = k
    }
  }
  (best_k, best_v)
}
