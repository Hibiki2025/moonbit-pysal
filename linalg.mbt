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
/// Regularized incomplete beta function `I_x(alpha, beta)` via NIST DLMF 8.17.22
/// and modified Lentz (1976) / Thompson & Barnett (1986) continued fraction.
fn betainc(alpha : Double, beta : Double, x : Double) -> Double {
  if x <= 0.0 {
    return 0.0
  }
  if x >= 1.0 {
    return 1.0
  }
  let log_front = lgamma_approx(alpha + beta) -
    lgamma_approx(alpha) -
    lgamma_approx(beta) +
    alpha * @math.ln(x) +
    beta * @math.ln(1.0 - x)
  let front = @math.exp(log_front)
  let pivot = (alpha + 1.0) / (alpha + beta + 2.0)
  if x < pivot {
    front * beta_continued_fraction(alpha, beta, x) / alpha
  } else {
    1.0 - front * beta_continued_fraction(beta, alpha, 1.0 - x) / beta
  }
}

///|
/// Modified Lentz evaluation of Euler's continued fraction for `I_x(alpha, beta)`
/// (NIST DLMF 8.17.22): `1 / (1 + d_1 / (1 + d_2 / (1 + ...)))`.
fn beta_continued_fraction(alpha : Double, beta : Double, x : Double) -> Double {
  let tiny_floor = 1.0e-300
  let clamp_nz = fn(v : Double) -> Double {
    if v.abs() < tiny_floor {
      tiny_floor
    } else {
      v
    }
  }
  // Leading odd term d_1 = -((alpha + beta) / (alpha + 1)) * x
  let d1 = -(alpha + beta) * x / (alpha + 1.0)
  let mut inv_denom = 1.0 / clamp_nz(1.0 + d1)
  let mut ratio_num = 1.0
  let mut cf_val = inv_denom
  let mut step = 1
  while step <= 200 {
    let k = step.to_double()
    let two_k = 2.0 * k
    // Even numerator: d_{2k} = k * (beta - k) * x / ((alpha + 2k - 1) * (alpha + 2k))
    let num_even = k *
      (beta - k) *
      x /
      ((alpha + two_k - 1.0) * (alpha + two_k))
    inv_denom = 1.0 / clamp_nz(1.0 + num_even * inv_denom)
    ratio_num = clamp_nz(1.0 + num_even / ratio_num)
    cf_val = cf_val * inv_denom * ratio_num
    // Odd numerator: d_{2k+1} = -(alpha + k) * (alpha + beta + k) * x / ((alpha + 2k) * (alpha + 2k + 1))
    let num_odd = -(alpha + k) *
      (alpha + beta + k) *
      x /
      ((alpha + two_k) * (alpha + two_k + 1.0))
    inv_denom = 1.0 / clamp_nz(1.0 + num_odd * inv_denom)
    ratio_num = clamp_nz(1.0 + num_odd / ratio_num)
    let factor = inv_denom * ratio_num
    cf_val = cf_val * factor
    if (factor - 1.0).abs() < 1.0e-15 {
      break
    }
    step = step + 1
  }
  cf_val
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
/// Hessenberg reduction + Francis double-shift QR algorithm
/// (Martin, Peters & Wilkinson 1970 / EISPACK `hqr`, Public Domain; Golub & Van Loan 2013 §7.5).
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
/// 1D derivative-free minimization on `[left, right]` implementing Brent (1973) Ch. 5 (`localmin`)
/// / Netlib public-domain `fmin`: inverse parabolic interpolation with golden-section fallback.
/// Returns `(x_min, objective(x_min))`.
fn brent_minimize(
  left : Double,
  right : Double,
  rel_tol : Double,
  max_evals : Int32,
  objective : (Double) -> Double,
) -> (Double, Double) {
  let inv_phi_sq = 0.3819660112501051 // (3 - sqrt(5)) / 2
  let abs_eps = 1.0e-15
  let mut lo = if left < right { left } else { right }
  let mut hi = if left < right { right } else { left }
  let mut best_x = lo + inv_phi_sq * (hi - lo)
  let mut second_x = best_x
  let mut prev_x = best_x
  let mut best_f = objective(best_x)
  let mut second_f = best_f
  let mut prev_f = best_f
  let mut step_cur = 0.0
  let mut step_prev = 0.0
  for _eval = 0; _eval < max_evals; _eval = _eval + 1 {
    let mid = 0.5 * (lo + hi)
    let step_tol = rel_tol * best_x.abs() + abs_eps
    let stop_tol = 2.0 * step_tol
    if (best_x - mid).abs() <= stop_tol - 0.5 * (hi - lo) {
      return (best_x, best_f)
    }
    let mut take_golden = true
    if step_prev.abs() > step_tol {
      // Fit parabola through (prev_x, prev_f), (second_x, second_f), (best_x, best_f)
      let term_w = (best_x - second_x) * (best_f - prev_f)
      let term_v = (best_x - prev_x) * (best_f - second_f)
      let mut numer = (best_x - prev_x) * term_v - (best_x - second_x) * term_w
      let mut denom = 2.0 * (term_v - term_w)
      if denom > 0.0 {
        numer = -numer
      } else {
        denom = -denom
      }
      let prev_before = step_prev
      step_prev = step_cur
      let inside_bracket = numer > denom * (lo - best_x) &&
        numer < denom * (hi - best_x)
      let shrinking = numer.abs() < (0.5 * denom * prev_before).abs()
      if shrinking && inside_bracket {
        step_cur = numer / denom
        let trial_x = best_x + step_cur
        if trial_x - lo < stop_tol || hi - trial_x < stop_tol {
          step_cur = if best_x < mid { step_tol } else { -step_tol }
        }
        take_golden = false
      }
    }
    if take_golden {
      step_prev = if best_x < mid { hi - best_x } else { lo - best_x }
      step_cur = inv_phi_sq * step_prev
    }
    let cand_x = if step_cur.abs() >= step_tol {
      best_x + step_cur
    } else if step_cur > 0.0 {
      best_x + step_tol
    } else {
      best_x - step_tol
    }
    let cand_f = objective(cand_x)
    if cand_f <= best_f {
      if cand_x < best_x {
        hi = best_x
      } else {
        lo = best_x
      }
      prev_x = second_x
      prev_f = second_f
      second_x = best_x
      second_f = best_f
      best_x = cand_x
      best_f = cand_f
    } else {
      if cand_x < best_x {
        lo = cand_x
      } else {
        hi = cand_x
      }
      if cand_f <= second_f || second_x == best_x {
        prev_x = second_x
        prev_f = second_f
        second_x = cand_x
        second_f = cand_f
      } else if cand_f <= prev_f || prev_x == best_x || prev_x == second_x {
        prev_x = cand_x
        prev_f = cand_f
      }
    }
  }
  (best_x, best_f)
}

///|
/// 1D bracketed root finder implementing Brent (1973) Ch. 4 (`zero`) / Netlib public-domain `zeroin`.
/// Requires a valid sign change `residual(left) * residual(right) <= 0` and converges to `abs_tol`.
fn brent_root(
  left : Double,
  right : Double,
  abs_tol : Double,
  max_iter : Int32,
  residual : (Double) -> Double,
) -> Double? {
  let mut bracket_a = left
  let mut root_b = right
  let mut fa = residual(bracket_a)
  let mut fb = residual(root_b)
  if fa.is_nan() || fb.is_nan() || fa.is_inf() || fb.is_inf() {
    return None
  }
  if fa == 0.0 {
    return Some(bracket_a)
  }
  if fb == 0.0 {
    return Some(root_b)
  }
  if (fa > 0.0 && fb > 0.0) || (fa < 0.0 && fb < 0.0) {
    return None
  }
  let mut contra_c = bracket_a
  let mut fc = fa
  let mut step_d = root_b - bracket_a
  let mut step_e = step_d
  let mach_eps = 2.220446049250313e-16
  for _iter = 0; _iter < max_iter; _iter = _iter + 1 {
    if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
      contra_c = bracket_a
      fc = fa
      step_d = root_b - bracket_a
      step_e = step_d
    }
    if fc.abs() < fb.abs() {
      bracket_a = root_b
      root_b = contra_c
      contra_c = bracket_a
      fa = fb
      fb = fc
      fc = fa
    }
    let conv_tol = 2.0 * mach_eps * root_b.abs() + 0.5 * abs_tol
    let half_width = 0.5 * (contra_c - root_b)
    if half_width.abs() <= conv_tol || fb == 0.0 {
      return Some(root_b)
    }
    if step_e.abs() >= conv_tol && fa.abs() > fb.abs() {
      let secant_s = fb / fa
      let mut interp_p = 0.0
      let mut interp_q = 0.0
      if bracket_a == contra_c {
        // Linear secant interpolation
        interp_p = 2.0 * half_width * secant_s
        interp_q = 1.0 - secant_s
      } else {
        // Inverse quadratic interpolation
        let q_ac = fa / fc
        let r_bc = fb / fc
        interp_p = secant_s *
          (
            2.0 * half_width * q_ac * (q_ac - r_bc) -
            (root_b - bracket_a) * (r_bc - 1.0)
          )
        interp_q = (q_ac - 1.0) * (r_bc - 1.0) * (secant_s - 1.0)
      }
      if interp_p > 0.0 {
        interp_q = -interp_q
      } else {
        interp_p = -interp_p
      }
      let limit_mid = 3.0 * half_width * interp_q - (conv_tol * interp_q).abs()
      let limit_prev = (step_e * interp_q).abs()
      let accept_bound = if limit_mid < limit_prev {
        limit_mid
      } else {
        limit_prev
      }
      if 2.0 * interp_p < accept_bound {
        step_e = step_d
        step_d = interp_p / interp_q
      } else {
        step_d = half_width
        step_e = half_width
      }
    } else {
      step_d = half_width
      step_e = half_width
    }
    bracket_a = root_b
    fa = fb
    if step_d.abs() > conv_tol {
      root_b = root_b + step_d
    } else if half_width > 0.0 {
      root_b = root_b + conv_tol
    } else {
      root_b = root_b - conv_tol
    }
    fb = residual(root_b)
    if fb.is_nan() || fb.is_inf() {
      return None
    }
  }
  Some(root_b)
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
