///|
/// Sparse CSR spatial weights matrix (`w_ii = 0`, column indices sorted ascending per row).
/// Declared abstract (private fields) to preserve CSR structural invariants cleanly under MoonBit 1.0.
#derive(@debug.Debug)
struct SpatialWeights {
  n : Int32
  row_ptr : Array[Int32]
  col_idx : Array[Int32]
  values : Array[Double]
  transform : WeightTransform
}

///|
/// Number of spatial units `n`.
pub fn SpatialWeights::n(self : SpatialWeights) -> Int32 {
  self.n
}

///|
/// Number of stored non-zero entries.
pub fn SpatialWeights::nnz(self : SpatialWeights) -> Int32 {
  self.values.length()
}

///|
/// Current standardization transform (`B`, `R`, `V`, or `S`).
pub fn SpatialWeights::get_transform(self : SpatialWeights) -> WeightTransform {
  self.transform
}

///|
/// Neighbor indices for spatial unit `i` (sorted ascending).
pub fn SpatialWeights::row_neighbors(
  self : SpatialWeights,
  i : Int32,
) -> Array[Int32] {
  if i < 0 || i >= self.n {
    return []
  }
  let start = self.row_ptr[i]
  let end = self.row_ptr[i + 1]
  let out : Array[Int32] = []
  for p = start; p < end; p = p + 1 {
    out.push(self.col_idx[p])
  }
  out
}

///|
/// Neighbor weights for spatial unit `i` (aligned with `row_neighbors(i)`).
pub fn SpatialWeights::row_weights(
  self : SpatialWeights,
  i : Int32,
) -> Array[Double] {
  if i < 0 || i >= self.n {
    return []
  }
  let start = self.row_ptr[i]
  let end = self.row_ptr[i + 1]
  let out : Array[Double] = []
  for p = start; p < end; p = p + 1 {
    out.push(self.values[p])
  }
  out
}

///|
/// Sum of weights in row `i`.
pub fn SpatialWeights::row_sum(self : SpatialWeights, i : Int32) -> Double {
  if i < 0 || i >= self.n {
    return 0.0
  }
  let start = self.row_ptr[i]
  let end = self.row_ptr[i + 1]
  let mut s = 0.0
  for p = start; p < end; p = p + 1 {
    s = s + self.values[p]
  }
  s
}

///|
/// Look up `w_{i,j}` via binary search on the sorted CSR row.
pub fn SpatialWeights::weight_at(
  self : SpatialWeights,
  i : Int32,
  j : Int32,
) -> Double {
  if i < 0 || i >= self.n || j < 0 || j >= self.n {
    return 0.0
  }
  let mut lo = self.row_ptr[i]
  let mut hi = self.row_ptr[i + 1] - 1
  while lo <= hi {
    let mid = lo + (hi - lo) / 2
    let c = self.col_idx[mid]
    if c == j {
      return self.values[mid]
    } else if c < j {
      lo = mid + 1
    } else {
      hi = mid - 1
    }
  }
  0.0
}

///|
/// Construct a `SpatialWeights` from per-row neighbor index/weight lists.
/// Self-loops (`j == i`) are disallowed; duplicate neighbors within a row are rejected.
pub fn SpatialWeights::from_adjacency(
  n : Int32,
  neighbors : Array[Array[Int32]],
  weights : Array[Array[Double]],
  transform~ : WeightTransform = Binary,
) -> Result[SpatialWeights, PysalError] {
  if n <= 0 {
    return Err(EmptyDataset("spatial weights require n >= 1"))
  }
  if neighbors.length() != n || weights.length() != n {
    return Err(
      DimensionMismatch(
        "neighbors and weights arrays must both have length n=" + n.to_string(),
      ),
    )
  }
  let row_ptr : Array[Int32] = [0]
  let col_idx : Array[Int32] = []
  let values : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let nbrs = neighbors[i]
    let wts = weights[i]
    if nbrs.length() != wts.length() {
      return Err(
        DimensionMismatch(
          "row " + i.to_string() + " neighbor/weight length mismatch",
        ),
      )
    }
    // Pair and sort by neighbor column index ascending
    let pairs : Array[(Int32, Double)] = []
    for k = 0; k < nbrs.length(); k = k + 1 {
      let j = nbrs[k]
      let w = wts[k]
      if j < 0 || j >= n {
        return Err(
          InvalidParameter(
            "neighbor index " +
            j.to_string() +
            " out of range [0, " +
            n.to_string() +
            ")",
          ),
        )
      }
      if j == i {
        return Err(
          InvalidParameter(
            "self-loop weight w(" +
            i.to_string() +
            "," +
            j.to_string() +
            ") is disallowed",
          ),
        )
      }
      if w.is_nan() || w.is_inf() || w < 0.0 {
        return Err(
          InvalidParameter(
            "spatial weight must be finite and non-negative at (" +
            i.to_string() +
            "," +
            j.to_string() +
            ")",
          ),
        )
      }
      if w > 0.0 {
        pairs.push((j, w))
      }
    }
    pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
    for k = 0; k < pairs.length(); k = k + 1 {
      if k > 0 && pairs[k].0 == pairs[k - 1].0 {
        return Err(
          InvalidParameter(
            "duplicate neighbor " +
            pairs[k].0.to_string() +
            " in row " +
            i.to_string(),
          ),
        )
      }
      col_idx.push(pairs[k].0)
      values.push(pairs[k].1)
    }
    row_ptr.push(col_idx.length())
  }
  Ok({ n, row_ptr, col_idx, values, transform, })
}

///|
/// Convert sparse `SpatialWeights` into a dense `n x n` matrix.
fn SpatialWeights::to_dense(self : SpatialWeights) -> DenseMatrix {
  let m = DenseMatrix::zeros(self.n, self.n)
  for i = 0; i < self.n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      m.set(i, self.col_idx[p], self.values[p])
    }
  }
  m
}

///|
/// Exact spatial lag `W y`.
pub fn SpatialWeights::lag(
  self : SpatialWeights,
  y : Array[Double],
) -> Result[Array[Double], PysalError] {
  if y.length() != self.n {
    return Err(
      DimensionMismatch(
        "vector length " +
        y.length().to_string() +
        " does not match weights dimension " +
        self.n.to_string(),
      ),
    )
  }
  let out = Array::make(self.n, 0.0)
  for i = 0; i < self.n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    let mut sum = 0.0
    for p = start; p < end; p = p + 1 {
      sum = sum + self.values[p] * y[self.col_idx[p]]
    }
    out[i] = sum
  }
  Ok(out)
}

///|
/// Row-standardize (`"R"`): each non-island row sums to `1.0`.
pub fn SpatialWeights::transform_row_standardize(
  self : SpatialWeights,
) -> SpatialWeights {
  let new_vals = self.values.copy()
  for i = 0; i < self.n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    let mut rsum = 0.0
    for p = start; p < end; p = p + 1 {
      rsum = rsum + new_vals[p]
    }
    if rsum > 0.0 {
      for p = start; p < end; p = p + 1 {
        new_vals[p] = new_vals[p] / rsum
      }
    }
  }
  {
    n: self.n,
    row_ptr: self.row_ptr.copy(),
    col_idx: self.col_idx.copy(),
    values: new_vals,
    transform: RowStandardized,
  }
}

///|
/// Binary transform (`"B"`): all non-zero entries set to `1.0`.
pub fn SpatialWeights::transform_binary(
  self : SpatialWeights,
) -> SpatialWeights {
  let new_vals = Array::make(self.values.length(), 1.0)
  {
    n: self.n,
    row_ptr: self.row_ptr.copy(),
    col_idx: self.col_idx.copy(),
    values: new_vals,
    transform: Binary,
  }
}

///|
/// Variance-stabilizing transform (`"V"`, Tiefelsdorf et al. 1999 / PySAL `"V"`):
/// scales each row by `1 / sqrt(sum_j w_ij^2)` and normalizes total weight sum `S0 = n`.
pub fn SpatialWeights::transform_variance_stabilizing(
  self : SpatialWeights,
) -> Result[SpatialWeights, PysalError] {
  let new_vals = self.values.copy()
  let mut total = 0.0
  for i = 0; i < self.n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    let mut sq = 0.0
    for p = start; p < end; p = p + 1 {
      sq = sq + new_vals[p] * new_vals[p]
    }
    if sq > 0.0 {
      let q = sq.sqrt()
      for p = start; p < end; p = p + 1 {
        let v = new_vals[p] / q
        new_vals[p] = v
        total = total + v
      }
    }
  }
  if total <= 0.0 {
    return Err(
      InvalidParameter(
        "cannot apply variance-stabilizing transform to all-zero weights",
      ),
    )
  }
  let scale = self.n.to_double() / total
  for p = 0; p < new_vals.length(); p = p + 1 {
    new_vals[p] = new_vals[p] * scale
  }
  Ok({
    n: self.n,
    row_ptr: self.row_ptr.copy(),
    col_idx: self.col_idx.copy(),
    values: new_vals,
    transform: VarianceStabilizing,
  })
}

///|
/// Spectral-norm transform (`"S"`): divides all weights by the spectral radius `rho(W) = max |lambda_k|`.
pub fn SpatialWeights::transform_spectral(
  self : SpatialWeights,
) -> Result[SpatialWeights, PysalError] {
  if self.values.length() == 0 {
    return Err(
      InvalidParameter("cannot apply spectral transform to all-zero weights"),
    )
  }
  match real_eigenvalues(self.to_dense()) {
    Err(err) => Err(err)
    Ok(eigs) => {
      let mut radius = 0.0
      for i = 0; i < eigs.length(); i = i + 1 {
        let (re, im) = eigs[i]
        let mag = (re * re + im * im).sqrt()
        if mag > radius {
          radius = mag
        }
      }
      if radius <= 1.0e-15 {
        return Err(InvalidParameter("weights matrix has zero spectral radius"))
      }
      let new_vals = self.values.copy()
      for p = 0; p < new_vals.length(); p = p + 1 {
        new_vals[p] = new_vals[p] / radius
      }
      Ok({
        n: self.n,
        row_ptr: self.row_ptr.copy(),
        col_idx: self.col_idx.copy(),
        values: new_vals,
        transform: Spectral,
      })
    }
  }
}

///|
/// Apply any `WeightTransform` (`B`, `R`, `V`, or `S`).
pub fn SpatialWeights::with_transform(
  self : SpatialWeights,
  mode : WeightTransform,
) -> Result[SpatialWeights, PysalError] {
  match mode {
    Binary => Ok(self.transform_binary())
    RowStandardized => Ok(self.transform_row_standardize())
    VarianceStabilizing => self.transform_variance_stabilizing()
    Spectral => self.transform_spectral()
  }
}

///|
/// Exact Cliff & Ord (1981) spatial weight invariants `(S0, S1, S2)`.
pub fn SpatialWeights::s0_s1_s2(
  self : SpatialWeights,
) -> (Double, Double, Double) {
  let n = self.n
  let row_sums = Array::make(n, 0.0)
  let col_sums = Array::make(n, 0.0)
  let mut s0 = 0.0
  let mut sum_wij_sq = 0.0
  let mut sum_wij_wji = 0.0
  for i = 0; i < n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    for p = start; p < end; p = p + 1 {
      let j = self.col_idx[p]
      let wij = self.values[p]
      s0 = s0 + wij
      row_sums[i] = row_sums[i] + wij
      col_sums[j] = col_sums[j] + wij
      sum_wij_sq = sum_wij_sq + wij * wij
      let wji = self.weight_at(j, i)
      sum_wij_wji = sum_wij_wji + wij * wji
    }
  }
  // S1 = 0.5 * sum_{i,j} (w_ij + w_ji)^2 = sum_{i,j} (w_ij^2 + w_ij w_ji)
  let s1 = sum_wij_sq + sum_wij_wji
  let mut s2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let t = row_sums[i] + col_sums[i]
    s2 = s2 + t * t
  }
  (s0, s1, s2)
}

///|
/// Exact trace `T = tr(W^T W + W W) = sum_{i,j} (w_ij^2 + w_ij w_ji) = S1` used by Anselin (1996) LM tests.
fn SpatialWeights::trace_wtw_plus_ww(self : SpatialWeights) -> Double {
  let (_, s1, _) = self.s0_s1_s2()
  s1
}

///|
/// Compute structural & symmetry diagnostics for `SpatialWeights`.
pub fn SpatialWeights::diagnostics(self : SpatialWeights) -> WeightDiagnostics {
  let n = self.n
  let islands : Array[Int32] = []
  let mut min_nbr = n
  let mut max_nbr = 0
  let mut total_nbr = 0
  let mut max_asym = 0.0
  for i = 0; i < n; i = i + 1 {
    let start = self.row_ptr[i]
    let end = self.row_ptr[i + 1]
    let deg = end - start
    if deg == 0 {
      islands.push(i)
    }
    if deg < min_nbr {
      min_nbr = deg
    }
    if deg > max_nbr {
      max_nbr = deg
    }
    total_nbr = total_nbr + deg
    for p = start; p < end; p = p + 1 {
      let j = self.col_idx[p]
      let wij = self.values[p]
      let wji = self.weight_at(j, i)
      let diff = (wij - wji).abs()
      if diff > max_asym {
        max_asym = diff
      }
    }
  }
  let (s0, s1, s2) = self.s0_s1_s2()
  {
    n,
    nnz: self.values.length(),
    islands,
    min_neighbors: min_nbr,
    max_neighbors: max_nbr,
    mean_neighbors: if n > 0 {
      total_nbr.to_double() / n.to_double()
    } else {
      0.0
    },
    is_symmetric: max_asym <= 1.0e-12,
    max_asymmetry: max_asym,
    s0,
    s1,
    s2,
    transform: self.transform,
  }
}

///|
fn euclid_dist(a : Point2D, b : Point2D) -> Double {
  let dx = a.x - b.x
  let dy = a.y - b.y
  (dx * dx + dy * dy).sqrt()
}

///|
/// Build `k`-nearest-neighbor spatial weights with deterministic ascending-index tie-breaking.
pub fn knn_weights(
  points : Array[Point2D],
  k : Int32,
) -> Result[SpatialWeights, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(EmptyDataset("KNN weights require at least 2 points"))
  }
  if k <= 0 || k >= n {
    return Err(
      InvalidParameter(
        "k must satisfy 1 <= k < n (got k=" +
        k.to_string() +
        ", n=" +
        n.to_string() +
        ")",
      ),
    )
  }
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let dists : Array[(Double, Int32)] = []
    for j = 0; j < n; j = j + 1 {
      if i != j {
        dists.push((euclid_dist(points[i], points[j]), j))
      }
    }
    dists.sort_by(fn(a, b) {
      let c = a.0.compare(b.0)
      if c != 0 {
        c
      } else {
        a.1.compare(b.1)
      }
    })
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    for m = 0; m < k; m = m + 1 {
      row_n.push(dists[m].1)
      row_w.push(1.0)
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Build distance-band weights connecting pairs `i != j` with `0 < d_ij <= threshold`.
/// When `binary = true`, weights are `1.0`; otherwise inverse-distance `d_ij^(-alpha)`.
pub fn distance_band_weights(
  points : Array[Point2D],
  threshold : Double,
  binary~ : Bool = true,
  alpha~ : Double = 1.0,
) -> Result[SpatialWeights, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(EmptyDataset("distance-band weights require at least 2 points"))
  }
  if threshold <= 0.0 || threshold.is_nan() || threshold.is_inf() {
    return Err(InvalidParameter("distance threshold must be finite and > 0"))
  }
  if !binary && (alpha <= 0.0 || alpha.is_nan() || alpha.is_inf()) {
    return Err(
      InvalidParameter(
        "inverse-distance power alpha must be finite and > 0 when binary=false",
      ),
    )
  }
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    for j = 0; j < n; j = j + 1 {
      if i != j {
        let d = euclid_dist(points[i], points[j])
        if d <= threshold {
          let w = if binary {
            1.0
          } else if d <= 1.0e-12 {
            return Err(
              InvalidParameter(
                "zero distance between points " +
                i.to_string() +
                " and " +
                j.to_string() +
                " in inverse-distance band",
              ),
            )
          } else {
            @math.pow(d, -alpha)
          }
          row_n.push(j)
          row_w.push(w)
        }
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Evaluate Gaussian or Bisquare kernel weight for distance `d` and bandwidth `bw`.
fn eval_kernel_weight(d : Double, bw : Double, kernel : KernelKind) -> Double {
  if bw <= 0.0 {
    return 0.0
  }
  let u = d / bw
  match kernel {
    Gaussian => @math.exp(-0.5 * u * u)
    Bisquare =>
      if u < 1.0 {
        let t = 1.0 - u * u
        t * t
      } else {
        0.0
      }
  }
}

///|
/// Build Adaptive Gaussian or Bisquare kernel spatial weights using the `k`-th nearest-neighbor bandwidth
/// at each location (`w_ii = 0`).
pub fn adaptive_kernel_weights(
  points : Array[Point2D],
  k : Int32,
  kernel : KernelKind,
) -> Result[SpatialWeights, PysalError] {
  let n = points.length()
  if n < 2 {
    return Err(
      EmptyDataset("adaptive kernel weights require at least 2 points"),
    )
  }
  if k <= 0 || k >= n {
    return Err(
      InvalidParameter(
        "adaptive kernel k must satisfy 1 <= k < n (got k=" +
        k.to_string() +
        ", n=" +
        n.to_string() +
        ")",
      ),
    )
  }
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let dists : Array[(Double, Int32)] = []
    for j = 0; j < n; j = j + 1 {
      if i != j {
        dists.push((euclid_dist(points[i], points[j]), j))
      }
    }
    dists.sort_by(fn(a, b) {
      let c = a.0.compare(b.0)
      if c != 0 {
        c
      } else {
        a.1.compare(b.1)
      }
    })
    // Use tiny padding on the k-th distance for Bisquare so the k-th neighbor has strictly positive weight if k==1
    let mut bw = dists[k - 1].0
    if bw <= 1.0e-12 {
      bw = 1.0e-12
    }
    let bw_eff = match kernel {
      Gaussian => bw
      Bisquare => bw * 1.0000001
    }
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    for m = 0; m < dists.length(); m = m + 1 {
      let (d, j) = dists[m]
      let w = eval_kernel_weight(d, bw_eff, kernel)
      if w > 0.0 {
        row_n.push(j)
        row_w.push(w)
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Build regular `rows x cols` grid Queen contiguity (8-neighbor including diagonals).
pub fn grid_queen_weights(
  rows : Int32,
  cols : Int32,
) -> Result[SpatialWeights, PysalError] {
  if rows <= 0 || cols <= 0 || rows * cols < 2 {
    return Err(
      InvalidParameter("grid dimensions must be positive with rows * cols >= 2"),
    )
  }
  let n = rows * cols
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for r = 0; r < rows; r = r + 1 {
    for c = 0; c < cols; c = c + 1 {
      let row_n : Array[Int32] = []
      let row_w : Array[Double] = []
      for dr = -1; dr <= 1; dr = dr + 1 {
        for dc = -1; dc <= 1; dc = dc + 1 {
          if dr == 0 && dc == 0 {
            continue
          }
          let nr = r + dr
          let nc = c + dc
          if nr >= 0 && nr < rows && nc >= 0 && nc < cols {
            row_n.push(nr * cols + nc)
            row_w.push(1.0)
          }
        }
      }
      neighbors.push(row_n)
      weights.push(row_w)
    }
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Build regular `rows x cols` grid Rook contiguity (4-neighbor orthogonal edges).
pub fn grid_rook_weights(
  rows : Int32,
  cols : Int32,
) -> Result[SpatialWeights, PysalError] {
  if rows <= 0 || cols <= 0 || rows * cols < 2 {
    return Err(
      InvalidParameter("grid dimensions must be positive with rows * cols >= 2"),
    )
  }
  let n = rows * cols
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  let dirs : Array[(Int32, Int32)] = [(-1, 0), (1, 0), (0, -1), (0, 1)]
  for r = 0; r < rows; r = r + 1 {
    for c = 0; c < cols; c = c + 1 {
      let row_n : Array[Int32] = []
      let row_w : Array[Double] = []
      for d = 0; d < dirs.length(); d = d + 1 {
        let nr = r + dirs[d].0
        let nc = c + dirs[d].1
        if nr >= 0 && nr < rows && nc >= 0 && nc < cols {
          row_n.push(nr * cols + nc)
          row_w.push(1.0)
        }
      }
      neighbors.push(row_n)
      weights.push(row_w)
    }
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
fn poly_bbox(poly : Polygon2D) -> BoundingBox {
  let mut min_x = @double.max_value
  let mut min_y = @double.max_value
  let mut max_x = -@double.max_value
  let mut max_y = -@double.max_value
  for r = 0; r < poly.rings.length(); r = r + 1 {
    let ring = poly.rings[r]
    for i = 0; i < ring.length(); i = i + 1 {
      let p = ring[i]
      if p.x < min_x {
        min_x = p.x
      }
      if p.y < min_y {
        min_y = p.y
      }
      if p.x > max_x {
        max_x = p.x
      }
      if p.y > max_y {
        max_y = p.y
      }
    }
  }
  { min_x, min_y, max_x, max_y, }
}

///|
fn bbox_disjoint(a : BoundingBox, b : BoundingBox, tol : Double) -> Bool {
  a.max_x + tol < b.min_x ||
  b.max_x + tol < a.min_x ||
  a.max_y + tol < b.min_y ||
  b.max_y + tol < a.min_y
}

///|
fn extract_segments(poly : Polygon2D) -> Array[(Point2D, Point2D)] {
  let segs : Array[(Point2D, Point2D)] = []
  for r = 0; r < poly.rings.length(); r = r + 1 {
    let ring = poly.rings[r]
    let m = ring.length()
    if m < 2 {
      continue
    }
    for i = 0; i < m - 1; i = i + 1 {
      let a = ring[i]
      let b = ring[i + 1]
      if euclid_dist(a, b) > 1.0e-12 {
        segs.push((a, b))
      }
    }
    // Close ring implicitly if last vertex differs from first
    let first = ring[0]
    let last = ring[m - 1]
    if euclid_dist(first, last) > 1.0e-12 {
      segs.push((last, first))
    }
  }
  segs
}

///|
fn point_on_segment(
  p : Point2D,
  a : Point2D,
  b : Point2D,
  tol : Double,
) -> Bool {
  let abx = b.x - a.x
  let aby = b.y - a.y
  let len = (abx * abx + aby * aby).sqrt()
  if len <= tol {
    return euclid_dist(p, a) <= tol
  }
  let cross = (abx * (p.y - a.y) - aby * (p.x - a.x)).abs()
  if cross / len > tol {
    return false
  }
  let dot_proj = (p.x - a.x) * abx + (p.y - a.y) * aby
  dot_proj >= -tol * len && dot_proj <= len * len + tol * len
}

///|
/// Length of collinear overlap between segments `(a, b)` and `(c, d)` (0.0 if non-collinear or disjoint).
fn segment_collinear_overlap(
  a : Point2D,
  b : Point2D,
  c : Point2D,
  d : Point2D,
  tol : Double,
) -> Double {
  let abx = b.x - a.x
  let aby = b.y - a.y
  let len_ab = (abx * abx + aby * aby).sqrt()
  let cdx = d.x - c.x
  let cdy = d.y - c.y
  let len_cd = (cdx * cdx + cdy * cdy).sqrt()
  if len_ab <= tol || len_cd <= tol {
    return 0.0
  }
  // Check collinearity: both c and d must lie on infinite line through a->b
  let dist_c = (abx * (c.y - a.y) - aby * (c.x - a.x)).abs() / len_ab
  let dist_d = (abx * (d.y - a.y) - aby * (d.x - a.x)).abs() / len_ab
  if dist_c > tol || dist_d > tol {
    return 0.0
  }
  // Project onto unit direction u = (abx, aby) / len_ab
  let ux = abx / len_ab
  let uy = aby / len_ab
  let tc = (c.x - a.x) * ux + (c.y - a.y) * uy
  let td = (d.x - a.x) * ux + (d.y - a.y) * uy
  let c_lo = if tc < td { tc } else { td }
  let c_hi = if tc < td { td } else { tc }
  let lo = if 0.0 > c_lo { 0.0 } else { c_lo }
  let hi = if len_ab < c_hi { len_ab } else { c_hi }
  if hi > lo {
    hi - lo
  } else {
    0.0
  }
}

///|
/// Build polygon **Queen contiguity** weights from polygon rings: two polygons are Queen neighbors
/// if they share at least one boundary vertex/point within `tol`.
pub fn queen_contiguity(
  polygons : Array[Polygon2D],
  tol~ : Double = 1.0e-6,
) -> Result[SpatialWeights, PysalError] {
  let n = polygons.length()
  if n < 2 {
    return Err(EmptyDataset("Queen contiguity requires at least 2 polygons"))
  }
  if tol < 0.0 || tol.is_nan() || tol.is_inf() {
    return Err(InvalidParameter("contiguity tolerance must be finite and >= 0"))
  }
  let bboxes = Array::make(n, {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 0.0,
    max_y: 0.0,
  })
  let all_segs : Array[Array[(Point2D, Point2D)]] = []
  for i = 0; i < n; i = i + 1 {
    if polygons[i].rings.length() == 0 {
      return Err(
        InvalidParameter("polygon '" + polygons[i].id + "' has no linear rings"),
      )
    }
    bboxes[i] = poly_bbox(polygons[i])
    all_segs.push(extract_segments(polygons[i]))
  }
  let neighbors : Array[Array[Int32]] = Array::makei(n, fn(_i) { [] })
  let weights : Array[Array[Double]] = Array::makei(n, fn(_i) { [] })
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if bbox_disjoint(bboxes[i], bboxes[j], tol) {
        continue
      }
      let segs_i = all_segs[i]
      let segs_j = all_segs[j]
      let mut touches = false
      for a = 0; a < segs_i.length() && !touches; a = a + 1 {
        let (p1, p2) = segs_i[a]
        for b = 0; b < segs_j.length(); b = b + 1 {
          let (q1, q2) = segs_j[b]
          if euclid_dist(p1, q1) <= tol ||
            euclid_dist(p1, q2) <= tol ||
            euclid_dist(p2, q1) <= tol ||
            euclid_dist(p2, q2) <= tol ||
            point_on_segment(p1, q1, q2, tol) ||
            point_on_segment(p2, q1, q2, tol) ||
            point_on_segment(q1, p1, p2, tol) ||
            point_on_segment(q2, p1, p2, tol) {
            touches = true
            break
          }
        }
      }
      if touches {
        neighbors[i].push(j)
        weights[i].push(1.0)
        neighbors[j].push(i)
        weights[j].push(1.0)
      }
    }
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Build polygon **Rook contiguity** weights from polygon rings: two polygons are Rook neighbors
/// if they share a collinear boundary edge segment of positive length `> tol`.
pub fn rook_contiguity(
  polygons : Array[Polygon2D],
  tol~ : Double = 1.0e-6,
) -> Result[SpatialWeights, PysalError] {
  let n = polygons.length()
  if n < 2 {
    return Err(EmptyDataset("Rook contiguity requires at least 2 polygons"))
  }
  if tol < 0.0 || tol.is_nan() || tol.is_inf() {
    return Err(InvalidParameter("contiguity tolerance must be finite and >= 0"))
  }
  let bboxes = Array::make(n, {
    min_x: 0.0,
    min_y: 0.0,
    max_x: 0.0,
    max_y: 0.0,
  })
  let all_segs : Array[Array[(Point2D, Point2D)]] = []
  for i = 0; i < n; i = i + 1 {
    if polygons[i].rings.length() == 0 {
      return Err(
        InvalidParameter("polygon '" + polygons[i].id + "' has no linear rings"),
      )
    }
    bboxes[i] = poly_bbox(polygons[i])
    all_segs.push(extract_segments(polygons[i]))
  }
  let neighbors : Array[Array[Int32]] = Array::makei(n, fn(_i) { [] })
  let weights : Array[Array[Double]] = Array::makei(n, fn(_i) { [] })
  for i = 0; i < n; i = i + 1 {
    for j = i + 1; j < n; j = j + 1 {
      if bbox_disjoint(bboxes[i], bboxes[j], tol) {
        continue
      }
      let segs_i = all_segs[i]
      let segs_j = all_segs[j]
      let mut shares_edge = false
      for a = 0; a < segs_i.length() && !shares_edge; a = a + 1 {
        let (p1, p2) = segs_i[a]
        for b = 0; b < segs_j.length(); b = b + 1 {
          let (q1, q2) = segs_j[b]
          if segment_collinear_overlap(p1, p2, q1, q2, tol) > tol {
            shares_edge = true
            break
          }
        }
      }
      if shares_edge {
        neighbors[i].push(j)
        weights[i].push(1.0)
        neighbors[j].push(i)
        weights[j].push(1.0)
      }
    }
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Higher-order spatial contiguity weights (`libpysal.weights.higher_order`):
/// builds exact shortest-path `order`-hop neighbors via BFS.
/// When `lower_order = false` (default), includes only nodes at exact shortest-path
/// distance `== order`; when `lower_order = true`, includes `1 <= dist <= order`.
pub fn weights_higher_order(
  w : SpatialWeights,
  order : Int32,
  lower_order~ : Bool = false,
) -> Result[SpatialWeights, PysalError] {
  let n = w.n
  if order <= 0 {
    return Err(
      InvalidParameter(
        "higher_order requires order >= 1 (got " + order.to_string() + ")",
      ),
    )
  }
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  let dist = Array::make(n, -1)
  let queue = Array::make(n, 0)
  for src = 0; src < n; src = src + 1 {
    for j = 0; j < n; j = j + 1 {
      dist[j] = -1
    }
    dist[src] = 0
    queue[0] = src
    let mut head = 0
    let mut tail = 1
    while head < tail {
      let u = queue[head]
      head = head + 1
      let du = dist[u]
      if du >= order {
        continue
      }
      let start = w.row_ptr[u]
      let end = w.row_ptr[u + 1]
      for p = start; p < end; p = p + 1 {
        let v = w.col_idx[p]
        if dist[v] < 0 {
          dist[v] = du + 1
          queue[tail] = v
          tail = tail + 1
        }
      }
    }
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    for j = 0; j < n; j = j + 1 {
      if j != src && dist[j] > 0 {
        let include_j = if lower_order {
          dist[j] <= order
        } else {
          dist[j] == order
        }
        if include_j {
          row_n.push(j)
          row_w.push(1.0)
        }
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Binary union of two same-dimension spatial weights graphs (`libpysal.weights.w_union`).
pub fn weights_union(
  a : SpatialWeights,
  b : SpatialWeights,
) -> Result[SpatialWeights, PysalError] {
  if a.n != b.n {
    return Err(
      DimensionMismatch(
        "weights_union requires identical dimensions (got " +
        a.n.to_string() +
        " vs " +
        b.n.to_string() +
        ")",
      ),
    )
  }
  let n = a.n
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    let mut pa = a.row_ptr[i]
    let ea = a.row_ptr[i + 1]
    let mut pb = b.row_ptr[i]
    let eb = b.row_ptr[i + 1]
    while pa < ea || pb < eb {
      if pb >= eb || (pa < ea && a.col_idx[pa] < b.col_idx[pb]) {
        row_n.push(a.col_idx[pa])
        row_w.push(1.0)
        pa = pa + 1
      } else if pa >= ea || b.col_idx[pb] < a.col_idx[pa] {
        row_n.push(b.col_idx[pb])
        row_w.push(1.0)
        pb = pb + 1
      } else {
        row_n.push(a.col_idx[pa])
        row_w.push(1.0)
        pa = pa + 1
        pb = pb + 1
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}

///|
/// Binary intersection of two same-dimension spatial weights graphs (`libpysal.weights.w_intersection`).
pub fn weights_intersection(
  a : SpatialWeights,
  b : SpatialWeights,
) -> Result[SpatialWeights, PysalError] {
  if a.n != b.n {
    return Err(
      DimensionMismatch(
        "weights_intersection requires identical dimensions (got " +
        a.n.to_string() +
        " vs " +
        b.n.to_string() +
        ")",
      ),
    )
  }
  let n = a.n
  let neighbors : Array[Array[Int32]] = []
  let weights : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let row_n : Array[Int32] = []
    let row_w : Array[Double] = []
    let mut pa = a.row_ptr[i]
    let ea = a.row_ptr[i + 1]
    let mut pb = b.row_ptr[i]
    let eb = b.row_ptr[i + 1]
    while pa < ea && pb < eb {
      let ca = a.col_idx[pa]
      let cb = b.col_idx[pb]
      if ca < cb {
        pa = pa + 1
      } else if cb < ca {
        pb = pb + 1
      } else {
        row_n.push(ca)
        row_w.push(1.0)
        pa = pa + 1
        pb = pb + 1
      }
    }
    neighbors.push(row_n)
    weights.push(row_w)
  }
  SpatialWeights::from_adjacency(n, neighbors, weights, transform=Binary)
}
