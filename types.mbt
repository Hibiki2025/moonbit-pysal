///|
/// Maximum accepted raw input byte size (16 MiB) for fail-closed parsing.
pub const MAX_INPUT_BYTES : Int32 = 16777216

///|
/// Structured error type returned by all fail-closed parsing, modeling, and audit APIs.
#derive(Eq, @debug.Debug)
pub(all) enum PysalError {
  InputTooLarge(Int32, Int32)
  EncodingError(String)
  ParseError(Int32, String)
  InvalidParameter(String)
  DimensionMismatch(String)
  SingularMatrix(String)
  ConvergenceError(String)
  EmptyDataset(String)
}

///|
/// Convert a `PysalError` to a human-readable diagnostic message.
pub fn PysalError::message(self : PysalError) -> String {
  match self {
    InputTooLarge(actual, limit) =>
      "input size " +
      actual.to_string() +
      " bytes exceeds maximum allowed " +
      limit.to_string() +
      " bytes"
    EncodingError(msg) => "encoding error: " + msg
    ParseError(line, msg) =>
      "parse error at line " + line.to_string() + ": " + msg
    InvalidParameter(msg) => "invalid parameter: " + msg
    DimensionMismatch(msg) => "dimension mismatch: " + msg
    SingularMatrix(msg) => "singular matrix: " + msg
    ConvergenceError(msg) => "convergence error: " + msg
    EmptyDataset(msg) => "empty dataset: " + msg
  }
}

///|
/// Supported coordinate linear units for fail-closed unit canonicalization.
#derive(Eq, @debug.Debug)
pub(all) enum CoordUnit {
  Meters
  Kilometers
  Feet
}

///|
/// Scale factor converting one unit of `CoordUnit` into canonical meters.
pub fn CoordUnit::to_meters_factor(self : CoordUnit) -> Double {
  match self {
    Meters => 1.0
    Kilometers => 1000.0
    Feet => 0.3048
  }
}

///|
/// Canonical lowercase token for `CoordUnit`.
pub fn CoordUnit::code(self : CoordUnit) -> String {
  match self {
    Meters => "m"
    Kilometers => "km"
    Feet => "ft"
  }
}

///|
/// 2D Cartesian coordinate point (canonical meters once parsed).
#derive(Eq, @debug.Debug)
pub(all) struct Point2D {
  x : Double
  y : Double
}

///|
/// Axis-aligned 2D rectangular study window `[min_x, max_x] x [min_y, max_y]`.
#derive(Eq, @debug.Debug)
pub(all) struct BoundingBox {
  min_x : Double
  min_y : Double
  max_x : Double
  max_y : Double
}

///|
/// 2D polygon composed of one or more closed linear rings (outer ring + optional holes).
#derive(Eq, @debug.Debug)
pub(all) struct Polygon2D {
  id : String
  rings : Array[Array[Point2D]]
}

///|
/// Tabular spatial dataset with canonicalized meter coordinates, optional polygons, and named numeric columns.
#derive(@debug.Debug)
pub(all) struct SpatialDataset {
  ids : Array[String]
  points : Array[Point2D]
  polygons : Array[Polygon2D]
  unit : CoordUnit
  column_names : Array[String]
  columns : Map[String, Array[Double]]
}

///|
/// Number of spatial observations in a dataset.
pub fn SpatialDataset::len(self : SpatialDataset) -> Int32 {
  self.ids.length()
}

///|
/// Retrieve a named numeric variable column, failing cleanly if absent.
pub fn SpatialDataset::column(
  self : SpatialDataset,
  name : String,
) -> Result[Array[Double], PysalError] {
  match self.columns.get(name) {
    Some(vals) => Ok(vals.copy())
    None =>
      Err(
        InvalidParameter("column '" + name + "' not found in spatial dataset"),
      )
  }
}

///|
/// Supported spatial weights standardization modes.
#derive(Eq, @debug.Debug)
pub(all) enum WeightTransform {
  Binary
  RowStandardized
  VarianceStabilizing
  Spectral
}

///|
/// Single-letter code matching PySAL convention (`B`, `R`, `V`, `S`).
pub fn WeightTransform::code(self : WeightTransform) -> String {
  match self {
    Binary => "B"
    RowStandardized => "R"
    VarianceStabilizing => "V"
    Spectral => "S"
  }
}

///|
/// Kernel function family for spatial weights and Geographically Weighted Regression.
#derive(Eq, @debug.Debug)
pub(all) enum KernelKind {
  Gaussian
  Bisquare
}

///|
/// Canonical name for `KernelKind`.
pub fn KernelKind::code(self : KernelKind) -> String {
  match self {
    Gaussian => "gaussian"
    Bisquare => "bisquare"
  }
}

///|
/// Diagnostic summary of a `SpatialWeights` graph.
#derive(@debug.Debug)
pub(all) struct WeightDiagnostics {
  n : Int32
  nnz : Int32
  islands : Array[Int32]
  min_neighbors : Int32
  max_neighbors : Int32
  mean_neighbors : Double
  is_symmetric : Bool
  max_asymmetry : Double
  s0 : Double
  s1 : Double
  s2 : Double
  transform : WeightTransform
}

///|
/// Result of Global Moran's I spatial autocorrelation test (Normal, Randomization, and Permutation).
#derive(@debug.Debug)
pub(all) struct MoranResult {
  n : Int32
  i_stat : Double
  ei : Double
  vi_norm : Double
  se_norm : Double
  z_norm : Double
  p_norm : Double
  vi_rand : Double
  se_rand : Double
  z_rand : Double
  p_rand : Double
  permutations : Int32
  ei_sim : Double
  vi_sim : Double
  z_sim : Double
  p_sim : Double
  s0 : Double
  s1 : Double
  s2 : Double
}

///|
/// Moran scatterplot quadrant & LISA cluster classification.
#derive(Eq, @debug.Debug)
pub(all) enum LisaQuadrant {
  HH
  LH
  LL
  HL
  NotSignificant
}

///|
/// Short label for `LisaQuadrant` (`HH`, `LH`, `LL`, `HL`, `NS`).
pub fn LisaQuadrant::label(self : LisaQuadrant) -> String {
  match self {
    HH => "HH"
    LH => "LH"
    LL => "LL"
    HL => "HL"
    NotSignificant => "NS"
  }
}

///|
/// Numeric PySAL quadrant code (`1=HH, 2=LH, 3=LL, 4=HL, 0=NS`).
pub fn LisaQuadrant::code(self : LisaQuadrant) -> Int32 {
  match self {
    HH => 1
    LH => 2
    LL => 3
    HL => 4
    NotSignificant => 0
  }
}

///|
/// Result of Bivariate Global Moran's I (`esda.Moran_BV`: spatial association between `x_i` and `(W y)_i`).
#derive(@debug.Debug)
pub(all) struct MoranBivariateResult {
  n : Int32
  i_stat : Double
  permutations : Int32
  ei_sim : Double
  vi_sim : Double
  z_sim : Double
  p_sim : Double
  s0 : Double
}

///|
/// Result of Local Moran's I_i (LISA) with conditional permutation inference.
#derive(@debug.Debug)
pub(all) struct LisaResult {
  n : Int32
  local_i : Array[Double]
  z_values : Array[Double]
  lag_z_values : Array[Double]
  quadrants : Array[LisaQuadrant]
  clusters : Array[LisaQuadrant]
  p_sim : Array[Double]
  z_sim : Array[Double]
  alpha : Double
  permutations : Int32
  global_i_from_local : Double
  hh_count : Int32
  ll_count : Int32
  hl_count : Int32
  lh_count : Int32
  ns_count : Int32
}

///|
/// Result of Global Geary's C spatial autocorrelation statistic.
#derive(@debug.Debug)
pub(all) struct GearyResult {
  n : Int32
  c_stat : Double
  ec : Double
  vc_norm : Double
  se_norm : Double
  z_norm : Double
  p_norm : Double
  vc_rand : Double
  se_rand : Double
  z_rand : Double
  p_rand : Double
  permutations : Int32
  ec_sim : Double
  z_sim : Double
  p_sim : Double
}

///|
/// Result of Getis-Ord General G global clustering statistic.
#derive(@debug.Debug)
pub(all) struct GetisOrdGResult {
  n : Int32
  g_stat : Double
  eg : Double
  vg : Double
  se : Double
  z_norm : Double
  p_norm : Double
  permutations : Int32
  p_sim : Double
}

///|
/// Local Getis-Ord variant: `Gi` excludes self-weight; `GiStar` includes self-weight.
#derive(Eq, @debug.Debug)
pub(all) enum LocalGKind {
  Gi
  GiStar
}

///|
/// Local Getis-Ord hotspot classification.
#derive(Eq, @debug.Debug)
pub(all) enum LocalGCluster {
  Hotspot
  Coldspot
  NotSignificant
}

///|
/// Short label for `LocalGCluster`.
pub fn LocalGCluster::label(self : LocalGCluster) -> String {
  match self {
    Hotspot => "Hotspot"
    Coldspot => "Coldspot"
    NotSignificant => "NS"
  }
}

///|
/// Result of Local Getis-Ord G_i or G_i* hotspot/coldspot analysis.
#derive(@debug.Debug)
pub(all) struct LocalGResult {
  n : Int32
  kind : LocalGKind
  g_local : Array[Double]
  z_scores : Array[Double]
  p_values : Array[Double]
  clusters : Array[LocalGCluster]
  alpha : Double
  hotspot_count : Int32
  coldspot_count : Int32
}

///|
/// Result of Binary Join Counts (BB, WW, BW) spatial autocorrelation under non-free sampling.
#derive(@debug.Debug)
pub(all) struct JoinCountsResult {
  n : Int32
  n_black : Int32
  n_white : Int32
  bb : Double
  ww : Double
  bw : Double
  e_bb : Double
  v_bb : Double
  z_bb : Double
  p_bb : Double
  e_ww : Double
  v_ww : Double
  z_ww : Double
  p_ww : Double
  e_bw : Double
  v_bw : Double
  z_bw : Double
  p_bw : Double
  permutations : Int32
  p_sim_bb : Double
  p_sim_bw : Double
  total_joins : Double
}

///|
/// Edge correction strategy for 2D Ripley's K / Besag's L.
#derive(Eq, @debug.Debug)
pub(all) enum EdgeCorrection {
  NoneCorrection
  Border
  Isotropic
}

///|
/// Canonical name for `EdgeCorrection`.
pub fn EdgeCorrection::code(self : EdgeCorrection) -> String {
  match self {
    NoneCorrection => "none"
    Border => "border"
    Isotropic => "isotropic"
  }
}

///|
/// Result of 2D Ripley's K(r) and Besag's L(r) - r with CSR Monte Carlo envelopes.
#derive(@debug.Debug)
pub(all) struct RipleyResult {
  n : Int32
  area : Double
  intensity : Double
  correction : EdgeCorrection
  radii : Array[Double]
  k_values : Array[Double]
  l_minus_r : Array[Double]
  csr_k : Array[Double]
  env_low_l_minus_r : Array[Double]
  env_high_l_minus_r : Array[Double]
  simulations : Int32
}

///|
/// Result of nearest-neighbor G(r) cumulative distribution function.
#derive(@debug.Debug)
pub(all) struct GFunctionResult {
  n : Int32
  radii : Array[Double]
  g_observed : Array[Double]
  g_csr : Array[Double]
}

///|
/// Result of Clark-Evans nearest-neighbor aggregation index R.
#derive(@debug.Debug)
pub(all) struct ClarkEvansResult {
  n : Int32
  area : Double
  intensity : Double
  mean_nn_obs : Double
  mean_nn_exp : Double
  r_index : Double
  se : Double
  z_stat : Double
  p_value : Double
  nearest_distances : Array[Double]
}

///|
/// Automatic bandwidth selection rule for 2D Gaussian KDE.
#derive(Eq, @debug.Debug)
pub(all) enum BandwidthRule {
  Scott
  Silverman
  Manual(Double, Double)
}

///|
/// Result of 2D Gaussian Kernel Density Estimation on a regular grid.
#derive(@debug.Debug)
pub(all) struct Kde2DResult {
  nx : Int32
  ny : Int32
  x_grid : Array[Double]
  y_grid : Array[Double]
  density : Array[Array[Double]]
  bw_x : Double
  bw_y : Double
  max_density : Double
  integral_approx : Double
}

///|
/// Baseline Ordinary Least Squares (OLS) regression result.
#derive(@debug.Debug)
pub(all) struct OlsResult {
  n : Int32
  k : Int32
  feature_names : Array[String]
  beta : Array[Double]
  std_err : Array[Double]
  t_stats : Array[Double]
  p_values : Array[Double]
  fitted : Array[Double]
  residuals : Array[Double]
  rss : Double
  sigma2_ml : Double
  sigma2_unbiased : Double
  r2 : Double
  adj_r2 : Double
  log_lik : Double
  aic : Double
}

///|
/// Spatial specification diagnostics on OLS residuals (Moran's I + Anselin 1996 LM/RLM tests).
#derive(@debug.Debug)
pub(all) struct LmDiagnostics {
  moran_res_i : Double
  moran_res_ei : Double
  moran_res_vi : Double
  moran_res_z : Double
  moran_res_p : Double
  lm_error : Double
  lm_error_p : Double
  lm_lag : Double
  lm_lag_p : Double
  rlm_error : Double
  rlm_error_p : Double
  rlm_lag : Double
  rlm_lag_p : Double
  sarma : Double
  sarma_p : Double
  trace_t : Double
}

///|
/// LeSage & Pace (2009) average direct, indirect (spillover), and total SAR impacts per covariate.
#derive(@debug.Debug)
pub(all) struct SpilloverImpact {
  feature_name : String
  beta : Double
  direct : Double
  indirect : Double
  total : Double
}

///|
/// Spatial Autoregressive Lag Model (SAR: y = rho W y + X beta + eps) via exact concentrated ML.
#derive(@debug.Debug)
pub(all) struct SarResult {
  n : Int32
  k : Int32
  feature_names : Array[String]
  rho : Double
  rho_se : Double
  rho_z : Double
  rho_p : Double
  rho_min : Double
  rho_max : Double
  beta : Array[Double]
  beta_se : Array[Double]
  beta_z : Array[Double]
  beta_p : Array[Double]
  sigma2 : Double
  log_lik : Double
  aic : Double
  pseudo_r2 : Double
  log_det : Double
  fitted : Array[Double]
  residuals : Array[Double]
  impacts : Array[SpilloverImpact]
}

///|
/// Spatial Error Model (SEM: y = X beta + u, u = lambda W u + eps) via exact concentrated ML.
#derive(@debug.Debug)
pub(all) struct SemResult {
  n : Int32
  k : Int32
  feature_names : Array[String]
  lambda : Double
  lambda_se : Double
  lambda_z : Double
  lambda_p : Double
  lambda_min : Double
  lambda_max : Double
  beta : Array[Double]
  beta_se : Array[Double]
  beta_z : Array[Double]
  beta_p : Array[Double]
  sigma2 : Double
  log_lik : Double
  aic : Double
  pseudo_r2 : Double
  log_det : Double
  fitted : Array[Double]
  u_residuals : Array[Double]
  eps_residuals : Array[Double]
}

///|
/// Spatial Durbin Model (`SDM`: `y = rho W y + alpha + X beta + W X theta + eps`)
/// via exact concentrated ML with exact LeSage & Pace (2009) spillover impacts.
#derive(@debug.Debug)
pub(all) struct SdmResult {
  n : Int32
  k_x : Int32
  feature_names : Array[String]
  rho : Double
  rho_se : Double
  rho_z : Double
  rho_p : Double
  rho_min : Double
  rho_max : Double
  intercept : Double
  beta : Array[Double]
  theta : Array[Double]
  sigma2 : Double
  log_lik : Double
  aic : Double
  pseudo_r2 : Double
  log_det : Double
  fitted : Array[Double]
  residuals : Array[Double]
  impacts : Array[SpilloverImpact]
}

///|
/// Bandwidth mode for Geographically Weighted Regression (GWR).
#derive(Eq, @debug.Debug)
pub(all) enum GwrKernelMode {
  FixedDistance
  AdaptiveKnn
}

///|
/// Canonical string code for `GwrKernelMode`.
pub fn GwrKernelMode::code(self : GwrKernelMode) -> String {
  match self {
    FixedDistance => "fixed"
    AdaptiveKnn => "adaptive"
  }
}

///|
/// Result of Geographically Weighted Regression (GWR) with AICc diagnostics and local parameters.
#derive(@debug.Debug)
pub(all) struct GwrResult {
  n : Int32
  k : Int32
  feature_names : Array[String]
  kernel : KernelKind
  mode : GwrKernelMode
  bandwidth : Double
  local_betas : Array[Array[Double]]
  fitted : Array[Double]
  residuals : Array[Double]
  local_r2 : Array[Double]
  hat_diag : Array[Double]
  tr_s : Double
  tr_sts : Double
  rss : Double
  sigma2 : Double
  r2 : Double
  aicc : Double
  aic : Double
}

///|
/// Individual invariant check inside an `AuditCertificate`.
#derive(@debug.Debug)
pub(all) struct AuditCheck {
  name : String
  passed : Bool
  measured : Double
  tolerance : Double
  detail : String
}

///|
/// Independent verification certificate produced by `audit_esda` or `audit_spreg`.
#derive(@debug.Debug)
pub(all) struct AuditCertificate {
  scope : String
  certified : Bool
  passed_count : Int32
  failed_count : Int32
  checks : Array[AuditCheck]
}
