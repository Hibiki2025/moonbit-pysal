///|
/// Render a self-contained offline HTML5 spatial analytics dashboard combining
/// Global ESDA, LISA, Ripley K/L, OLS/SAR/SEM econometric comparison, GWR summary,
/// and independent `AuditCertificate` verification badges.
pub fn render_spatial_html(
  title : String,
  dataset : SpatialDataset,
  moran : MoranResult,
  lisa : LisaResult,
  geary : GearyResult,
  ols~ : OlsResult? = None,
  sar~ : SarResult? = None,
  sem~ : SemResult? = None,
  gwr~ : GwrResult? = None,
  ripley~ : RipleyResult? = None,
  esda_audit~ : AuditCertificate? = None,
  spreg_audit~ : AuditCertificate? = None,
) -> String {
  let svg = render_spatial_svg(title, dataset, moran, lisa, ripley~)
  let buf = StringBuilder(capacity=12288)
  buf.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  buf.write_string("<meta charset=\"utf-8\"/>\n")
  buf.write_string(
    "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"/>\n",
  )
  buf.write_string("<title>" + xml_escape(title) + "</title>\n")
  buf.write_string(
    "<style>body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;margin:0;padding:24px;background:#f1f5f9;color:#0f172a}main{max-width:1180px;margin:0 auto}h1{margin:0 0 8px}section{background:#fff;border:1px solid #cbd5e1;border-radius:10px;padding:18px;margin:16px 0}table{width:100%;border-collapse:collapse;font-size:13px}th,td{padding:8px 10px;border-bottom:1px solid #e2e8f0;text-align:left}th{background:#f8fafc;color:#334155}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:12px}.card{background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;padding:12px}.k{font-size:12px;color:#64748b}.v{font-size:20px;font-weight:700;margin-top:4px}.ok{color:#15803d;font-weight:700}.fail{color:#b91c1c;font-weight:700}svg{max-width:100%;height:auto;display:block}</style>\n",
  )
  buf.write_string("</head>\n<body>\n<main>\n")
  buf.write_string("<h1>" + xml_escape(title) + "</h1>\n")
  buf.write_string(
    "<p>Generated offline by <strong>moonbit-pysal</strong> (<code>Hibiki2025/pysal@0.2.0</code>) | Observations: " +
    dataset.len().to_string() +
    " | Input unit: <code>" +
    dataset.unit.code() +
    "</code> (canonicalized to meters)</p>\n",
  )
  buf.write_string("<section><div class=\"cards\">\n")
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">Global Moran's I</div><div class=\"v\">" +
    fmt_fixed(moran.i_stat, 4) +
    "</div><div class=\"k\">z_norm=" +
    fmt_fixed(moran.z_norm, 3) +
    ", p_sim=" +
    fmt_fixed(moran.p_sim, 4) +
    "</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">Global Geary's C</div><div class=\"v\">" +
    fmt_fixed(geary.c_stat, 4) +
    "</div><div class=\"k\">z_norm=" +
    fmt_fixed(geary.z_norm, 3) +
    ", p_norm=" +
    fmt_fixed(geary.p_norm, 4) +
    "</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">LISA Significant Clusters</div><div class=\"v\">HH:" +
    lisa.hh_count.to_string() +
    " LL:" +
    lisa.ll_count.to_string() +
    "</div><div class=\"k\">HL:" +
    lisa.hl_count.to_string() +
    " LH:" +
    lisa.lh_count.to_string() +
    " NS:" +
    lisa.ns_count.to_string() +
    "</div></div>\n",
  )
  match esda_audit {
    Some(cert) =>
      buf.write_string(
        "<div class=\"card\"><div class=\"k\">ESDA Audit Certificate</div><div class=\"v " +
        (if cert.certified { "ok" } else { "fail" }) +
        "\">" +
        (if cert.certified { "CERTIFIED" } else { "FAILED" }) +
        "</div><div class=\"k\">" +
        cert.passed_count.to_string() +
        " passed / " +
        cert.failed_count.to_string() +
        " failed</div></div>\n",
      )
    None => ()
  }
  buf.write_string("</div></section>\n")
  buf.write_string("<section>\n" + svg + "</section>\n")
  // Econometrics comparison table if provided
  let has_econ = match (ols, sar, sem) {
    (Some(_), Some(_), Some(_)) => true
    (None, _, _) => false
    (Some(_), None, _) => false
    (Some(_), Some(_), None) => false
  }
  if has_econ {
    match (ols, sar, sem) {
      (Some(o), Some(sr), Some(sm)) => {
        buf.write_string(
          "<section><h2>Spatial Econometrics Comparison (OLS vs SAR ML vs SEM ML)</h2>\n",
        )
        buf.write_string(
          "<table><thead><tr><th>Model</th><th>Spatial Param</th><th>Log-Likelihood</th><th>AIC</th><th>R2 / Pseudo-R2</th><th>Sigma2</th></tr></thead><tbody>\n",
        )
        buf.write_string(
          "<tr><td>OLS</td><td>-</td><td>" +
          fmt_fixed(o.log_lik, 4) +
          "</td><td>" +
          fmt_fixed(o.aic, 4) +
          "</td><td>" +
          fmt_fixed(o.r2, 4) +
          "</td><td>" +
          fmt_fixed(o.sigma2_ml, 4) +
          "</td></tr>\n",
        )
        buf.write_string(
          "<tr><td>SAR (ML Lag)</td><td>rho=" +
          fmt_fixed(sr.rho, 4) +
          " (p=" +
          fmt_fixed(sr.rho_p, 4) +
          ")</td><td>" +
          fmt_fixed(sr.log_lik, 4) +
          "</td><td>" +
          fmt_fixed(sr.aic, 4) +
          "</td><td>" +
          fmt_fixed(sr.pseudo_r2, 4) +
          "</td><td>" +
          fmt_fixed(sr.sigma2, 4) +
          "</td></tr>\n",
        )
        buf.write_string(
          "<tr><td>SEM (ML Error)</td><td>lambda=" +
          fmt_fixed(sm.lambda, 4) +
          " (p=" +
          fmt_fixed(sm.lambda_p, 4) +
          ")</td><td>" +
          fmt_fixed(sm.log_lik, 4) +
          "</td><td>" +
          fmt_fixed(sm.aic, 4) +
          "</td><td>" +
          fmt_fixed(sm.pseudo_r2, 4) +
          "</td><td>" +
          fmt_fixed(sm.sigma2, 4) +
          "</td></tr>\n",
        )
        match gwr {
          Some(gw) =>
            buf.write_string(
              "<tr><td>GWR (" +
              gw.mode.code() +
              "/" +
              gw.kernel.code() +
              ")</td><td>bw=" +
              fmt_fixed(gw.bandwidth, 2) +
              " (trS=" +
              fmt_fixed(gw.tr_s, 2) +
              ")</td><td>-</td><td>AICc=" +
              fmt_fixed(gw.aicc, 4) +
              "</td><td>" +
              fmt_fixed(gw.r2, 4) +
              "</td><td>" +
              fmt_fixed(gw.sigma2, 4) +
              "</td></tr>\n",
            )
          None => ()
        }
        buf.write_string("</tbody></table>\n")
        if sr.impacts.length() > 0 {
          buf.write_string("<h3>SAR LeSage-Pace Spillover Impacts</h3>\n")
          buf.write_string(
            "<table><thead><tr><th>Feature</th><th>Beta</th><th>Direct</th><th>Indirect</th><th>Total</th></tr></thead><tbody>\n",
          )
          for j = 0; j < sr.impacts.length(); j = j + 1 {
            let imp = sr.impacts[j]
            buf.write_string(
              "<tr><td>" +
              xml_escape(imp.feature_name) +
              "</td><td>" +
              fmt_fixed(imp.beta, 4) +
              "</td><td>" +
              fmt_fixed(imp.direct, 4) +
              "</td><td>" +
              fmt_fixed(imp.indirect, 4) +
              "</td><td>" +
              fmt_fixed(imp.total, 4) +
              "</td></tr>\n",
            )
          }
          buf.write_string("</tbody></table>\n")
        }
        match spreg_audit {
          Some(cert) =>
            buf.write_string(
              "<p>SPREG Audit Certificate: <span class=\"" +
              (if cert.certified { "ok" } else { "fail" }) +
              "\">" +
              (if cert.certified { "CERTIFIED" } else { "FAILED" }) +
              "</span> (" +
              cert.passed_count.to_string() +
              " passed, " +
              cert.failed_count.to_string() +
              " failed)</p>\n",
            )
          None => ()
        }
        buf.write_string("</section>\n")
      }
      (None, _, _) => ()
      (Some(_), None, _) => ()
      (Some(_), Some(_), None) => ()
    }
  }
  buf.write_string("</main>\n</body>\n</html>\n")
  buf.to_string()
}

///|
fn json_double_array(arr : Array[Double]) -> Json {
  let out : Array[Json] = []
  for i = 0; i < arr.length(); i = i + 1 {
    out.push(Json::number(arr[i]))
  }
  Json::array(out)
}

///|
fn json_int_array(arr : Array[Int32]) -> Json {
  let out : Array[Json] = []
  for i = 0; i < arr.length(); i = i + 1 {
    out.push(Json::number(arr[i].to_double()))
  }
  Json::array(out)
}

///|
fn json_string_array(arr : Array[String]) -> Json {
  let out : Array[Json] = []
  for i = 0; i < arr.length(); i = i + 1 {
    out.push(Json::string(arr[i]))
  }
  Json::array(out)
}

///|
/// Serialize `WeightDiagnostics` into a structured `Json` object.
pub fn WeightDiagnostics::to_json_value(self : WeightDiagnostics) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("nnz", Json::number(self.nnz.to_double()))
  m.set("islands", json_int_array(self.islands))
  m.set("min_neighbors", Json::number(self.min_neighbors.to_double()))
  m.set("max_neighbors", Json::number(self.max_neighbors.to_double()))
  m.set("mean_neighbors", Json::number(self.mean_neighbors))
  m.set("is_symmetric", Json::boolean(self.is_symmetric))
  m.set("max_asymmetry", Json::number(self.max_asymmetry))
  m.set("s0", Json::number(self.s0))
  m.set("s1", Json::number(self.s1))
  m.set("s2", Json::number(self.s2))
  m.set("transform", Json::string(self.transform.code()))
  Json::object(m)
}

///|
/// Serialize `MoranResult` into a structured `Json` object.
pub fn MoranResult::to_json_value(self : MoranResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("I", Json::number(self.i_stat))
  m.set("EI", Json::number(self.ei))
  m.set("VI_norm", Json::number(self.vi_norm))
  m.set("se_norm", Json::number(self.se_norm))
  m.set("z_norm", Json::number(self.z_norm))
  m.set("p_norm", Json::number(self.p_norm))
  m.set("VI_rand", Json::number(self.vi_rand))
  m.set("se_rand", Json::number(self.se_rand))
  m.set("z_rand", Json::number(self.z_rand))
  m.set("p_rand", Json::number(self.p_rand))
  m.set("permutations", Json::number(self.permutations.to_double()))
  m.set("EI_sim", Json::number(self.ei_sim))
  m.set("VI_sim", Json::number(self.vi_sim))
  m.set("z_sim", Json::number(self.z_sim))
  m.set("p_sim", Json::number(self.p_sim))
  m.set("s0", Json::number(self.s0))
  m.set("s1", Json::number(self.s1))
  m.set("s2", Json::number(self.s2))
  Json::object(m)
}

///|
/// Serialize `LisaResult` into a structured `Json` object.
pub fn LisaResult::to_json_value(self : LisaResult) -> Json {
  let q_labels : Array[String] = []
  let c_labels : Array[String] = []
  for i = 0; i < self.n; i = i + 1 {
    q_labels.push(self.quadrants[i].label())
    c_labels.push(self.clusters[i].label())
  }
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("local_i", json_double_array(self.local_i))
  m.set("p_sim", json_double_array(self.p_sim))
  m.set("quadrants", json_string_array(q_labels))
  m.set("clusters", json_string_array(c_labels))
  m.set("alpha", Json::number(self.alpha))
  m.set("permutations", Json::number(self.permutations.to_double()))
  m.set("global_i_from_local", Json::number(self.global_i_from_local))
  m.set("hh_count", Json::number(self.hh_count.to_double()))
  m.set("ll_count", Json::number(self.ll_count.to_double()))
  m.set("hl_count", Json::number(self.hl_count.to_double()))
  m.set("lh_count", Json::number(self.lh_count.to_double()))
  m.set("ns_count", Json::number(self.ns_count.to_double()))
  Json::object(m)
}

///|
/// Serialize `GearyResult` into a structured `Json` object.
pub fn GearyResult::to_json_value(self : GearyResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("C", Json::number(self.c_stat))
  m.set("EC", Json::number(self.ec))
  m.set("VC_norm", Json::number(self.vc_norm))
  m.set("z_norm", Json::number(self.z_norm))
  m.set("p_norm", Json::number(self.p_norm))
  m.set("VC_rand", Json::number(self.vc_rand))
  m.set("z_rand", Json::number(self.z_rand))
  m.set("p_rand", Json::number(self.p_rand))
  m.set("permutations", Json::number(self.permutations.to_double()))
  m.set("p_sim", Json::number(self.p_sim))
  Json::object(m)
}

///|
/// Serialize `GetisOrdGResult` into a structured `Json` object.
pub fn GetisOrdGResult::to_json_value(self : GetisOrdGResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("G", Json::number(self.g_stat))
  m.set("EG", Json::number(self.eg))
  m.set("VG", Json::number(self.vg))
  m.set("z_norm", Json::number(self.z_norm))
  m.set("p_norm", Json::number(self.p_norm))
  m.set("p_sim", Json::number(self.p_sim))
  Json::object(m)
}

///|
/// Serialize `LocalGResult` into a structured `Json` object.
pub fn LocalGResult::to_json_value(self : LocalGResult) -> Json {
  let c_labels : Array[String] = []
  for i = 0; i < self.n; i = i + 1 {
    c_labels.push(self.clusters[i].label())
  }
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set(
    "kind",
    Json::string(
      match self.kind {
        Gi => "Gi"
        GiStar => "Gi*"
      },
    ),
  )
  m.set("g_local", json_double_array(self.g_local))
  m.set("z_scores", json_double_array(self.z_scores))
  m.set("p_values", json_double_array(self.p_values))
  m.set("clusters", json_string_array(c_labels))
  m.set("hotspot_count", Json::number(self.hotspot_count.to_double()))
  m.set("coldspot_count", Json::number(self.coldspot_count.to_double()))
  Json::object(m)
}

///|
/// Serialize `RipleyResult` into a structured `Json` object.
pub fn RipleyResult::to_json_value(self : RipleyResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("area", Json::number(self.area))
  m.set("intensity", Json::number(self.intensity))
  m.set("correction", Json::string(self.correction.code()))
  m.set("radii", json_double_array(self.radii))
  m.set("k_values", json_double_array(self.k_values))
  m.set("l_minus_r", json_double_array(self.l_minus_r))
  m.set("csr_k", json_double_array(self.csr_k))
  m.set("env_low_l_minus_r", json_double_array(self.env_low_l_minus_r))
  m.set("env_high_l_minus_r", json_double_array(self.env_high_l_minus_r))
  Json::object(m)
}

///|
/// Serialize `ClarkEvansResult` into a structured `Json` object.
pub fn ClarkEvansResult::to_json_value(self : ClarkEvansResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("area", Json::number(self.area))
  m.set("mean_nn_obs", Json::number(self.mean_nn_obs))
  m.set("mean_nn_exp", Json::number(self.mean_nn_exp))
  m.set("r_index", Json::number(self.r_index))
  m.set("z_stat", Json::number(self.z_stat))
  m.set("p_value", Json::number(self.p_value))
  Json::object(m)
}

///|
/// Serialize `OlsResult` into a structured `Json` object.
pub fn OlsResult::to_json_value(self : OlsResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("k", Json::number(self.k.to_double()))
  m.set("feature_names", json_string_array(self.feature_names))
  m.set("beta", json_double_array(self.beta))
  m.set("std_err", json_double_array(self.std_err))
  m.set("t_stats", json_double_array(self.t_stats))
  m.set("p_values", json_double_array(self.p_values))
  m.set("rss", Json::number(self.rss))
  m.set("sigma2_ml", Json::number(self.sigma2_ml))
  m.set("r2", Json::number(self.r2))
  m.set("adj_r2", Json::number(self.adj_r2))
  m.set("log_lik", Json::number(self.log_lik))
  m.set("aic", Json::number(self.aic))
  Json::object(m)
}

///|
/// Serialize `LmDiagnostics` into a structured `Json` object.
pub fn LmDiagnostics::to_json_value(self : LmDiagnostics) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("moran_res_i", Json::number(self.moran_res_i))
  m.set("moran_res_ei", Json::number(self.moran_res_ei))
  m.set("moran_res_vi", Json::number(self.moran_res_vi))
  m.set("moran_res_z", Json::number(self.moran_res_z))
  m.set("moran_res_p", Json::number(self.moran_res_p))
  m.set("lm_error", Json::number(self.lm_error))
  m.set("lm_error_p", Json::number(self.lm_error_p))
  m.set("lm_lag", Json::number(self.lm_lag))
  m.set("lm_lag_p", Json::number(self.lm_lag_p))
  m.set("rlm_error", Json::number(self.rlm_error))
  m.set("rlm_error_p", Json::number(self.rlm_error_p))
  m.set("rlm_lag", Json::number(self.rlm_lag))
  m.set("rlm_lag_p", Json::number(self.rlm_lag_p))
  m.set("sarma", Json::number(self.sarma))
  m.set("sarma_p", Json::number(self.sarma_p))
  m.set("trace_t", Json::number(self.trace_t))
  Json::object(m)
}

///|
/// Serialize `SarResult` into a structured `Json` object.
pub fn SarResult::to_json_value(self : SarResult) -> Json {
  let imp_arr : Array[Json] = []
  for j = 0; j < self.impacts.length(); j = j + 1 {
    let imp = self.impacts[j]
    let im : Map[String, Json] = Map([])
    im.set("feature", Json::string(imp.feature_name))
    im.set("beta", Json::number(imp.beta))
    im.set("direct", Json::number(imp.direct))
    im.set("indirect", Json::number(imp.indirect))
    im.set("total", Json::number(imp.total))
    imp_arr.push(Json::object(im))
  }
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("k", Json::number(self.k.to_double()))
  m.set("feature_names", json_string_array(self.feature_names))
  m.set("rho", Json::number(self.rho))
  m.set("rho_se", Json::number(self.rho_se))
  m.set("rho_z", Json::number(self.rho_z))
  m.set("rho_p", Json::number(self.rho_p))
  m.set("rho_min", Json::number(self.rho_min))
  m.set("rho_max", Json::number(self.rho_max))
  m.set("beta", json_double_array(self.beta))
  m.set("beta_se", json_double_array(self.beta_se))
  m.set("beta_z", json_double_array(self.beta_z))
  m.set("beta_p", json_double_array(self.beta_p))
  m.set("sigma2", Json::number(self.sigma2))
  m.set("log_lik", Json::number(self.log_lik))
  m.set("aic", Json::number(self.aic))
  m.set("pseudo_r2", Json::number(self.pseudo_r2))
  m.set("log_det", Json::number(self.log_det))
  m.set("impacts", Json::array(imp_arr))
  Json::object(m)
}

///|
/// Serialize `SemResult` into a structured `Json` object.
pub fn SemResult::to_json_value(self : SemResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("k", Json::number(self.k.to_double()))
  m.set("feature_names", json_string_array(self.feature_names))
  m.set("lambda", Json::number(self.lambda))
  m.set("lambda_se", Json::number(self.lambda_se))
  m.set("lambda_z", Json::number(self.lambda_z))
  m.set("lambda_p", Json::number(self.lambda_p))
  m.set("lambda_min", Json::number(self.lambda_min))
  m.set("lambda_max", Json::number(self.lambda_max))
  m.set("beta", json_double_array(self.beta))
  m.set("beta_se", json_double_array(self.beta_se))
  m.set("beta_z", json_double_array(self.beta_z))
  m.set("beta_p", json_double_array(self.beta_p))
  m.set("sigma2", Json::number(self.sigma2))
  m.set("log_lik", Json::number(self.log_lik))
  m.set("aic", Json::number(self.aic))
  m.set("pseudo_r2", Json::number(self.pseudo_r2))
  m.set("log_det", Json::number(self.log_det))
  Json::object(m)
}

///|
/// Serialize `GwrResult` into a structured `Json` object.
pub fn GwrResult::to_json_value(self : GwrResult) -> Json {
  let betas_j : Array[Json] = []
  for i = 0; i < self.local_betas.length(); i = i + 1 {
    betas_j.push(json_double_array(self.local_betas[i]))
  }
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("k", Json::number(self.k.to_double()))
  m.set("feature_names", json_string_array(self.feature_names))
  m.set("kernel", Json::string(self.kernel.code()))
  m.set("mode", Json::string(self.mode.code()))
  m.set("bandwidth", Json::number(self.bandwidth))
  m.set("tr_s", Json::number(self.tr_s))
  m.set("tr_sts", Json::number(self.tr_sts))
  m.set("rss", Json::number(self.rss))
  m.set("sigma2", Json::number(self.sigma2))
  m.set("r2", Json::number(self.r2))
  m.set("aicc", Json::number(self.aicc))
  m.set("aic", Json::number(self.aic))
  m.set("local_r2", json_double_array(self.local_r2))
  m.set("local_betas", Json::array(betas_j))
  Json::object(m)
}

///|
/// Serialize `JoinCountsResult` into a structured `Json` object.
pub fn JoinCountsResult::to_json_value(self : JoinCountsResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("n_black", Json::number(self.n_black.to_double()))
  m.set("n_white", Json::number(self.n_white.to_double()))
  m.set("bb", Json::number(self.bb))
  m.set("ww", Json::number(self.ww))
  m.set("bw", Json::number(self.bw))
  m.set("e_bb", Json::number(self.e_bb))
  m.set("v_bb", Json::number(self.v_bb))
  m.set("z_bb", Json::number(self.z_bb))
  m.set("p_bb", Json::number(self.p_bb))
  m.set("e_bw", Json::number(self.e_bw))
  m.set("v_bw", Json::number(self.v_bw))
  m.set("z_bw", Json::number(self.z_bw))
  m.set("p_bw", Json::number(self.p_bw))
  m.set("p_sim_bb", Json::number(self.p_sim_bb))
  m.set("p_sim_bw", Json::number(self.p_sim_bw))
  m.set("total_joins", Json::number(self.total_joins))
  Json::object(m)
}

///|
/// Serialize `GFunctionResult` into a structured `Json` object.
pub fn GFunctionResult::to_json_value(self : GFunctionResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("radii", json_double_array(self.radii))
  m.set("g_observed", json_double_array(self.g_observed))
  m.set("g_csr", json_double_array(self.g_csr))
  Json::object(m)
}

///|
/// Serialize `Kde2DResult` into a structured `Json` object.
pub fn Kde2DResult::to_json_value(self : Kde2DResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("nx", Json::number(self.nx.to_double()))
  m.set("ny", Json::number(self.ny.to_double()))
  m.set("bw_x", Json::number(self.bw_x))
  m.set("bw_y", Json::number(self.bw_y))
  m.set("max_density", Json::number(self.max_density))
  m.set("integral_approx", Json::number(self.integral_approx))
  Json::object(m)
}

///|
/// Serialize `MoranBivariateResult` into a structured `Json` object.
pub fn MoranBivariateResult::to_json_value(self : MoranBivariateResult) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("I", Json::number(self.i_stat))
  m.set("permutations", Json::number(self.permutations.to_double()))
  m.set("EI_sim", Json::number(self.ei_sim))
  m.set("VI_sim", Json::number(self.vi_sim))
  m.set("z_sim", Json::number(self.z_sim))
  m.set("p_sim", Json::number(self.p_sim))
  m.set("s0", Json::number(self.s0))
  Json::object(m)
}

///|
/// Serialize `SdmResult` into a structured `Json` object.
pub fn SdmResult::to_json_value(self : SdmResult) -> Json {
  let imp_arr : Array[Json] = []
  for j = 0; j < self.impacts.length(); j = j + 1 {
    let imp = self.impacts[j]
    let im : Map[String, Json] = Map([])
    im.set("feature", Json::string(imp.feature_name))
    im.set("beta", Json::number(imp.beta))
    im.set("direct", Json::number(imp.direct))
    im.set("indirect", Json::number(imp.indirect))
    im.set("total", Json::number(imp.total))
    imp_arr.push(Json::object(im))
  }
  let m : Map[String, Json] = Map([])
  m.set("n", Json::number(self.n.to_double()))
  m.set("k_x", Json::number(self.k_x.to_double()))
  m.set("feature_names", json_string_array(self.feature_names))
  m.set("rho", Json::number(self.rho))
  m.set("rho_se", Json::number(self.rho_se))
  m.set("rho_z", Json::number(self.rho_z))
  m.set("rho_p", Json::number(self.rho_p))
  m.set("intercept", Json::number(self.intercept))
  m.set("beta", json_double_array(self.beta))
  m.set("theta", json_double_array(self.theta))
  m.set("sigma2", Json::number(self.sigma2))
  m.set("log_lik", Json::number(self.log_lik))
  m.set("aic", Json::number(self.aic))
  m.set("pseudo_r2", Json::number(self.pseudo_r2))
  m.set("log_det", Json::number(self.log_det))
  m.set("impacts", Json::array(imp_arr))
  Json::object(m)
}

///|
/// Serialize `AuditCertificate` into a structured `Json` object.
pub fn AuditCertificate::to_json_value(self : AuditCertificate) -> Json {
  let arr : Array[Json] = []
  for i = 0; i < self.checks.length(); i = i + 1 {
    let c = self.checks[i]
    let cm : Map[String, Json] = Map([])
    cm.set("name", Json::string(c.name))
    cm.set("passed", Json::boolean(c.passed))
    cm.set("measured", Json::number(c.measured))
    cm.set("tolerance", Json::number(c.tolerance))
    cm.set("detail", Json::string(c.detail))
    arr.push(Json::object(cm))
  }
  let m : Map[String, Json] = Map([])
  m.set("scope", Json::string(self.scope))
  m.set("certified", Json::boolean(self.certified))
  m.set("passed_count", Json::number(self.passed_count.to_double()))
  m.set("failed_count", Json::number(self.failed_count.to_double()))
  m.set("checks", Json::array(arr))
  Json::object(m)
}
