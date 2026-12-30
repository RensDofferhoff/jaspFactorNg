# Number of Factors/Components analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `numberOfFactors.qml` with Classic numerical parity.

numberOfFactorsOptions <- jaspNg::jasp_options(
  variables                     = jaspNg::opt_vars(default = character(0)),
  data_type                     = jaspNg::opt_enum(c("raw", "varianceCovariance"), default = "raw"),
  sample_size                   = jaspNg::opt_int(default = 200L, min = 2L),
  eigenvalue_method             = jaspNg::opt_enum(c("principalComponents", "factors"), default = "principalComponents"),
  eigenvalue_threshold          = jaspNg::opt_number(default = 1.0),
  parallel_analysis_threshold   = jaspNg::opt_enum(c("percentile95", "mean"), default = "percentile95"),
  parallel_analysis_iterations  = jaspNg::opt_int(default = 20L, min = 2L),
  set_seed                      = jaspNg::opt_bool(default = FALSE),
  seed                          = jaspNg::opt_int(default = 1L),
  correlation_matrix            = jaspNg::opt_enum(c("pearson", "polychoricTetrachoric"), default = "pearson"),
  na_action                     = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise"),
  parallel_analysis_table       = jaspNg::opt_bool(default = TRUE),
  map_table                     = jaspNg::opt_bool(default = FALSE),
  scree_plot                    = jaspNg::opt_bool(default = TRUE),
  scree_plot_parallel_analysis  = jaspNg::opt_bool(default = TRUE),
  plot_width                    = jaspNg::opt_int(default = 480L),
  plot_height                   = jaspNg::opt_int(default = 320L)
)

.nof_map_values <- function(cor_mat) {
  p <- ncol(cor_mat)
  eig <- eigen(cor_mat, symmetric = TRUE)
  loadings <- eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), nrow = p)
  map_vals <- rep(NA_real_, p)

  for (m in seq_len(p) - 1L) {
    partial_cov <- if (m == 0L) cor_mat else cor_mat - tcrossprod(loadings[, seq_len(m), drop = FALSE])
    d <- diag(partial_cov)
    if (any(d <= 0)) next
    partial_cor <- partial_cov / sqrt(outer(d, d))
    diag(partial_cor) <- 0
    map_vals[m + 1L] <- sum(partial_cor^2) / (p * (p - 1))
  }
  map_vals
}

.step_nof_cor_and_map <- jaspNg::jasp_step(cache = "auto") %jasp% function(cor_mat) {
  map_vals <- .nof_map_values(cor_mat)
  list(
    cor_mat       = cor_mat,
    map_values    = map_vals,
    map_suggested = as.integer(which.min(map_vals) - 1L)
  )
}

#' Number of Factors/Components analysis (`jaspFactorNg`).
#' @export
numberOfFactors <- jaspNg::jasp_analysis(
  "numberOfFactors",
  options = numberOfFactorsOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$variables) < 2L) {
    report$callout(
      id = "hint",
      content = "Assign at least two variables to determine the suggested number of factors or components.",
      level = "info",
      title = "Number of Factors/Components"
    )
    return(report)
  }

  prep <- .prepare_pca_efa_data(
    data        = data,
    vars        = opts$variables,
    data_type   = opts$data_type,
    na_action   = opts$na_action,
    sample_size = opts$sample_size,
    qml_types   = jaspNg::jasp_qml_type_map(opts, "variables")
  )

  use_poly <- identical(opts$data_type, "raw") &&
    identical(opts$correlation_matrix, "polychoricTetrachoric") &&
    any(prep$var_types %in% c("ordinal", "nominal"))

  cor_mat <- if (use_poly) {
    .get_poly_cor(prep$df_safe, prep$var_types, prep$amap$display)
  } else if (identical(opts$data_type, "varianceCovariance")) {
    jaspStatsNg::js_cov2cor(prep$cov_mat)
  } else {
    stats::cor(prep$df_safe, use = "pairwise.complete.obs")
  }

  fa_method <- if (identical(opts$eigenvalue_method, "principalComponents")) "pc" else "fa"
  pa_input <- if (use_poly || identical(opts$data_type, "varianceCovariance")) cor_mat else prep$df_safe
  pa_nobs  <- if (use_poly || identical(opts$data_type, "varianceCovariance")) prep$n_obs else NULL

  pa_res <- .run_parallel_analysis(
    mat_or_df = pa_input,
    fa_method = fa_method,
    n_iter    = opts$parallel_analysis_iterations,
    n_obs     = pa_nobs,
    set_seed  = opts$set_seed,
    seed      = opts$seed
  )
  map_res <- .step_nof_cor_and_map(cor_mat)

  pc_based <- identical(opts$eigenvalue_method, "principalComponents")
  real_eig <- pa_res$real_eig
  thr_key  <- opts$parallel_analysis_threshold
  sim_thr  <- pa_res$thresholds[[thr_key]]
  pa_count <- .pa_suggested_count(real_eig, sim_thr)
  eig_count <- as.integer(sum(real_eig > opts$eigenvalue_threshold))
  thr_text <- if (identical(thr_key, "mean")) "mean" else "95th percentile"
  eig_type <- if (pc_based) "principal component" else "factor"

  # 1. Summary table
  sum_rows <- list(
    list(method = if (pc_based) "Parallel analysis (PC-based)" else "Parallel analysis (FA-based)", n = pa_count),
    list(method = sprintf("Eigenvalue criterion (above %s)", opts$eigenvalue_threshold), n = eig_count),
    list(method = "Velicer's MAP", n = map_res$map_suggested)
  )
  report$table(
    id = "summary",
    title = "Suggested Number of Factors/Components",
    columns = list(
      jaspNg::jasp_col("method", "Method", "string"),
      jaspNg::jasp_col("n", "Suggested number", "int")
    ),
    rows = sum_rows,
    footnotes = c(
      sprintf("Parallel analysis compares against the %s of the simulated eigenvalues.", thr_text),
      sprintf("Eigenvalue criterion based on %s eigenvalues.", eig_type)
    )
  )

  # 2. Parallel analysis table
  if (isTRUE(opts$parallel_analysis_table)) {
    row_prefix <- if (pc_based) "Component" else "Factor"
    eig_title  <- if (pc_based) "Real data component eigenvalues" else "Real data factor eigenvalues"
    sim_title  <- if (identical(thr_key, "mean")) "Simulated data mean eigenvalues" else "Simulated data 95th percentile eigenvalues"

    pa_rows <- lapply(seq_along(real_eig), function(i) {
      retained <- i <= pa_count
      list(
        col  = if (retained) sprintf("%s %d*", row_prefix, i) else sprintf("%s %d", row_prefix, i),
        val1 = as.numeric(real_eig[i]),
        val2 = as.numeric(sim_thr[i])
      )
    })
    report$table(
      id = "parallel",
      title = "Parallel Analysis",
      columns = list(
        jaspNg::jasp_col("col", "", "string"),
        jaspNg::jasp_col("val1", eig_title, "number"),
        jaspNg::jasp_col("val2", sim_title, "number")
      ),
      rows = pa_rows,
      footnotes = sprintf(
        "'*' = %s should be retained, as its eigenvalue exceeds the %s of the simulated eigenvalues; counting stops at the first eigenvalue that does not. Results from %s-based parallel analysis.",
        row_prefix, thr_text, if (pc_based) "PC" else "FA"
      )
    )
  }

  # 3. Velicer's MAP table
  if (isTRUE(opts$map_table)) {
    m_vals <- map_res$map_values
    sug <- map_res$map_suggested
    map_rows <- lapply(seq_along(m_vals), function(i) {
      m <- i - 1L
      list(
        col = if (m == sug) paste0(m, "*") else as.character(m),
        val = as.numeric(m_vals[i])
      )
    })
    report$table(
      id = "map",
      title = "Velicer's Minimum Average Partial (MAP)",
      columns = list(
        jaspNg::jasp_col("col", "Components partialled out", "string"),
        jaspNg::jasp_col("val", "Average squared partial correlation", "number")
      ),
      rows = map_rows,
      footnotes = "'*' = number of components suggested for retention, i.e., with the lowest average squared partial correlation. MAP is always based on principal components."
    )
  }

  # 4. Scree plot
  if (isTRUE(opts$scree_plot)) {
    sim_label <- if (identical(thr_key, "mean")) "Simulated data (mean)" else "Simulated data (95th percentile)"
    spec <- .plot_scree(
      real_eigs = real_eig,
      sim_eigs  = if (isTRUE(opts$scree_plot_parallel_analysis)) sim_thr else NULL,
      sim_label = sim_label,
      threshold = opts$eigenvalue_threshold,
      x_label   = if (pc_based) "Component" else "Factor",
      width     = opts$plot_width,
      height    = opts$plot_height
    )
    if (!is.null(spec)) {
      report$plot("plots/scree", "Scree Plot", spec, width = opts$plot_width, height = opts$plot_height)
    }
  }

  report
}
