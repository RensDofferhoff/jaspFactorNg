# Exploratory Factor Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `exploratoryFactorAnalysis.qml` + `PcaEfa*Options.qml` with Classic numerical parity.

exploratoryFactorAnalysisOptions <- jaspNg::jasp_options(
  variables                      = jaspNg::opt_vars(default = character(0)),
  data_type                      = jaspNg::opt_enum(c("raw", "varianceCovariance"), default = "raw"),
  sample_size                    = jaspNg::opt_int(default = 200L, min = 2L),
  manual_number_of_factors       = jaspNg::opt_int(default = 1L, min = 1L),
  factor_count_method            = jaspNg::opt_enum(c("manual", "parallelAnalysis", "eigenAbove"), default = "manual"),
  eigenvalue_threshold           = jaspNg::opt_number(default = 1.0),
  parallel_analysis_threshold    = jaspNg::opt_enum(c("percentile95", "mean"), default = "percentile95"),
  parallel_analysis_iterations   = jaspNg::opt_int(default = 20L, min = 2L),
  rotation_method                = jaspNg::opt_enum(c("orthogonal", "oblique"), default = "oblique"),
  rotation_method_orthogonal     = jaspNg::opt_enum(c("none", "varimax", "quartimax", "bentlerT", "equamax", "geominT"), default = "none"),
  rotation_method_oblique        = jaspNg::opt_enum(c("promax", "oblimin", "simplimax", "bentlerQ", "biquartimin", "cluster", "geominQ"), default = "promax"),
  base_decomposition_on          = jaspNg::opt_enum(c("correlationMatrix", "covarianceMatrix", "polychoricTetrachoricCorrelationMatrix"), default = "correlationMatrix"),
  na_action                      = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise"),
  factoring_method               = jaspNg::opt_enum(c("minimumResidual", "maximumLikelihood", "principalAxis", "ordinaryLeastSquares", "weightedLeastSquares", "generalizedLeastSquares", "minimumChiSquare", "minimumRank"), default = "minimumResidual"),
  loadings_display_limit         = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
  loading_order                  = jaspNg::opt_enum(c("size", "variables"), default = "size"),
  size                           = jaspNg::opt_any(default = NULL),
  factor_structure               = jaspNg::opt_bool(default = FALSE),
  factor_correlations            = jaspNg::opt_bool(default = FALSE),
  fit_indices                    = jaspNg::opt_bool(default = FALSE),
  residual_matrix                = jaspNg::opt_bool(default = FALSE),
  path_diagram                   = jaspNg::opt_bool(default = FALSE),
  scree_plot                     = jaspNg::opt_bool(default = FALSE),
  scree_plot_parallel_analysis   = jaspNg::opt_bool(default = TRUE),
  kaiser_meyer_olkin_test        = jaspNg::opt_bool(default = FALSE),
  bartlett_test                  = jaspNg::opt_bool(default = FALSE),
  mardia_test                    = jaspNg::opt_bool(default = FALSE),
  anti_image_correlation_matrix  = jaspNg::opt_bool(default = FALSE),
  score_saved_to_data            = jaspNg::opt_bool(default = FALSE),
  score_saved_to_data_prefix     = jaspNg::opt_string(default = "FA"),
  set_seed                       = jaspNg::opt_bool(default = FALSE),
  seed                           = jaspNg::opt_int(default = 1L),
  plot_width                     = jaspNg::opt_int(default = 480L),
  plot_height                    = jaspNg::opt_int(default = 320L)
)

.step_efa_fit <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    df_safe, cov_mat, poly_cor, n_fac, rotate, fm_method, base_decomp, data_type, n_obs) {
  use_cov <- identical(base_decomp, "covarianceMatrix")
  use_poly <- !is.null(poly_cor)
  r_input <- if (use_poly) poly_cor else if (identical(data_type, "varianceCovariance")) cov_mat else df_safe
  cor_arg <- if (use_poly) "cor" else switch(base_decomp,
    correlationMatrix = "cor",
    covarianceMatrix = "cov",
    polychoricTetrachoricCorrelationMatrix = "mixed",
    "cor"
  )

  cov_scale <- 1.0
  if (use_cov && !use_poly) {
    sc <- .rescale_cov_input(r_input, data_type)
    r_input <- sc$input
    cov_scale <- sc$scale
  }

  fit <- tryCatch(
    .with_bimin(rotate, suppressWarnings(
      psych::fa(
        r        = r_input,
        nfactors = as.integer(n_fac),
        rotate   = rotate,
        scores   = if (is.matrix(r_input)) "none" else "regression",
        covar    = use_cov,
        cor      = cor_arg,
        fm       = fm_method,
        n.obs    = as.integer(n_obs)
      )
    )),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    msg <- conditionMessage(fit)
    hint_codes <- c("L-BFGS-B needs finite values of 'fn'", "missing value where TRUE/FALSE needed",
                    "reciprocal condition number = 0", "infinite or missing values in 'x'")
    if (msg %in% hint_codes) {
      jaspNg::jasp_validation_error(sprintf(
        "Estimation failed. Internal error message: %s. Try basing the analysis on a different type of matrix or change the factoring method.",
        msg
      ))
    }
    jaspNg::jasp_validation_error(sprintf("Estimation failed. Internal error message: %s", msg))
  }

  if (cov_scale != 1.0) fit <- .unscale_cov_fit(fit, cov_scale)
  list(fit = fit, scores = fit$scores)
}

#' Exploratory Factor Analysis (`jaspFactorNg`).
#' @export
exploratoryFactorAnalysis <- jaspNg::jasp_analysis(
  "exploratoryFactorAnalysis",
  options = exploratoryFactorAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$variables) < 2L) {
    report$callout(
      id = "hint",
      content = "Assign at least two variables to perform Exploratory Factor Analysis.",
      level = "info",
      title = "Exploratory Factor Analysis"
    )
    return(report)
  }

  prep <- .prepare_pca_efa_data(
    data         = data,
    vars         = opts$variables,
    data_type    = opts$data_type,
    na_action    = opts$na_action,
    sample_size  = opts$sample_size,
    manual_count = if (identical(opts$factor_count_method, "manual")) opts$manual_number_of_factors else NULL,
    count_label  = "factors",
    qml_types    = jaspNg::jasp_qml_type_map(opts, "variables")
  )

  use_poly <- identical(opts$data_type, "raw") &&
    identical(opts$base_decomposition_on, "polychoricTetrachoricCorrelationMatrix") &&
    any(prep$var_types %in% c("ordinal", "nominal"))

  poly_cor <- if (use_poly) .get_poly_cor(prep$df_safe, prep$var_types, prep$amap$display) else NULL
  cor_mat_for_checks <- if (use_poly) {
    poly_cor
  } else if (identical(opts$data_type, "varianceCovariance")) {
    jaspStatsNg::js_cov2cor(prep$cov_mat)
  } else {
    NULL
  }

  need_pa <- identical(opts$factor_count_method, "parallelAnalysis") ||
    (isTRUE(opts$scree_plot) && isTRUE(opts$scree_plot_parallel_analysis))
  pa_res <- if (need_pa) {
    pa_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    pa_n  <- if (!is.null(cor_mat_for_checks)) prep$n_obs else NULL
    .run_parallel_analysis(
      mat_or_df = pa_in,
      fa_method = "fa",
      n_iter    = opts$parallel_analysis_iterations,
      n_obs     = pa_n,
      set_seed  = opts$set_seed,
      seed      = opts$seed
    )
  } else NULL

  n_fac <- switch(opts$factor_count_method,
    parallelAnalysis = max(1L, .pa_suggested_count(pa_res$real_eig, pa_res$thresholds[[opts$parallel_analysis_threshold]])),
    eigenAbove = {
      cm <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else stats::cor(prep$df_safe, use = "pairwise.complete.obs")
      ev <- eigen(cm, symmetric = TRUE, only.values = TRUE)$values
      max(1L, as.integer(sum(ev > opts$eigenvalue_threshold)))
    },
    opts$manual_number_of_factors
  )
  n_fac <- min(as.integer(n_fac), ncol(prep$df_safe))

  rotate <- if (identical(opts$rotation_method, "orthogonal")) {
    opts$rotation_method_orthogonal
  } else {
    opts$rotation_method_oblique
  }

  fm_code <- switch(opts$factoring_method,
    minimumResidual      = "minres",
    maximumLikelihood    = "ml",
    principalAxis        = "pa",
    ordinaryLeastSquares = "ols",
    weightedLeastSquares = "wls",
    generalizedLeastSquares = "gls",
    minimumChiSquare     = "minchi",
    minimumRank          = "minrank"
  )

  fit_out <- .step_efa_fit(
    df_safe     = prep$df_safe,
    cov_mat     = prep$cov_mat,
    poly_cor    = poly_cor,
    n_fac       = n_fac,
    rotate      = rotate,
    fm_method   = fm_code,
    base_decomp = opts$base_decomposition_on,
    data_type   = opts$data_type,
    n_obs       = prep$n_obs
  )
  efa_res <- fit_out$fit

  # 1. Assumption Checks (top, matching Classic order)
  if (isTRUE(opts$kaiser_meyer_olkin_test) || isTRUE(opts$anti_image_correlation_matrix)) {
    kmo_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    kmo_res <- .step_kmo(kmo_in, is_cor = !is.null(cor_mat_for_checks))
    if (isTRUE(opts$kaiser_meyer_olkin_test)) {
      .emit_kmo_table(report, kmo_res, prep$amap)
    }
    if (isTRUE(opts$anti_image_correlation_matrix)) {
      .emit_matrix_table(report, "assumptions/anti_image", "Anti-Image Correlation Matrix",
                         kmo_res$Image, prep$amap$display, lower_tri_only = TRUE)
    }
  }
  if (isTRUE(opts$bartlett_test)) {
    bar_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    bar_n  <- if (!is.null(cor_mat_for_checks)) prep$n_obs else NULL
    bar_res <- .step_bartlett(bar_in, n_obs = bar_n)
    .emit_bartlett_table(report, bar_res)
  }
  if (isTRUE(opts$mardia_test) && identical(opts$data_type, "raw")) {
    mar_res <- .step_mardia(prep$df_safe)
    .emit_mardia_table(report, mar_res, ncol(prep$df_safe))
  }

  # 2. Chi-Squared Test
  gof_fn <- if (!is.null(efa_res$dof) && efa_res$dof < 0) "Degrees of freedom below 0, model is unidentified." else NULL
  report$table(
    id = "goodness_of_fit",
    title = "Chi-Squared Test",
    columns = list(
      jaspNg::jasp_col("model", "", "string"),
      jaspNg::jasp_col("chisq", "Value", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = list(list(
      model = "Model",
      chisq = as.numeric(efa_res$STATISTIC %||% NA_real_),
      df    = as.integer(efa_res$dof %||% NA_integer_),
      p     = as.numeric(efa_res$PVAL %||% NA_real_)
    )),
    footnotes = gof_fn
  )

  # 3. Factor Loadings
  loads_raw <- unclass(stats::loadings(efa_res))
  fac_names <- colnames(loads_raw)
  k <- ncol(loads_raw)
  safe_vars <- rownames(loads_raw)
  disp_vars <- vapply(safe_vars, function(v) jaspNg::jasp_safe_lookup(prep$amap$safe_to_display, v, default = v),
                      character(1L), USE.NAMES = FALSE)

  loads_disp <- loads_raw
  loads_disp[abs(loads_disp) < opts$loadings_display_limit] <- NA_real_

  order_idx <- if (identical(opts$loading_order, "size")) {
    do.call(order, c(as.data.frame(abs(loads_disp)), list(na.last = TRUE, decreasing = TRUE)))
  } else {
    seq_len(nrow(loads_disp))
  }

  l_cols <- list(jaspNg::jasp_col("variable", "", "string"))
  for (i in seq_len(k)) {
    l_cols[[i + 1L]] <- jaspNg::jasp_col(paste0("c", i), fac_names[i], "number")
  }
  l_cols[[k + 2L]] <- jaspNg::jasp_col("uniqueness", "Uniqueness", "number")

  l_rows <- lapply(order_idx, function(ri) {
    r <- list(variable = disp_vars[ri])
    for (ci in seq_len(k)) {
      v <- as.numeric(loads_disp[ri, ci])
      r[[paste0("c", ci)]] <- if (is.finite(v)) v else NULL
    }
    r$uniqueness <- as.numeric(efa_res$uniquenesses[ri])
    r
  })

  rot_fn <- if (identical(opts$rotation_method, "orthogonal") && identical(opts$rotation_method_orthogonal, "none")) {
    "No rotation method applied."
  } else if (k == 1L) {
    "No rotation applied, because there is only one factor."
  } else {
    sprintf("Applied rotation method is %s.", rotate)
  }

  report$table(
    id = "loadings",
    title = if (identical(opts$rotation_method, "oblique")) "Factor Loadings (Pattern Matrix)" else "Factor Loadings",
    columns = l_cols,
    rows = l_rows,
    footnotes = rot_fn
  )

  # 4. Structure Matrix (oblique only)
  if (isTRUE(opts$factor_structure) && identical(opts$rotation_method, "oblique")) {
    struct_mat <- unclass(efa_res$Structure %||% loads_raw)
    struct_disp <- struct_mat
    struct_disp[abs(struct_disp) < opts$loadings_display_limit] <- NA_real_

    s_cols <- list(jaspNg::jasp_col("variable", "", "string"))
    for (i in seq_len(k)) s_cols[[i + 1L]] <- jaspNg::jasp_col(paste0("c", i), fac_names[i], "number")

    s_rows <- lapply(order_idx, function(ri) {
      r <- list(variable = disp_vars[ri])
      for (ci in seq_len(k)) {
        v <- as.numeric(struct_disp[ri, ci])
        r[[paste0("c", ci)]] <- if (is.finite(v)) v else NULL
      }
      r
    })
    s_fn <- if (k == 1L) "No rotation applied, because there is only one factor." else sprintf("Applied rotation method is %s.", opts$rotation_method_oblique)
    report$table(
      id = "structure",
      title = "Factor Loadings (Structure Matrix)",
      columns = s_cols,
      rows = s_rows,
      footnotes = s_fn
    )
  }

  # 5. Factor Characteristics
  eigv <- as.numeric(efa_res$values)
  eigv_init <- as.numeric(efa_res$e.values)
  vacc <- efa_res$Vaccounted
  idx <- seq_len(k)
  tot_eig <- sum(eigv_init)
  rotated <- !identical(rotate, "none")

  e_cols <- list(jaspNg::jasp_col("factor", "", "string"))
  if (rotated) {
    e_cols <- c(e_cols, list(
      jaspNg::jasp_col("eigenvalue_unrotated", "Eigenvalue", "number", overtitle = "Unrotated solution"),
      jaspNg::jasp_col("prop_var_unrotated", "Proportion var.", "number", overtitle = "Unrotated solution"),
      jaspNg::jasp_col("cum_var_unrotated", "Cumulative", "number", overtitle = "Unrotated solution"),
      jaspNg::jasp_col("ss_rotated", "SumSq. Loadings", "number", overtitle = "Rotated solution"),
      jaspNg::jasp_col("prop_var_rotated", "Proportion var.", "number", overtitle = "Rotated solution"),
      jaspNg::jasp_col("cum_var_rotated", "Cumulative", "number", overtitle = "Rotated solution")
    ))
  } else {
    e_cols <- c(e_cols, list(
      jaspNg::jasp_col("eigenvalue_unrotated", "SumSq. Loadings", "number"),
      jaspNg::jasp_col("prop_var_unrotated", "Proportion var.", "number"),
      jaspNg::jasp_col("cum_var_unrotated", "Cumulative", "number")
    ))
  }

  e_rows <- lapply(idx, function(i) {
    row <- list(
      factor               = fac_names[i],
      eigenvalue_unrotated = eigv[i],
      prop_var_unrotated   = eigv[i] / tot_eig,
      cum_var_unrotated    = cumsum(eigv)[i] / tot_eig
    )
    if (rotated) {
      row$ss_rotated <- as.numeric(vacc["SS loadings", i])
      row$prop_var_rotated <- as.numeric(vacc["Proportion Var", i])
      row$cum_var_rotated <- if (k == 1L) as.numeric(vacc["Proportion Var", i]) else as.numeric(vacc["Cumulative Var", i])
    }
    row
  })
  e_fn <- if (identical(opts$rotation_method, "oblique") && k > 1L) {
    "With an oblique rotation, the sums of squared loadings take the factor correlations into account (sum of pattern \u00d7 structure loadings)."
  } else NULL
  report$table(id = "eigen", title = "Factor Characteristics", columns = e_cols, rows = e_rows, footnotes = e_fn)

  # 6. Factor Correlations (oblique only)
  if (isTRUE(opts$factor_correlations) && identical(opts$rotation_method, "oblique")) {
    cors <- if (k == 1L || is.null(efa_res$Phi)) diag(k) else zapsmall(efa_res$Phi)
    c_cols <- list(jaspNg::jasp_col("factor", "", "string"))
    for (i in seq_len(k)) c_cols[[i + 1L]] <- jaspNg::jasp_col(paste0("c", i), fac_names[i], "number")
    c_rows <- lapply(seq_len(k), function(i) {
      r <- list(factor = fac_names[i])
      for (j in seq_len(k)) r[[paste0("c", j)]] <- as.numeric(cors[i, j])
      r
    })
    report$table(id = "correlations", title = "Factor Correlations", columns = c_cols, rows = c_rows)
  }

  # 7. Additional Fit Indices
  if (isTRUE(opts$fit_indices)) {
    phi <- if (is.null(efa_res$Phi)) diag(k) else efa_res$Phi
    impl <- loads_raw %*% phi %*% t(loads_raw) + diag(diag(efa_res$residual))
    cmat_data <- efa_res$r
    lobs <- cmat_data[!lower.tri(cmat_data)]
    limp <- impl[!lower.tri(impl)]
    srmr <- sqrt(mean((limp - lobs)^2))

    d0 <- (efa_res$null.chisq %||% NA_real_) - (efa_res$null.dof %||% NA_real_)
    dmod <- (efa_res$STATISTIC %||% NA_real_) - (efa_res$dof %||% NA_real_)
    cfi <- if (is.finite(d0) && is.finite(dmod) && max(d0, dmod, 0) > 0) 1 - (max(dmod, 0) / max(d0, dmod, 0)) else NA_real_

    rmsea_v  <- if (length(efa_res$RMSEA) >= 1L) as.numeric(efa_res$RMSEA[1L]) else NA_real_
    rmsea_lo <- if (length(efa_res$RMSEA) >= 2L) as.numeric(efa_res$RMSEA[2L]) else NA_real_
    rmsea_hi <- if (length(efa_res$RMSEA) >= 3L) as.numeric(efa_res$RMSEA[3L]) else NA_real_

    report$table(
      id = "fit",
      title = "Additional fit indices",
      columns = list(
        jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("p", "p", "pvalue"),
        jaspNg::jasp_col("rmsea", "RMSEA", "number"),
        jaspNg::jasp_col("rmsea_lo", "Lower", "number", overtitle = "RMSEA 90% CI"),
        jaspNg::jasp_col("rmsea_hi", "Upper", "number", overtitle = "RMSEA 90% CI"),
        jaspNg::jasp_col("srmr", "SRMR", "number"),
        jaspNg::jasp_col("tli", "TLI", "number"),
        jaspNg::jasp_col("cfi", "CFI", "number"),
        jaspNg::jasp_col("bic", "BIC", "number")
      ),
      rows = list(list(
        chisq    = as.numeric(efa_res$STATISTIC %||% NA_real_),
        df       = as.integer(efa_res$dof %||% NA_integer_),
        p        = as.numeric(efa_res$PVAL %||% NA_real_),
        rmsea    = rmsea_v,
        rmsea_lo = rmsea_lo,
        rmsea_hi = rmsea_hi,
        srmr     = srmr,
        tli      = as.numeric(efa_res$TLI %||% NA_real_),
        cfi      = cfi,
        bic      = as.numeric(efa_res$BIC %||% NA_real_)
      ))
    )
  }

  # 8. Residual Matrix
  if (isTRUE(opts$residual_matrix)) {
    .emit_matrix_table(report, "residual", "Residual Matrix", efa_res$residual, prep$amap$display)
  }

  # 9. Plots
  if (isTRUE(opts$scree_plot)) {
    thr_key <- opts$parallel_analysis_threshold
    sim_thr <- if (!is.null(pa_res)) pa_res$thresholds[[thr_key]] else NULL
    sim_lbl <- if (identical(thr_key, "mean")) "Simulated data (mean)" else "Simulated data (95th percentile)"
    sc_spec <- .plot_scree(
      real_eigs = eigv,
      sim_eigs  = if (isTRUE(opts$scree_plot_parallel_analysis)) sim_thr else NULL,
      sim_label = sim_lbl,
      threshold = opts$eigenvalue_threshold,
      x_label   = "Factor",
      width     = opts$plot_width,
      height    = opts$plot_height
    )
    if (!is.null(sc_spec)) report$plot("plots/scree", "Scree Plot", sc_spec, width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$path_diagram)) {
    fcor <- if (k > 1L && !is.null(efa_res$Phi)) efa_res$Phi else NULL
    p_h <- max(320L, as.integer(round(1 + 299 * (length(disp_vars) / 5))))
    path_spec <- .plot_path_diagram(
      loadings_mat     = loads_raw,
      factor_labels    = fac_names,
      indicator_labels = disp_vars,
      factor_cor       = fcor,
      resid_var        = as.numeric(efa_res$uniquenesses),
      cutoff           = opts$loadings_display_limit,
      show_params      = TRUE,
      show_variances   = TRUE,
      rotated          = TRUE,
      width            = 540L,
      height           = p_h
    )
    if (!is.null(path_spec)) report$plot("plots/path", "Path Diagram", path_spec, width = 540L, height = p_h)
  }

  # 10. Save factor scores to dataset
  if (isTRUE(opts$score_saved_to_data) && identical(opts$data_type, "raw")) {
    scores_mat <- fit_out$scores %||% .step_factor_scores(prep$df_safe, efa_res)
    if (!is.null(scores_mat)) {
      .emit_scores_output_columns(
        report        = report,
        scores_mat    = scores_mat,
        prefix        = opts$score_saved_to_data_prefix,
        col_suffixes  = as.character(seq_len(ncol(scores_mat))),
        complete_mask = prep$complete_mask,
        nrow_all      = prep$nrow_all,
        data          = data,
        key_prefix    = "fa_score"
      )
    }
  }

  report
}
