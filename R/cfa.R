# Confirmatory Factor Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `confirmatoryFactorAnalysis.qml` with Classic numerical parity.

CfaFactorItemSchema <- jaspNg::jasp_options(
  name       = jaspNg::opt_string(default = ""),
  title      = jaspNg::opt_string(default = ""),
  indicators = jaspNg::opt_vars(default = character(0))
)

confirmatoryFactorAnalysisOptions <- jaspNg::jasp_options(
  factors                                = jaspNg::opt_list(default = list(), item_schema = CfaFactorItemSchema),
  data_type                              = jaspNg::opt_enum(c("raw", "varianceCovariance"), default = "raw"),
  sample_size                            = jaspNg::opt_int(default = 200L, min = 2L),
  available_factors                      = jaspNg::opt_any(default = NULL),
  second_order                           = jaspNg::opt_vars(default = character(0)),
  mean_structure                         = jaspNg::opt_bool(default = FALSE),
  mean_structure_intercept_fixed_to_zero = jaspNg::opt_enum(c("latent", "manifest", "meanManifest"), default = "latent"),
  factors_uncorrelated                   = jaspNg::opt_bool(default = FALSE),
  exogenous_covariates_fixed             = jaspNg::opt_bool(default = TRUE),
  model_identification                   = jaspNg::opt_enum(c("markerVariable", "factorVariance", "effectsCoding"), default = "markerVariable"),
  residuals_covarying                    = jaspNg::opt_list(default = list()),
  group                                  = jaspNg::opt_var(default = NULL),
  invariance_testing                     = jaspNg::opt_enum(c("configural", "metric", "scalar", "strict", "structural", ""), default = "configural"),
  fit_measures                           = jaspNg::opt_bool(default = FALSE),
  kaiser_meyer_olkin_test                = jaspNg::opt_bool(default = FALSE),
  bartlett_test                          = jaspNg::opt_bool(default = FALSE),
  r_squared                              = jaspNg::opt_bool(default = FALSE),
  average_variance_extracted             = jaspNg::opt_bool(default = FALSE),
  heterotrait_monotrait_ratio            = jaspNg::opt_bool(default = FALSE),
  reliability                            = jaspNg::opt_bool(default = FALSE),
  implied_covariance_matrix              = jaspNg::opt_bool(default = FALSE),
  residual_covariance_matrix             = jaspNg::opt_bool(default = FALSE),
  modification_indices                   = jaspNg::opt_bool(default = FALSE),
  modification_indices_cutoff            = jaspNg::opt_number(default = 3.84, min = 0.0),
  lavaan_syntax                          = jaspNg::opt_bool(default = FALSE),
  misfit_plot                            = jaspNg::opt_bool(default = FALSE),
  path_plot                              = jaspNg::opt_bool(default = FALSE),
  path_plot_parameter                    = jaspNg::opt_bool(default = FALSE),
  path_plot_standardized                 = jaspNg::opt_bool(default = FALSE),
  path_plot_font_size                    = jaspNg::opt_number(default = 0.9, min = 0.1, max = 10.0),
  path_plot_mean                         = jaspNg::opt_bool(default = FALSE),
  path_plot_variance                     = jaspNg::opt_bool(default = TRUE),
  path_plot_rotated                      = jaspNg::opt_bool(default = FALSE),
  package_mimiced                        = jaspNg::opt_enum(c("lavaan", "mplus", "eqs"), default = "lavaan"),
  estimator                              = jaspNg::opt_enum(c(
    "default", "ml", "ML", "gls", "GLS", "wls", "WLS", "uls", "ULS",
    "dwls", "DWLS", "dls", "DLS", "pml", "PML", "mlm", "MLM",
    "mlmv", "MLMV", "mlmvs", "MLMVS", "mlf", "MLF", "mlr", "MLR",
    "wlsm", "WLSM", "wlsmv", "WLSMV", "ulsm", "ULSM", "ulsmv", "ULSMV"
  ), default = "default"),
  se_type                                = jaspNg::opt_enum(c("default", "standard", "robust", "bootstrap"), default = "default"),
  bootstrap_samples                      = jaspNg::opt_int(default = 1000L, min = 10L),
  ci_level                               = jaspNg::opt_ci(default = 0.95),
  na_action                              = jaspNg::opt_enum(c("fiml", "listwise", "pairwise", "twoStage", "robustTwoStage"), default = "fiml"),
  standardized                           = jaspNg::opt_enum(c("none", "latentVariables", "all", "noExogenousCovariates"), default = "none"),
  factor_score_saved_to_data             = jaspNg::opt_bool(default = FALSE),
  factor_score_saved_to_data_prefix      = jaspNg::opt_string(default = "FS"),
  manifest_intercepts_fixed_to_zero      = jaspNg::opt_bool(default = FALSE),
  latent_intercepts_fixed_to_zero        = jaspNg::opt_bool(default = TRUE),
  residual_single_indicator_omitted      = jaspNg::opt_bool(default = TRUE),
  residual_variances                     = jaspNg::opt_bool(default = TRUE),
  exogenous_latents_correlated           = jaspNg::opt_bool(default = TRUE),
  thresholds                             = jaspNg::opt_bool(default = TRUE),
  scaling_parameter                      = jaspNg::opt_bool(default = TRUE),
  dependent_variables_correlated         = jaspNg::opt_bool(default = TRUE),
  set_seed                               = jaspNg::opt_bool(default = FALSE),
  seed                                   = jaspNg::opt_int(default = 1L),
  plot_width                             = jaspNg::opt_int(default = 640L),
  plot_height                            = jaspNg::opt_int(default = 320L)
)

.cfa_parse_factors <- function(raw_factors) {
  val <- jaspNg::jasp_unwrap_qml(raw_factors)
  if (!is.list(val) || length(val) == 0L) return(list())
  out <- list()
  for (i in seq_along(val)) {
    f <- val[[i]]
    if (!is.list(f)) next
    indics <- as.character(unlist(jaspNg::jasp_unwrap_qml_recursive(f$indicators), use.names = FALSE))
    indics <- indics[!is.na(indics) & nzchar(indics)]
    if (length(indics) == 0L) next
    nm <- jaspNg::jasp_cell_str(jaspNg::jasp_unwrap_scalar(f$name), default = paste0("Factor", i))
    tt <- jaspNg::jasp_cell_str(jaspNg::jasp_unwrap_scalar(f$title), default = nm)
    tmap <- if (inherits(f, "jasp_options")) jaspNg::jasp_qml_type_map(f, "indicators") else character(0)
    out[[length(out) + 1L]] <- list(name = nm, title = tt, indicators = indics, types = tmap)
  }
  out
}

.cfa_parse_rescov <- function(raw_rc, all_indics, data) {
  val <- jaspNg::jasp_unwrap_qml(raw_rc)
  if (!is.list(val) || length(val) == 0L) return(list(ready = TRUE, pairs = list()))
  disp_map <- stats::setNames(all_indics, vapply(all_indics, function(c) .disp_name(data, c), character(1L)))
  pairs <- list()
  for (el in val) {
    raw_pair <- if (is.list(el) && !is.null(el$variable)) el$variable else el
    pair <- as.character(unlist(jaspNg::jasp_unwrap_qml_recursive(raw_pair), use.names = FALSE))
    pair <- pair[!is.na(pair) & nzchar(pair)]
    if (length(pair) == 0L) next
    if (length(pair) < 2L) return(list(ready = FALSE, pairs = list()))
    pairs[[length(pairs) + 1L]] <- vapply(pair[1:2], function(p) {
      if (p %in% all_indics) return(p)
      dp <- .disp_name(data, p)
      if (dp %in% names(disp_map)) disp_map[[dp]] else p
    }, character(1L), USE.NAMES = FALSE)
  }
  list(ready = TRUE, pairs = pairs)
}

.cfa_invariance_vec <- function(inv) {
  switch(as.character(inv %||% ""),
    configural = "",
    metric     = "loadings",
    scalar     = c("loadings", "intercepts", "thresholds"),
    strict     = c("loadings", "intercepts", "thresholds", "residuals", "residual.covariances"),
    structural = c("loadings", "intercepts", "thresholds", "residuals", "residual.covariances",
                   "means", "lv.variances", "lv.covariances"),
    ""
  )
}

.cfa_build_syntax <- function(factors, so_safe, rescov_pairs, amap, fac_safe, fac_titles,
                              has_group = FALSE, inv = "configural", n_groups = 1L) {
  is_cfg <- isTRUE(has_group) && identical(inv, "configural") && n_groups >= 1L
  fmt_rhs <- function(lbl_prefix, vars, grouped = is_cfg) {
    if (!grouped) return(paste(paste0(sprintf("%s_%d", lbl_prefix, seq_along(vars)), "*", vars), collapse = " + "))
    paste(vapply(seq_along(vars), function(j) {
      gl <- paste0(lbl_prefix, "_", j, "_", seq_len(n_groups), collapse = ",")
      sprintf("c(%s)*%s", gl, vars[j])
    }, character(1L)), collapse = " + ")
  }

  fo_safe <- fo_simp <- fo_disp <- character(length(factors))
  for (i in seq_along(factors)) {
    inds <- factors[[i]]$indicators
    s_inds <- unname(amap$token_to_safe[inds])
    d_inds <- unname(amap$token_to_disp[inds])
    pref <- paste0("lambda_", i)
    fo_safe[i] <- paste0(fac_safe[i], " =~ ", fmt_rhs(pref, s_inds))
    fo_simp[i] <- paste0(fac_safe[i], " =~ ", fmt_rhs(pref, s_inds, grouped = FALSE))
    fo_disp[i] <- paste0(fac_titles[i], " =~ ", fmt_rhs(pref, d_inds))
  }

  blocks_safe <- paste(c("# Factors", fo_safe), collapse = "\n")
  blocks_disp <- paste(c("# Factors", fo_disp), collapse = "\n")

  if (length(so_safe) > 0L) {
    so_titles <- vapply(so_safe, function(sf) {
      idx <- match(sf, fac_safe)
      if (!is.na(idx)) fac_titles[idx] else sf
    }, character(1L))
    blocks_safe <- c(blocks_safe, paste(c("# Second-order factor", paste0("SO1 =~ ", fmt_rhs("gamma_1", so_safe))), collapse = "\n"))
    blocks_disp <- c(blocks_disp, paste(c("# Second-order factor", paste0("SecondOrder =~ ", fmt_rhs("gamma_1", so_titles))), collapse = "\n"))
  }

  rc_safe <- character(0); rc_disp <- character(0)
  for (pr in rescov_pairs) {
    s1 <- amap$token_to_safe[[pr[1L]]]; s2 <- amap$token_to_safe[[pr[2L]]]
    if (!is.null(s1) && !is.null(s2)) {
      rc_safe <- c(rc_safe, paste(s1, "~~", s2))
      rc_disp <- c(rc_disp, paste(amap$token_to_disp[[pr[1L]]], "~~", amap$token_to_disp[[pr[2L]]]))
    }
  }
  if (length(rc_safe) > 0L) {
    blocks_safe <- c(blocks_safe, paste(c("# Residual covariances", rc_safe), collapse = "\n"))
    blocks_disp <- c(blocks_disp, paste(c("# Residual covariances", rc_disp), collapse = "\n"))
  }

  list(
    model        = paste(blocks_safe, collapse = "\n\n"),
    simple_model = paste(c("# Factors", fo_simp), collapse = "\n"),
    display      = paste(blocks_disp, collapse = "\n\n")
  )
}

.step_cfa_fit <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    mod_safe, df_safe, samp_cov, sample_size, data_type,
    grp_col, inv_testing, mean_structure, mean_fixed, model_id,
    factors_uncorr, mimic, estimator, se_type, na_action) {

  has_grp <- !is.null(grp_col) && nzchar(grp_col)
  geq <- if (has_grp) .cfa_invariance_vec(inv_testing) else ""
  eff_est <- if (identical(tolower(estimator), "default")) "default" else toupper(estimator)
  eff_se <- if (identical(se_type, "robust")) "robust.sem" else se_type

  if (identical(data_type, "raw")) {
    eff_miss <- if (anyNA(df_safe)) {
      switch(na_action, twoStage = "two.stage", robustTwoStage = "robust.two.stage", na_action)
    } else "listwise"
    dt_arg <- df_safe; cov_arg <- NULL; n_arg <- NULL
  } else {
    eff_miss <- "listwise"; dt_arg <- NULL; cov_arg <- samp_cov; n_arg <- as.integer(sample_size)
  }

  ordered_in_df <- !is.null(dt_arg) && any(vapply(dt_arg, is.ordered, logical(1L)))
  mean_eff <- isTRUE(mean_structure) || ordered_in_df ||
    any(geq %in% c("intercepts", "means")) ||
    (eff_miss %in% c("fiml", "two.stage", "robust.two.stage"))

  int_ov   <- mean_eff && (mean_fixed %in% c("latent", "meanManifest"))
  int_lv   <- mean_eff && (mean_fixed %in% c("manifest", "meanManifest"))
  eff_code <- if (identical(model_id, "effectsCoding")) TRUE else if (mean_eff && identical(mean_fixed, "meanManifest")) "intercepts" else FALSE

  fit <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      lavaan::lavaan(
        model = mod_safe, data = dt_arg, sample.cov = cov_arg, sample.nobs = n_arg,
        group = if (has_grp) grp_col else NULL, group.equal = geq,
        meanstructure = mean_eff, se = eff_se,
        std.lv = identical(model_id, "factorVariance"),
        auto.fix.first = identical(model_id, "markerVariable"),
        orthogonal = isTRUE(factors_uncorr),
        int.ov.free = int_ov, int.lv.free = int_lv, effect.coding = eff_code,
        auto.fix.single = TRUE, auto.var = TRUE, auto.cov.lv.x = TRUE,
        auto.th = TRUE, auto.delta = TRUE, auto.cov.y = TRUE,
        mimic = mimic, estimator = eff_est, missing = eff_miss
      ),
      quiet = TRUE, suppress_warnings = TRUE
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    if (!(eff_est %in% c("default", "ML")) && identical(na_action, "fiml")) {
      jaspNg::jasp_validation_error("FIML missing data handling is only available with ML-type estimators.")
    }
    if (identical(eff_est, "GLS") && identical(se_type, "robust")) {
      jaspNg::jasp_validation_error("Robust standard errors are not available with the GLS estimator.")
    }
    jaspNg::jasp_validation_error(sprintf("The model could not be estimated. Error message: %s", conditionMessage(fit)))
  }

  post_ok <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(lavaan::lavInspect(fit, "post.check"), quiet = TRUE, suppress_warnings = TRUE),
    error = function(e) TRUE
  )
  if (!isTRUE(post_ok)) {
    jaspNg::jasp_validation_error("The fitted CFA model is not admissible (e.g., negative variance or non-positive definite covariance matrix).")
  }
  if (!isTRUE(fit@optim$converged)) {
    jaspNg::jasp_validation_error("The model could not be estimated due to nonconvergence.")
  }
  fm_df <- jaspNg::jasp_with_sandbox_guards(as.numeric(lavaan::fitmeasures(fit, "df")), quiet = TRUE, suppress_warnings = TRUE)
  if (is.finite(fm_df) && fm_df < 0) {
    jaspNg::jasp_validation_error("The model could not be estimated: no degrees of freedom left.")
  }
  fit
}

.cfa_bootstrap_impl <- function(fit, bootstrap_samples, standardized, seed = NULL) {
  iseed <- if (!is.null(seed)) as.integer(seed) else NULL
  use_std <- !identical(standardized, "none")
  std_type <- switch(standardized, all = "std.all", latentVariables = "std.lv",
                     noExogenousCovariates = "std.nox", "std.all")
  boot_fun <- if (!use_std) {
    function(lav_obj) { jaspNg::jasp_check_cancelled(); lavaan::coef(lav_obj) }
  } else {
    function(lav_obj) {
      jaspNg::jasp_check_cancelled()
      suppressWarnings(lavaan::standardizedSolution(lav_obj, type = std_type))$est.std
    }
  }
  boot_res <- jaspNg::jasp_with_optional_seed(
    !is.null(iseed), iseed,
    tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        lavaan::bootstrapLavaan(object = fit, R = as.integer(bootstrap_samples),
                                FUN = boot_fun, iseed = iseed, type = "nonparametric"),
        single_core = TRUE, null_device = TRUE, quiet = TRUE, suppress_warnings = TRUE
      ),
      error = function(e) e
    )
  )
  if (inherits(boot_res, "error")) {
    jaspNg::jasp_validation_error(sprintf("Bootstrap estimation failed: %s", conditionMessage(boot_res)))
  }
  err_id <- attr(boot_res, "error.idx")
  if (length(err_id) > 0L) boot_res <- boot_res[-err_id, , drop = FALSE]
  fit@boot <- list(coef = boot_res)
  fit@Options$se <- "bootstrap"
  free_pars <- which(fit@ParTable$free != 0L)
  if (!use_std) {
    fit@ParTable$se[free_pars] <- apply(boot_res, 2L, stats::sd)
  } else {
    p_boot <- ncol(boot_res)
    fit@ParTable$se[seq_len(p_boot)] <- apply(boot_res, 2L, stats::sd)
    fit@boot$coef <- boot_res[, free_pars, drop = FALSE]
    std_sol <- jaspNg::jasp_with_sandbox_guards(
      lavaan::standardizedSolution(fit, type = std_type), quiet = TRUE, suppress_warnings = TRUE
    )
    fit@ParTable$est[seq_len(p_boot)] <- std_sol$est.std
  }
  fit
}

.step_cfa_bootstrap <- jaspNg::jasp_step(cache = "always") %jasp% function(
    lav, bootstrap_samples, standardized, seed = 1L) {
  .cfa_bootstrap_impl(lav, bootstrap_samples = bootstrap_samples, standardized = standardized, seed = seed)
}

.step_cfa_modindices <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(jaspNg::jasp_with_sandbox_guards(lavaan::modindices(lav), quiet = TRUE, suppress_warnings = TRUE),
           error = function(e) e)
}

.step_cfa_ave <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(jaspNg::jasp_with_sandbox_guards(semTools::AVE(lav), quiet = TRUE, suppress_warnings = TRUE),
           error = function(e) e)
}

.step_cfa_htmt <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lav, htmt_mod, group_name = NULL, samp_cov = NULL) {
  ord_vars <- lavaan::lavNames(lav, "ov.ord")
  miss_mode <- lav@Options[["missing"]]
  if (!is.null(group_name)) {
    dl <- lavaan::lavInspect(lav, "data")
    gi <- match(group_name, names(dl))
    dg <- as.data.frame(dl[[group_name]])
    colnames(dg) <- lav@Data@ov.names[[gi]]
    d_ht <- dg; sc_ht <- NULL
  } else if (is.null(samp_cov)) {
    d_ht <- as.data.frame(lavaan::lavInspect(lav, "data"))
    colnames(d_ht) <- lav@Data@ov.names[[1L]]
    sc_ht <- NULL
  } else {
    d_ht <- NULL; sc_ht <- samp_cov
    colnames(sc_ht) <- rownames(sc_ht) <- lav@Data@ov.names[[1L]]
  }
  tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      semTools::htmt(model = htmt_mod, data = d_ht, sample.cov = sc_ht, missing = miss_mode, ordered = ord_vars),
      quiet = TRUE, suppress_warnings = TRUE
    ),
    error = function(e) NULL
  )
}

.step_cfa_reliability <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav, latents_safe) {
  tryCatch(.cfa_reliability_coeffs(lav, latents_safe), error = function(e) e)
}

.step_cfa_predict <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(jaspNg::jasp_with_sandbox_guards(lavaan::lavPredict(lav), quiet = TRUE, suppress_warnings = TRUE),
           error = function(e) NULL)
}

.cfa_reliability_coeffs <- function(fit, latents_safe) {
  pt <- lavaan::parTable(fit)
  loads <- pt[pt$op == "=~" & pt$block == 1L, , drop = FALSE]
  indics <- stats::setNames(lapply(latents_safe, function(f) loads$rhs[loads$lhs == f]), latents_safe)
  so_facs <- loads$rhs[loads$lhs == "SO1"]

  comps <- c(latents_safe, if (length(latents_safe) > 1L) "total", if (length(so_facs) > 0L) "SO1")
  empty_rel <- matrix(NA_real_, nrow = lavaan::lavInspect(fit, "ngroups"), ncol = length(comps), dimnames = list(NULL, comps))
  fill_mat <- function(vals) {
    out <- empty_rel
    if (is.null(vals)) return(out)
    vl <- if (is.data.frame(vals)) as.list(vals[setdiff(names(vals), "group")]) else as.list(vals)
    for (cc in intersect(comps, names(vl))) out[, cc] <- as.numeric(vl[[cc]])
    out
  }

  multi <- latents_safe[lengths(indics) > 1L]
  comp_indics <- indics[multi]
  true_list <- stats::setNames(as.list(multi), multi)
  if (length(latents_safe) > 1L) {
    comp_indics[["total"]] <- unique(unlist(indics, use.names = FALSE))
    true_list[["total"]] <- latents_safe
  }
  W_str <- function(cs) paste0(cs, " <~ ", vapply(comp_indics[cs], paste, "", collapse = " + "), collapse = "\n")
  alpha_comps <- names(comp_indics)
  if (length(so_facs) > 0L) {
    comp_indics[["SO1"]] <- unique(unlist(indics[so_facs], use.names = FALSE))
    true_list[["SO1"]] <- "SO1"
  }

  omega <- jaspNg::jasp_with_sandbox_guards(
    semTools::compRelSEM(fit, W = W_str(names(comp_indics)), true = true_list),
    quiet = TRUE, suppress_warnings = TRUE
  )
  alpha <- if (length(alpha_comps) == 0L) {
    NULL
  } else if (isTRUE(lavaan::lavInspect(fit, "categorical"))) {
    raw_list <- lavaan::lavInspect(fit, "data", drop.list.single.group = FALSE)
    lapply(comp_indics[alpha_comps], function(items) {
      vapply(raw_list, function(x) {
        S <- stats::cov(x[, items, drop = FALSE], use = "pairwise.complete.obs")
        length(items) / (length(items) - 1) * (1 - sum(diag(S)) / sum(S))
      }, numeric(1L))
    })
  } else {
    jaspNg::jasp_with_sandbox_guards(
      semTools::compRelSEM(fit, W = W_str(alpha_comps), tau.eq = TRUE),
      quiet = TRUE, suppress_warnings = TRUE
    )
  }

  list(omega = fill_mat(omega), alpha = fill_mat(alpha))
}

.cfa_translate_label <- function(x, safe_to_disp_map) {
  vapply(as.character(x), function(nm) jaspNg::jasp_safe_lookup(safe_to_disp_map, nm, default = nm),
         character(1L), USE.NAMES = FALSE)
}

.cfa_emit_group_matrices <- function(report, mat_obj, base_id, base_title, has_grp, grp_labs, safe_to_disp) {
  if (has_grp) {
    for (gi in seq_along(grp_labs)) {
      m <- mat_obj[[grp_labs[gi]]]$cov
      .emit_matrix_table(report, paste0(base_id, "/g", gi), sprintf("%s \u2014 %s", base_title, grp_labs[gi]),
                         m, .cfa_translate_label(colnames(m), safe_to_disp), lower_tri_only = TRUE)
    }
  } else {
    m <- mat_obj$cov
    .emit_matrix_table(report, base_id, base_title, m, .cfa_translate_label(colnames(m), safe_to_disp), lower_tri_only = TRUE)
  }
}

#' Confirmatory Factor Analysis (`jaspFactorNg`).
#' @export
confirmatoryFactorAnalysis <- jaspNg::jasp_analysis(
  "confirmatoryFactorAnalysis",
  options = confirmatoryFactorAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  factors <- .cfa_parse_factors(opts$factors)
  if (length(factors) == 0L) {
    report$callout(
      id = "hint",
      content = "Define at least one factor with two or more indicators to run Confirmatory Factor Analysis.",
      level = "info", title = "Confirmatory Factor Analysis"
    )
    return(report)
  }
  if (any(vapply(factors, function(f) length(f$indicators) < 2L, logical(1L)))) {
    jaspNg::jasp_validation_error("The model could not be estimated. Ensure that factors have at least 2 observed variables.")
  }

  all_indics <- unique(unlist(lapply(factors, `[[`, "indicators"), use.names = FALSE))
  grp_tok <- if (!is.null(opts$group) && nzchar(opts$group)) opts$group else ""
  has_grp <- nzchar(grp_tok)
  rescov_parsed <- .cfa_parse_rescov(opts$residuals_covarying, all_indics, data)
  if (!isTRUE(rescov_parsed$ready)) {
    report$callout(
      id = "hint", content = "Complete every residual covariance pair to estimate the CFA model.",
      level = "info", title = "Confirmatory Factor Analysis"
    )
    return(report)
  }

  df_raw     <- data$select(unique(c(all_indics, if (has_grp) grp_tok)))$to_data_frame(include_row_id = FALSE)
  amap       <- .make_alias_map(all_indics, data, prefix = "v")
  fac_names  <- vapply(factors, `[[`, character(1L), "name")
  fac_titles <- vapply(factors, `[[`, character(1L), "title")
  fac_safe   <- paste0("F", seq_along(factors))

  so_safe <- character(0)
  for (sr in opts$second_order) {
    idx <- match(sr, fac_titles)
    if (is.na(idx)) idx <- match(sr, fac_names)
    if (is.na(idx)) {
      jaspNg::jasp_validation_error(sprintf("Second-order factor indicator '%s' must correspond to a defined factor with at least 2 indicators.", sr))
    }
    so_safe <- c(so_safe, fac_safe[idx])
  }
  so_safe <- unique(so_safe)

  safe_to_disp <- c(amap$safe_to_display, stats::setNames(fac_titles, fac_safe), c(SO1 = "Second-Order"))

  n_groups <- 1L; grp_safe <- NULL; samp_cov <- NULL; df_safe <- NULL
  complete_mask <- rep(TRUE, nrow(df_raw)); nrow_all <- nrow(df_raw)

  if (identical(opts$data_type, "raw")) {
    qml_type_map <- character(0)
    for (f in factors) if (length(f$types) > 0L) qml_type_map[names(f$types)] <- unname(f$types)
    var_types <- .infer_var_types(all_indics, df_raw, qml_types = qml_type_map)
    if (nrow(df_raw) <= length(all_indics)) {
      jaspNg::jasp_validation_error("Not more cases than number of variables. Is your data a variance-covariance matrix?")
    }
    safe_cols_list <- stats::setNames(lapply(seq_along(all_indics), function(i) {
      col_v <- df_raw[[all_indics[i]]]
      if (identical(var_types[i], "ordinal")) ordered(col_v) else .coerce_to_numeric(col_v)
    }), amap$safe)
    if (has_grp) {
      gv_raw <- df_raw[[grp_tok]]
      lvls <- jaspNg::jasp_factor_levels(gv_raw, observed_only = TRUE)
      lvls <- lvls[nzchar(lvls)]
      if (length(lvls) < 2L) {
        grp_disp <- .disp_name(data, grp_tok)
        jaspNg::jasp_validation_error(
          sprintf("Grouping variable '%s' must have at least 2 levels.", grp_disp),
          option = "group", variable = grp_disp, code = "min_levels"
        )
      }
      safe_cols_list[["grp_col"]] <- factor(jaspNg::jasp_format_level(gv_raw), levels = lvls)
      grp_safe <- "grp_col"
      n_groups <- length(lvls)
    }
    df_safe <- as.data.frame(safe_cols_list, stringsAsFactors = FALSE)
    complete_mask <- stats::complete.cases(df_safe)
  } else {
    if (has_grp) jaspNg::jasp_validation_error("Multigroup CFA is not supported with variance-covariance matrix input.")
    if (opts$se_type %in% c("robust", "bootstrap")) {
      jaspNg::jasp_validation_error("Robust and bootstrap standard errors are not available for variance-covariance matrix input.")
    }
    samp_cov <- .prepare_pca_efa_data(data = data, vars = all_indics, data_type = "varianceCovariance",
                                      sample_size = opts$sample_size)$cov_mat
  }

  syn <- .cfa_build_syntax(
    factors = factors, so_safe = so_safe, rescov_pairs = rescov_parsed$pairs, amap = amap,
    fac_safe = fac_safe, fac_titles = fac_titles, has_group = has_grp,
    inv = opts$invariance_testing, n_groups = n_groups
  )

  lav <- .step_cfa_fit(
    mod_safe = syn$model, df_safe = df_safe, samp_cov = samp_cov, sample_size = opts$sample_size,
    data_type = opts$data_type, grp_col = grp_safe, inv_testing = opts$invariance_testing,
    mean_structure = opts$mean_structure, mean_fixed = opts$mean_structure_intercept_fixed_to_zero,
    model_id = opts$model_identification, factors_uncorr = opts$factors_uncorrelated,
    mimic = opts$package_mimiced, estimator = opts$estimator,
    se_type = if (identical(opts$se_type, "bootstrap")) "standard" else opts$se_type,
    na_action = opts$na_action
  )

  if (identical(opts$se_type, "bootstrap")) {
    lav <- if (isTRUE(opts$set_seed)) {
      .step_cfa_bootstrap(lav = lav, bootstrap_samples = as.integer(opts$bootstrap_samples),
                          standardized = opts$standardized, seed = as.integer(opts$seed))
    } else {
      .cfa_bootstrap_impl(fit = lav, bootstrap_samples = as.integer(opts$bootstrap_samples),
                          standardized = opts$standardized, seed = NULL)
    }
  }

  fit_opts <- lavaan::lavInspect(lav, "options")
  fm <- jaspNg::jasp_with_sandbox_guards(lavaan::fitmeasures(lav), quiet = TRUE, suppress_warnings = TRUE)
  ordered_vars <- isTRUE(lavaan::lavInspect(lav, "categorical"))
  use_scaled <- ("chisq.scaled" %in% names(fm)) && is.finite(fm[["chisq.scaled"]]) &&
    (ordered_vars || !all(fit_opts$test == "standard"))

  # 1. Main Chi-square Test table
  test_names <- fit_opts$test
  if (length(test_names) > 1L) test_names <- test_names[test_names != "standard"]
  fn_main <- sprintf("The estimator is %s. The test statistic is %s. The standard error method is %s.",
                     fit_opts$estimator, paste(test_names, collapse = ", "), fit_opts$se)
  if (use_scaled && identical(opts$se_type, "standard") && ordered_vars) {
    fn_main <- paste("You may consider changing the standard error method to 'robust'.", fn_main)
  }
  suf <- if (use_scaled) ".scaled" else ""
  report$table(
    id = "fit/chisq", title = "Chi-square test",
    columns = list(
      jaspNg::jasp_col("model", "Model", "string"),
      jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("pvalue", "p", "pvalue")
    ),
    rows = list(
      list(model = "Baseline model", chisq = jaspNg::jasp_cell_num(fm[[paste0("baseline.chisq", suf)]]),
           df = jaspNg::jasp_cell_int(fm[[paste0("baseline.df", suf)]]), pvalue = NULL),
      list(model = "Factor model",   chisq = jaspNg::jasp_cell_num(fm[[paste0("chisq", suf)]]),
           df = jaspNg::jasp_cell_int(fm[[paste0("df", suf)]]), pvalue = jaspNg::jasp_cell_num(fm[[paste0("pvalue", suf)]]))
    ),
    footnotes = fn_main
  )

  # 2. Additional Fit Measures
  if (isTRUE(opts$fit_measures)) {
    get_fm <- function(k, scaled_k = NULL, alt = NULL) {
      cands <- unique(c(if (use_scaled) scaled_k, k, alt))
      for (ck in cands) {
        if (ck %in% names(fm) && is.finite(fm[[ck]])) return(as.numeric(fm[[ck]]))
      }
      v <- tryCatch(
        jaspNg::jasp_with_sandbox_guards(as.numeric(lavaan::fitmeasures(lav, cands[1L])), quiet = TRUE, suppress_warnings = TRUE),
        error = function(e) NA_real_
      )
      if (is.finite(v)) v else NA_real_
    }
    make_fm_rows <- function(specs) {
      lapply(specs, function(sp) {
        list(index = sp$label, value = jaspNg::jasp_cell_num(get_fm(sp$k, sp$sk, sp$alt)))
      })
    }
    fm_cols <- function(k_title) list(jaspNg::jasp_col("index", k_title, "string"), jaspNg::jasp_col("value", "Value", "number"))

    idx_fn <- if (use_scaled) {
      sprintf("Except for the PNFI, the fit indices are scaled because %s.",
              if (ordered_vars) "of categorical variables in the data" else "a robust estimator was used")
    } else NULL
    report$table(
      id = "fit/indices", title = "Fit indices", columns = fm_cols("Index"), footnotes = idx_fn,
      rows = make_fm_rows(list(
        list(label = "Comparative Fit Index (CFI)",                k = "cfi",  sk = "cfi.scaled"),
        list(label = "Tucker-Lewis Index (TLI)",                   k = "tli",  sk = "tli.scaled"),
        list(label = "Bentler-Bonett Non-normed Fit Index (NNFI)", k = "nnfi", sk = "nnfi.scaled"),
        list(label = "Bentler-Bonett Normed Fit Index (NFI)",      k = "nfi",  sk = "nfi.scaled"),
        list(label = "Parsimony Normed Fit Index (PNFI)",          k = "pnfi"),
        list(label = "Bollen's Relative Fit Index (RFI)",          k = "rfi",  sk = "rfi.scaled"),
        list(label = "Bollen's Incremental Fit Index (IFI)",       k = "ifi",  sk = "ifi.scaled"),
        list(label = "Relative Noncentrality Index (RNI)",         k = "rni",  sk = "rni.scaled")
      ))
    )

    ic_fn <- if (all(is.na(c(get_fm("logl"), get_fm("aic"), get_fm("bic"))))) {
      "Information criteria are only available with ML-type estimators."
    } else NULL
    report$table(
      id = "fit/ic", title = "Information criteria", columns = fm_cols(""), footnotes = ic_fn,
      rows = make_fm_rows(list(
        list(label = "Log-likelihood",                         k = "logl"),
        list(label = "Number of free parameters",              k = "npar"),
        list(label = "Akaike (AIC)",                           k = "aic"),
        list(label = "Bayesian (BIC)",                         k = "bic"),
        list(label = "Sample-size adjusted Bayesian (SSABIC)", k = "bic2")
      ))
    )

    oth_fn <- if (use_scaled) {
      sprintf("The RMSEA results are scaled because %s.",
              if (ordered_vars) "of categorical variables in the data" else "a robust estimator was used")
    } else NULL
    report$table(
      id = "fit/others", title = "Other fit measures", columns = fm_cols("Metric"), footnotes = oth_fn,
      rows = make_fm_rows(list(
        list(label = "Root mean square error of approximation (RMSEA)", k = "rmsea",          sk = "rmsea.scaled"),
        list(label = "RMSEA 90% CI lower bound",                        k = "rmsea.ci.lower", sk = "rmsea.ci.lower.scaled"),
        list(label = "RMSEA 90% CI upper bound",                        k = "rmsea.ci.upper", sk = "rmsea.ci.upper.scaled"),
        list(label = "RMSEA p-value",                                   k = "rmsea.pvalue",   sk = "rmsea.pvalue.scaled"),
        list(label = "Standardized root mean square residual (SRMR)",   k = "srmr"),
        list(label = "Hoelter's critical N (\u03b1 = .05)",             k = "cn_05"),
        list(label = "Hoelter's critical N (\u03b1 = .01)",             k = "cn_01"),
        list(label = "Goodness of fit index (GFI)",                     k = "gfi_lisrel",     alt = "gfi"),
        list(label = "McDonald fit index (MFI)",                        k = "mfi"),
        list(label = "Expected cross validation index (ECVI)",          k = "ecvi")
      ))
    )
  }

  # 3. KMO & Bartlett's tests (CFA keeps "Overall" LAST)
  if (isTRUE(opts$kaiser_meyer_olkin_test) || isTRUE(opts$bartlett_test)) {
    cov_impl <- lavaan::fitted(lav)
    cov_res  <- lavaan::resid(lav)
    if (has_grp) {
      grp_labs_k <- names(cov_impl)
      obs_cors <- lapply(grp_labs_k, function(gl) jaspStatsNg::js_cov2cor(cov_impl[[gl]]$cov + cov_res[[gl]]$cov))
      if (isTRUE(opts$kaiser_meyer_olkin_test)) {
        ind_disp <- c(.cfa_translate_label(colnames(cov_impl[[1L]]$cov), safe_to_disp), "Overall")
        kmo_mats <- lapply(obs_cors, function(oc) { kr <- .step_kmo(oc, is_cor = TRUE); c(as.numeric(kr$MSAi), as.numeric(kr$MSA)) })
        kmo_cols <- c(list(jaspNg::jasp_col("indicator", "Indicator", "string")),
                      lapply(seq_along(grp_labs_k), function(gi) jaspNg::jasp_col(paste0("g", gi), grp_labs_k[gi], "number", overtitle = "MSA")))
        kmo_rows <- lapply(seq_along(ind_disp), function(ri) {
          r <- list(indicator = ind_disp[ri])
          for (gi in seq_along(grp_labs_k)) r[paste0("g", gi)] <- list(jaspNg::jasp_cell_num(kmo_mats[[gi]][ri]))
          r
        })
        report$table(id = "assumptions/kmo", title = "Kaiser-Meyer-Olkin (KMO) test", columns = kmo_cols, rows = kmo_rows)
      }
      if (isTRUE(opts$bartlett_test)) {
        ns <- lavaan::lavInspect(lav, what = "nobs")
        b_cols <- list(); b_row <- list()
        for (gi in seq_along(grp_labs_k)) {
          br <- .step_bartlett(obs_cors[[gi]], n_obs = ns[gi])
          gl <- grp_labs_k[gi]
          b_cols <- c(b_cols, list(
            jaspNg::jasp_col(paste0("chisq_", gi), "\u03a7\u00b2", "number", overtitle = gl),
            jaspNg::jasp_col(paste0("df_", gi), "df", "int", overtitle = gl),
            jaspNg::jasp_col(paste0("p_", gi), "p", "pvalue", overtitle = gl)
          ))
          b_row[paste0("chisq_", gi)] <- list(jaspNg::jasp_cell_num(br$chisq))
          b_row[paste0("df_", gi)]    <- list(jaspNg::jasp_cell_int(br$df))
          b_row[paste0("p_", gi)]     <- list(jaspNg::jasp_cell_num(br$p.value))
        }
        report$table(id = "assumptions/bartlett", title = "Bartlett's test of sphericity", columns = b_cols, rows = list(b_row))
      }
    } else {
      obs_cor <- jaspStatsNg::js_cov2cor(cov_impl$cov + cov_res$cov)
      if (isTRUE(opts$kaiser_meyer_olkin_test)) {
        kr <- .step_kmo(obs_cor, is_cor = TRUE)
        disp_k <- c(.cfa_translate_label(names(kr$MSAi), safe_to_disp), "Overall")
        vals_k <- c(as.numeric(kr$MSAi), as.numeric(kr$MSA))
        report$table(
          id = "assumptions/kmo", title = "Kaiser-Meyer-Olkin (KMO) test",
          columns = list(jaspNg::jasp_col("indicator", "Indicator", "string"), jaspNg::jasp_col("msa", "MSA", "number")),
          rows = lapply(seq_along(disp_k), function(ri) list(indicator = disp_k[ri], msa = jaspNg::jasp_cell_num(vals_k[ri])))
        )
      }
      if (isTRUE(opts$bartlett_test)) {
        .emit_bartlett_table(report, .step_bartlett(obs_cor, n_obs = lavaan::lavInspect(lav, what = "nobs")))
      }
    }
  }

  # 4. R-Squared table
  if (isTRUE(opts$r_squared)) {
    r2_res <- lavaan::lavInspect(lav, "r2")
    if (has_grp) {
      lvls <- names(r2_res)
      vnames <- .cfa_translate_label(names(r2_res[[1L]]), safe_to_disp)
      r2_cols <- c(list(jaspNg::jasp_col("variable", "Variable", "string")),
                   lapply(seq_along(lvls), function(gi) jaspNg::jasp_col(paste0("g", gi), lvls[gi], "number", overtitle = "R\u00b2")))
      r2_rows <- lapply(seq_along(vnames), function(ri) {
        r <- list(variable = vnames[ri])
        for (gi in seq_along(lvls)) r[paste0("g", gi)] <- list(jaspNg::jasp_cell_num(r2_res[[gi]][ri]))
        r
      })
    } else {
      vnames <- .cfa_translate_label(names(r2_res), safe_to_disp)
      r2_cols <- list(jaspNg::jasp_col("variable", "Variable", "string"), jaspNg::jasp_col("r2", "R\u00b2", "number"))
      r2_rows <- lapply(seq_along(vnames), function(ri) list(variable = vnames[ri], r2 = jaspNg::jasp_cell_num(r2_res[ri])))
    }
    report$table(id = "r_squared", title = "R-Squared", columns = r2_cols, rows = r2_rows)
  }

  # 5. Parameter Estimates Tables
  ci_lvl <- opts$ci_level
  ci_ot  <- sprintf("%g%% Confidence Interval", round(ci_lvl * 100, 2))
  want_std <- !identical(opts$standardized, "none")
  std_type <- switch(opts$standardized, latentVariables = "std.lv", all = "std.all",
                     noExogenousCovariates = "std.nox", "std.all")

  pe_unstd <- jaspNg::jasp_with_sandbox_guards(
    as.data.frame(lavaan::parameterEstimates(
      lav, remove.eq = FALSE, remove.system.eq = TRUE, remove.ineq = FALSE,
      remove.def = FALSE, add.attributes = TRUE, boot.ci.type = "perc", level = ci_lvl
    )),
    quiet = TRUE, suppress_warnings = TRUE
  )
  std_sol_all <- NULL
  if (want_std && !identical(opts$se_type, "bootstrap")) {
    pe_df <- jaspNg::jasp_with_sandbox_guards(
      as.data.frame(lavaan::standardizedSolution(
        lav, level = ci_lvl, type = std_type, remove.eq = FALSE, remove.ineq = FALSE, remove.def = FALSE
      )),
      quiet = TRUE, suppress_warnings = TRUE
    )
    pe_df$est <- as.numeric(pe_df$est.std)
    if (identical(std_type, "std.all")) std_sol_all <- pe_df
  } else {
    pe_df <- pe_unstd
  }

  grp_labs <- if (has_grp) lav@Data@group.label else NULL
  boot_fn <- if (identical(opts$se_type, "bootstrap") && !is.null(lav@boot$coef) && nrow(lav@boot$coef) < opts$bootstrap_samples) {
    sprintf("Not all bootstrap samples were successful: CI based on %.0f samples.", nrow(lav@boot$coef))
  } else NULL

  emit_pe_table <- function(id, title, sub_df, include_rhs = TRUE, lhs_title = "Factor",
                            rhs_title = "Indicator", op_sym = NULL, only_nonempty = FALSE) {
    if (isTRUE(only_nonempty) && nrow(sub_df) == 0L) return(invisible(NULL))
    include_op <- !is.null(op_sym)
    cols <- c(
      if (has_grp) list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE)),
      list(jaspNg::jasp_col("lhs", lhs_title, "string", combine_above = !include_op && include_rhs)),
      if (include_op) list(jaspNg::jasp_col("op", "", "string")),
      if (include_rhs) list(jaspNg::jasp_col("rhs", rhs_title, "string")),
      list(
        jaspNg::jasp_col("est", if (want_std) "Std. estimate" else "Estimate", "number"),
        jaspNg::jasp_col("se", "Std. Error", "number"),
        jaspNg::jasp_col("z", "z-value", "number"),
        jaspNg::jasp_col("pvalue", "p", "pvalue"),
        jaspNg::jasp_col("ci_lower", "Lower", "number", overtitle = ci_ot),
        jaspNg::jasp_col("ci_upper", "Upper", "number", overtitle = ci_ot)
      )
    )
    rows <- if (nrow(sub_df) == 0L) list() else lapply(seq_len(nrow(sub_df)), function(ri) {
      r <- list()
      if (has_grp) {
        gi <- sub_df$group[ri]
        r$group <- if (!is.null(gi) && gi >= 1L && gi <= length(grp_labs)) grp_labs[gi] else ""
      }
      r$lhs <- .cfa_translate_label(sub_df$lhs[ri], safe_to_disp)
      if (include_op) r$op <- op_sym
      if (include_rhs) r$rhs <- .cfa_translate_label(sub_df$rhs[ri], safe_to_disp)
      r["est"]      <- list(jaspNg::jasp_cell_num(sub_df$est[ri]))
      r["se"]       <- list(jaspNg::jasp_cell_num(sub_df$se[ri]))
      r["z"]        <- list(jaspNg::jasp_cell_num(sub_df$z[ri], allow_nan = FALSE, allow_inf = FALSE))
      r["pvalue"]   <- list(jaspNg::jasp_cell_num(sub_df$pvalue[ri], allow_nan = FALSE, allow_inf = FALSE))
      r["ci_lower"] <- list(jaspNg::jasp_cell_num(sub_df$ci.lower[ri], allow_nan = FALSE, allow_inf = FALSE))
      r["ci_upper"] <- list(jaspNg::jasp_cell_num(sub_df$ci.upper[ri], allow_nan = FALSE, allow_inf = FALSE))
      r
    })
    report$table(id = id, title = title, columns = cols, rows = rows, footnotes = boot_fn)
  }

  is_fac <- pe_df$lhs %in% c(fac_safe, "SO1")
  emit_pe_table("estimates/loadings", "Factor loadings",
                pe_df[pe_df$op == "=~" & !(pe_df$rhs %in% fac_safe), , drop = FALSE])
  if (length(so_safe) > 0L) {
    emit_pe_table("estimates/second_order_loadings", "Second-order factor loadings",
                  pe_df[pe_df$op == "=~" & (pe_df$rhs %in% fac_safe), , drop = FALSE])
  }
  emit_pe_table("estimates/factor_variances", "Factor variances",
                pe_df[pe_df$op == "~~" & is_fac & pe_df$lhs == pe_df$rhs, , drop = FALSE],
                include_rhs = FALSE, lhs_title = "Factor")

  has_multi_top <- (length(so_safe) > 1L) || (length(so_safe) == 0L && length(factors) > 1L)
  if (!isTRUE(opts$factors_uncorrelated) && has_multi_top) {
    emit_pe_table("estimates/factor_covariances", "Factor covariances",
                  pe_df[pe_df$op == "~~" & (pe_df$lhs %in% fac_safe) & pe_df$lhs != pe_df$rhs, , drop = FALSE],
                  lhs_title = "", rhs_title = "", op_sym = "\u2194", only_nonempty = TRUE)
  }
  emit_pe_table("estimates/residual_variances", "Residual variances",
                pe_df[pe_df$op == "~~" & !is_fac & pe_df$lhs == pe_df$rhs, , drop = FALSE],
                include_rhs = FALSE, lhs_title = "Indicator")
  if (length(rescov_parsed$pairs) > 0L) {
    emit_pe_table("estimates/residual_covariances", "Residual covariances",
                  pe_df[pe_df$op == "~~" & !is_fac & pe_df$lhs != pe_df$rhs, , drop = FALSE],
                  lhs_title = "", rhs_title = "", op_sym = "\u2194", only_nonempty = TRUE)
  }
  if (any(pe_df$op == "~1")) {
    if (has_grp || isTRUE(opts$mean_structure)) {
      emit_pe_table("estimates/factor_intercepts", "Factor Intercepts",
                    pe_df[pe_df$op == "~1" & (pe_df$lhs %in% fac_safe), , drop = FALSE],
                    include_rhs = FALSE, lhs_title = "Factor", only_nonempty = TRUE)
    }
    emit_pe_table("estimates/intercepts", "Intercepts",
                  pe_df[pe_df$op == "~1" & !is_fac, , drop = FALSE],
                  include_rhs = FALSE, lhs_title = "Indicator", only_nonempty = TRUE)
  }
  if ("|" %in% pe_df$op) {
    emit_pe_table("estimates/thresholds", "Thresholds", pe_df[pe_df$op == "|", , drop = FALSE],
                  lhs_title = "Indicator", rhs_title = "Threshold")
  }

  # 6. AVE / HTMT / Reliability
  if (isTRUE(opts$average_variance_extracted)) {
    ave_res <- .step_cfa_ave(lav)
    if (!inherits(ave_res, "error")) {
      if (has_grp) {
        ave_mat <- ave_res[, -1L, drop = FALSE]
        ave_rows <- unlist(lapply(seq_along(grp_labs), function(gi) {
          lapply(seq_along(fac_titles), function(fi) {
            list(group = grp_labs[gi], factor = fac_titles[fi], ave = jaspNg::jasp_cell_num(ave_mat[gi, fi]))
          })
        }), recursive = FALSE)
        ave_cols <- list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE),
                         jaspNg::jasp_col("factor", "Factor", "string"),
                         jaspNg::jasp_col("ave", "AVE", "number"))
      } else {
        ave_rows <- lapply(seq_along(fac_titles), function(fi) list(factor = fac_titles[fi], ave = jaspNg::jasp_cell_num(ave_res[fi])))
        ave_cols <- list(jaspNg::jasp_col("factor", "Factor", "string"), jaspNg::jasp_col("ave", "AVE", "number"))
      }
      report$table(id = "ave", title = "Average variance extracted", columns = ave_cols, rows = ave_rows)
    }
  }

  if (isTRUE(opts$heterotrait_monotrait_ratio) && length(factors) >= 2L) {
    htmt_mod <- if (length(so_safe) > 0L) syn$simple_model else syn$model
    if (has_grp) {
      ht_cols <- c(list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE),
                        jaspNg::jasp_col("factor", "", "string")),
                   lapply(seq_along(fac_titles), function(fi) jaspNg::jasp_col(paste0("f", fi), fac_titles[fi], "number")))
      ht_rows <- list()
      for (gi in seq_along(grp_labs)) {
        hr <- .step_cfa_htmt(lav = lav, htmt_mod = htmt_mod, group_name = grp_labs[gi], samp_cov = NULL)
        if (is.null(hr)) next
        hr[upper.tri(hr)] <- NA_real_
        for (ri in seq_along(fac_titles)) {
          row <- list(group = grp_labs[gi], factor = fac_titles[ri])
          for (ci in seq_along(fac_titles)) {
            row[paste0("f", ci)] <- list(jaspNg::jasp_cell_num(hr[ri, ci], allow_nan = FALSE, allow_inf = FALSE))
          }
          ht_rows[[length(ht_rows) + 1L]] <- row
        }
      }
      if (length(ht_rows) > 0L) report$table(id = "htmt", title = "Heterotrait-monotrait ratio", columns = ht_cols, rows = ht_rows)
    } else {
      hr <- .step_cfa_htmt(lav = lav, htmt_mod = htmt_mod, group_name = NULL,
                           samp_cov = if (identical(opts$data_type, "raw")) NULL else samp_cov)
      if (!is.null(hr)) {
        hr[upper.tri(hr)] <- NA_real_
        .emit_matrix_table(report, "htmt", "Heterotrait-monotrait ratio", hr, fac_titles, lower_tri_only = TRUE)
      }
    }
  }

  if (isTRUE(opts$reliability)) {
    rel <- .step_cfa_reliability(lav, fac_safe)
    if (inherits(rel, "error")) {
      report$callout(id = "reliability_err", content = sprintf("Reliability coefficients could not be computed: %s", conditionMessage(rel)),
                     level = "warning", title = "Reliability")
    } else {
      comp_disp <- vapply(colnames(rel$omega), function(cn) {
        if (identical(cn, "total")) "Total" else jaspNg::jasp_safe_lookup(safe_to_disp, cn, default = cn)
      }, character(1L))
      rel_cols <- c(
        if (has_grp) list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE)),
        list(
          jaspNg::jasp_col("factor", "", "string"),
          jaspNg::jasp_col("omega", "Coefficient \u03c9", "number"),
          jaspNg::jasp_col("alpha", "Coefficient \u03b1", "number")
        )
      )
      rel_rows <- unlist(lapply(seq_len(nrow(rel$omega)), function(gi) {
        lapply(seq_along(comp_disp), function(ci) {
          r <- if (has_grp) list(group = grp_labs[gi], factor = comp_disp[ci]) else list(factor = comp_disp[ci])
          r["omega"] <- list(jaspNg::jasp_cell_num(rel$omega[gi, ci], allow_nan = FALSE, allow_inf = FALSE))
          r["alpha"] <- list(jaspNg::jasp_cell_num(rel$alpha[gi, ci], allow_nan = FALSE, allow_inf = FALSE))
          r
        })
      }), recursive = FALSE)
      report$table(id = "reliability", title = "Reliability", columns = rel_cols, rows = rel_rows)
    }
  }

  # 7. Implied & Residual Covariance Matrices
  if (isTRUE(opts$implied_covariance_matrix)) {
    .cfa_emit_group_matrices(report, lavaan::fitted.values(lav), "implied_cov", "Implied covariance matrix",
                             has_grp, grp_labs, safe_to_disp)
  }
  if (isTRUE(opts$residual_covariance_matrix)) {
    .cfa_emit_group_matrices(report, lavaan::residuals(lav), "residual_cov", "Residual covariance matrix",
                             has_grp, grp_labs, safe_to_disp)
  }

  # 8. Modification Indices
  if (isTRUE(opts$modification_indices)) {
    mi_df <- .step_cfa_modindices(lav)
    if (inherits(mi_df, "error")) {
      report$callout(id = "mod_indices/error", content = conditionMessage(mi_df), level = "warning", title = "Modification Indices")
    } else {
      mi_df <- as.data.frame(mi_df)
      cutoff <- opts$modification_indices_cutoff
      mi_cols <- list(
        jaspNg::jasp_col("lhs", "", "string"), jaspNg::jasp_col("op", "", "string"),
        jaspNg::jasp_col("rhs", "", "string"), jaspNg::jasp_col("mi", "Mod. Ind.", "number"),
        jaspNg::jasp_col("epc", "EPC", "number")
      )
      emit_mi_sub <- function(df_sub, id, title, op_sym) {
        if (nrow(df_sub) == 0L) return(FALSE)
        df_sub <- df_sub[order(df_sub$mi, decreasing = TRUE), , drop = FALSE]
        rows <- lapply(seq_len(nrow(df_sub)), function(i) list(
          lhs = .cfa_translate_label(df_sub$lhs[i], safe_to_disp), op = op_sym,
          rhs = .cfa_translate_label(df_sub$rhs[i], safe_to_disp),
          mi = jaspNg::jasp_cell_num(df_sub$mi[i]), epc = jaspNg::jasp_cell_num(df_sub$epc[i])
        ))
        report$table(id = id, title = title, columns = mi_cols, rows = rows)
        TRUE
      }
      emit_mi_group <- function(sub_mi, id_pref, title_suff = "") {
        ok1 <- emit_mi_sub(sub_mi[sub_mi$op == "=~" & (sub_mi$lhs %in% fac_safe) & !(sub_mi$rhs %in% fac_safe) & sub_mi$mi > cutoff, , drop = FALSE],
                           paste0(id_pref, "/cross_loadings"), paste0("Cross-loadings", title_suff), "\u2192")
        ok2 <- emit_mi_sub(sub_mi[sub_mi$op == "~~" & !(sub_mi$lhs %in% c(fac_safe, "SO1")) & !(sub_mi$rhs %in% c(fac_safe, "SO1")) & sub_mi$mi > cutoff, , drop = FALSE],
                           paste0(id_pref, "/residual_cov"), paste0("Residual covariances", title_suff), "\u2194")
        if (!ok1 && !ok2) {
          report$callout(id = paste0(id_pref, "/none"),
                         content = sprintf("No modification index was above the cutoff (%.2f).", cutoff),
                         level = "info", title = paste0("Modification Indices", title_suff))
        }
      }
      if (has_grp) {
        for (gi in seq_along(grp_labs)) {
          emit_mi_group(mi_df[mi_df$group == gi, , drop = FALSE], paste0("mod_indices/g", gi), paste0(" \u2014 ", grp_labs[gi]))
        }
      } else {
        emit_mi_group(mi_df, "mod_indices")
      }
    }
  }

  # 9. Plots: Path Plot & Misfit Plot
  if (isTRUE(opts$path_plot)) {
    pe_plot <- if (isTRUE(opts$path_plot_standardized)) {
      std_sol_all %||% jaspNg::jasp_with_sandbox_guards(
        as.data.frame(lavaan::standardizedSolution(lav, type = "std.all")), quiet = TRUE, suppress_warnings = TRUE
      )
    } else pe_unstd
    if (!("est" %in% names(pe_plot)) && ("est.std" %in% names(pe_plot))) pe_plot$est <- pe_plot$est.std

    extract_vec <- function(sub_p, op, targets, diag_only = FALSE) {
      keep <- sub_p$op == op & (sub_p$lhs %in% targets)
      if (isTRUE(diag_only)) keep <- keep & (sub_p$lhs == sub_p$rhs)
      rows <- sub_p[keep, , drop = FALSE]
      out <- rep(NA_real_, length(targets))
      idx <- match(rows$lhs, targets)
      ok <- !is.na(idx)
      if (any(ok)) out[idx[ok]] <- as.numeric(rows$est[ok])
      out
    }

    p_w <- max(540L, as.integer(opts$plot_width))
    p_h <- if (length(so_safe) > 0L && !isTRUE(opts$path_plot_rotated)) 460L else 360L

    emit_group_path <- function(g_idx, pid, ptitle) {
      sub_p <- if (has_grp) pe_plot[pe_plot$group == g_idx, , drop = FALSE] else pe_plot
      L <- matrix(0, nrow = length(amap$safe), ncol = length(fac_safe))
      fl <- sub_p[sub_p$op == "=~" & !(sub_p$rhs %in% fac_safe), , drop = FALSE]
      ii <- match(fl$rhs, amap$safe); fi <- match(fl$lhs, fac_safe)
      ok_l <- !is.na(ii) & !is.na(fi)
      if (any(ok_l)) L[cbind(ii[ok_l], fi[ok_l])] <- as.numeric(fl$est[ok_l])

      fcor <- NULL
      if (!isTRUE(opts$factors_uncorrelated) && length(fac_safe) >= 2L && length(so_safe) == 0L) {
        fcor <- diag(length(fac_safe))
        fc_sub <- sub_p[sub_p$op == "~~" & (sub_p$lhs %in% fac_safe) & sub_p$lhs != sub_p$rhs, , drop = FALSE]
        a <- match(fc_sub$lhs, fac_safe); b <- match(fc_sub$rhs, fac_safe)
        ok_c <- !is.na(a) & !is.na(b)
        if (any(ok_c)) {
          fcor[cbind(a[ok_c], b[ok_c])] <- as.numeric(fc_sub$est[ok_c])
          fcor[cbind(b[ok_c], a[ok_c])] <- as.numeric(fc_sub$est[ok_c])
        }
      }

      ivec <- lm_vec <- NULL
      if (isTRUE(opts$path_plot_mean) && any(sub_p$op == "~1")) {
        ivec <- extract_vec(sub_p, "~1", amap$safe)
        lm_v <- extract_vec(sub_p, "~1", fac_safe)
        if (any(is.finite(lm_v))) lm_vec <- lm_v
      }
      so_arg <- NULL
      if (length(so_safe) > 0L) {
        fl2_sub <- sub_p[sub_p$op == "=~" & (sub_p$lhs == "SO1") & (sub_p$rhs %in% fac_safe), , drop = FALSE]
        idx_s <- match(fl2_sub$rhs, fac_safe); ok_s <- !is.na(idx_s)
        if (any(ok_s)) so_arg <- list(label = "Second-Order", indices = idx_s[ok_s], weights = as.numeric(fl2_sub$est[ok_s]))
      }

      spec <- .plot_path_diagram(
        loadings_mat = L, factor_labels = fac_titles, indicator_labels = amap$display,
        factor_cor = fcor, resid_var = extract_vec(sub_p, "~~", amap$safe, diag_only = TRUE),
        latent_var = extract_vec(sub_p, "~~", fac_safe, diag_only = TRUE),
        second_order = so_arg, intercepts = ivec, latent_means = lm_vec,
        cutoff = 1e-6, show_params = isTRUE(opts$path_plot_parameter),
        show_variances = isTRUE(opts$path_plot_variance), show_means = isTRUE(opts$path_plot_mean),
        rotated = isTRUE(opts$path_plot_rotated), font_size = round(10 * opts$path_plot_font_size),
        reorder_indicators = FALSE, cor_is_cov = !isTRUE(opts$path_plot_standardized),
        width = p_w, height = p_h
      )
      if (!is.null(spec)) report$plot(pid, ptitle, spec, width = p_w, height = p_h)
    }

    if (has_grp) {
      for (gi in seq_along(grp_labs)) emit_group_path(gi, paste0("plots/path_g", gi), sprintf("Model plot \u2014 %s", grp_labs[gi]))
    } else {
      emit_group_path(1L, "plots/path", "Model plot")
    }
  }

  if (isTRUE(opts$misfit_plot)) {
    rescor <- lavaan::residuals(lav, type = "cor")
    wh <- max(320L, as.integer(50L + 50L * length(amap$display)))
    emit_misfit <- function(cc, pid, ptitle) {
      hm <- .plot_misfit_heatmap(cc, .cfa_translate_label(colnames(cc), safe_to_disp), width = wh, height = wh)
      if (!is.null(hm)) report$plot(pid, ptitle, hm, width = wh, height = wh)
    }
    if (has_grp) {
      for (gi in seq_along(grp_labs)) emit_misfit(rescor[[gi]]$cov, paste0("plots/misfit_g", gi), sprintf("Misfit plot \u2014 %s", grp_labs[gi]))
    } else {
      emit_misfit(rescor$cov, "plots/misfit", "Misfit plot")
    }
  }

  # 10. Lavaan Syntax Code Block
  if (isTRUE(opts$lavaan_syntax)) report$code("syntax", syn$display, language = "r", title = "Model syntax")

  # 11. Save factor scores to dataset
  if (isTRUE(opts$factor_score_saved_to_data) && identical(opts$data_type, "raw")) {
    sc <- .step_cfa_predict(lav)
    if (!is.null(sc)) {
      if (has_grp && is.list(sc)) {
        for (gi in seq_along(grp_labs)) {
          g_mask <- as.character(df_safe$grp_col) == grp_labs[gi]
          if (identical(opts$na_action, "listwise")) g_mask <- g_mask & complete_mask
          sc_mat <- sc[[gi]]
          .emit_scores_output_columns(
            report = report, scores_mat = sc_mat,
            prefix = paste0(grp_labs[gi], "_", opts$factor_score_saved_to_data_prefix),
            col_suffixes = .cfa_translate_label(colnames(sc_mat), safe_to_disp),
            complete_mask = g_mask, nrow_all = nrow_all, data = data, key_prefix = paste0("cfa_fs_g", gi)
          )
        }
      } else {
        eff_mask <- if (identical(opts$na_action, "fiml")) rep(TRUE, nrow_all) else complete_mask
        if (nrow(sc) != sum(eff_mask)) eff_mask <- complete_mask
        .emit_scores_output_columns(
          report = report, scores_mat = sc, prefix = opts$factor_score_saved_to_data_prefix,
          col_suffixes = .cfa_translate_label(colnames(sc), safe_to_disp),
          complete_mask = eff_mask, nrow_all = nrow_all, data = data, key_prefix = "cfa_fs"
        )
      }
    }
  }

  report
}
