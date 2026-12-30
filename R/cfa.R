# Confirmatory Factor Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `confirmatoryFactorAnalysis.qml` with Classic numerical parity.

CfaFactorItemSchema <- jaspNg::jasp_options(
  name       = jaspNg::opt_string(default = ""),
  title      = jaspNg::opt_string(default = ""),
  indicators = jaspNg::opt_vars(default = character(0))
)

confirmatoryFactorAnalysisOptions <- jaspNg::jasp_options(
  factors                             = jaspNg::opt_list(default = list(), item_schema = CfaFactorItemSchema),
  data_type                           = jaspNg::opt_enum(c("raw", "varianceCovariance"), default = "raw"),
  sample_size                         = jaspNg::opt_int(default = 200L, min = 2L),
  available_factors                   = jaspNg::opt_any(default = NULL),
  second_order                        = jaspNg::opt_vars(default = character(0)),
  mean_structure                      = jaspNg::opt_bool(default = FALSE),
  mean_structure_intercept_fixed_to_zero = jaspNg::opt_enum(c("latent", "manifest", "meanManifest"), default = "latent"),
  factors_uncorrelated                = jaspNg::opt_bool(default = FALSE),
  exogenous_covariates_fixed          = jaspNg::opt_bool(default = TRUE),
  model_identification                = jaspNg::opt_enum(c("markerVariable", "factorVariance", "effectsCoding"), default = "markerVariable"),
  residuals_covarying                 = jaspNg::opt_list(default = list()),
  group                               = jaspNg::opt_var(default = NULL),
  invariance_testing                  = jaspNg::opt_enum(c("configural", "metric", "scalar", "strict", "structural", ""), default = "configural"),
  fit_measures                        = jaspNg::opt_bool(default = FALSE),
  kaiser_meyer_olkin_test             = jaspNg::opt_bool(default = FALSE),
  bartlett_test                       = jaspNg::opt_bool(default = FALSE),
  r_squared                           = jaspNg::opt_bool(default = FALSE),
  average_variance_extracted          = jaspNg::opt_bool(default = FALSE),
  heterotrait_monotrait_ratio         = jaspNg::opt_bool(default = FALSE),
  reliability                         = jaspNg::opt_bool(default = FALSE),
  implied_covariance_matrix           = jaspNg::opt_bool(default = FALSE),
  residual_covariance_matrix          = jaspNg::opt_bool(default = FALSE),
  modification_indices                = jaspNg::opt_bool(default = FALSE),
  modification_indices_cutoff         = jaspNg::opt_number(default = 3.84, min = 0.0),
  lavaan_syntax                       = jaspNg::opt_bool(default = FALSE),
  misfit_plot                         = jaspNg::opt_bool(default = FALSE),
  path_plot                           = jaspNg::opt_bool(default = FALSE),
  path_plot_parameter                 = jaspNg::opt_bool(default = FALSE),
  path_plot_standardized              = jaspNg::opt_bool(default = FALSE),
  path_plot_font_size                 = jaspNg::opt_number(default = 0.9, min = 0.1, max = 10.0),
  path_plot_mean                      = jaspNg::opt_bool(default = FALSE),
  path_plot_variance                  = jaspNg::opt_bool(default = TRUE),
  path_plot_rotated                   = jaspNg::opt_bool(default = FALSE),
  package_mimiced                     = jaspNg::opt_enum(c("lavaan", "mplus", "eqs"), default = "lavaan"),
  estimator                           = jaspNg::opt_enum(c(
    "default", "ml", "ML", "gls", "GLS", "wls", "WLS", "uls", "ULS",
    "dwls", "DWLS", "dls", "DLS", "pml", "PML", "mlm", "MLM",
    "mlmv", "MLMV", "mlmvs", "MLMVS", "mlf", "MLF", "mlr", "MLR",
    "wlsm", "WLSM", "wlsmv", "WLSMV", "ulsm", "ULSM", "ulsmv", "ULSMV"
  ), default = "default"),
  se_type                             = jaspNg::opt_enum(c("default", "standard", "robust", "bootstrap"), default = "default"),
  bootstrap_samples                   = jaspNg::opt_int(default = 1000L, min = 10L),
  ci_level                            = jaspNg::opt_ci(default = 0.95),
  na_action                           = jaspNg::opt_enum(c("fiml", "listwise", "pairwise", "twoStage", "robustTwoStage"), default = "fiml"),
  standardized                        = jaspNg::opt_enum(c("none", "latentVariables", "all", "noExogenousCovariates"), default = "none"),
  factor_score_saved_to_data          = jaspNg::opt_bool(default = FALSE),
  factor_score_saved_to_data_prefix   = jaspNg::opt_string(default = "FS"),
  manifest_intercepts_fixed_to_zero   = jaspNg::opt_bool(default = FALSE),
  latent_intercepts_fixed_to_zero     = jaspNg::opt_bool(default = TRUE),
  residual_single_indicator_omitted   = jaspNg::opt_bool(default = TRUE),
  residual_variances                  = jaspNg::opt_bool(default = TRUE),
  exogenous_latents_correlated        = jaspNg::opt_bool(default = TRUE),
  thresholds                          = jaspNg::opt_bool(default = TRUE),
  scaling_parameter                   = jaspNg::opt_bool(default = TRUE),
  dependent_variables_correlated      = jaspNg::opt_bool(default = TRUE),
  set_seed                            = jaspNg::opt_bool(default = FALSE),
  seed                                = jaspNg::opt_int(default = 1L),
  plot_width                          = jaspNg::opt_int(default = 640L),
  plot_height                         = jaspNg::opt_int(default = 320L)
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
    raw_nm <- jaspNg::jasp_unwrap_scalar(f$name)
    nm <- if (!is.null(raw_nm) && nzchar(as.character(raw_nm)[1L])) as.character(raw_nm)[1L] else paste0("Factor", i)
    raw_tt <- jaspNg::jasp_unwrap_scalar(f$title)
    tt <- if (!is.null(raw_tt) && nzchar(as.character(raw_tt)[1L])) as.character(raw_tt)[1L] else nm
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
    mapped <- vapply(pair[1:2], function(p) {
      if (p %in% all_indics) return(p)
      dp <- .disp_name(data, p)
      if (dp %in% names(disp_map)) return(disp_map[[dp]])
      p
    }, character(1L), USE.NAMES = FALSE)
    pairs[[length(pairs) + 1L]] <- mapped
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
  # Build safe lavaan syntax + simple syntax (for HTMT) + display syntax (for user code view)
  fo_safe <- character(0)
  fo_simp <- character(0)
  fo_disp <- character(0)

  is_cfg <- isTRUE(has_group) && identical(inv, "configural") && n_groups >= 1L
  for (i in seq_along(factors)) {
    inds <- factors[[i]]$indicators
    safe_inds <- unname(amap$token_to_safe[inds])
    disp_inds <- unname(amap$token_to_disp[inds])

    if (!is_cfg) {
      lbls <- sprintf("lambda_%d_%d", i, seq_along(inds))
      terms_safe <- paste0(lbls, "*", safe_inds)
      terms_disp <- paste0(lbls, "*", disp_inds)
    } else {
      terms_safe <- vapply(seq_along(inds), function(j) {
        gl <- paste0("lambda_", i, "_", j, "_", seq_len(n_groups), collapse = ",")
        sprintf("c(%s)*%s", gl, safe_inds[j])
      }, character(1L))
      terms_disp <- vapply(seq_along(inds), function(j) {
        gl <- paste0("lambda_", i, "_", j, "_", seq_len(n_groups), collapse = ",")
        sprintf("c(%s)*%s", gl, disp_inds[j])
      }, character(1L))
    }
    simp_terms <- paste0(sprintf("lambda_%d_%d", i, seq_along(inds)), "*", safe_inds)

    fo_safe <- c(fo_safe, paste0(fac_safe[i], " =~ ", paste(terms_safe, collapse = " + ")))
    fo_simp <- c(fo_simp, paste0(fac_safe[i], " =~ ", paste(simp_terms, collapse = " + ")))
    fo_disp <- c(fo_disp, paste0(fac_titles[i], " =~ ", paste(terms_disp, collapse = " + ")))
  }

  so_lines_safe <- character(0)
  so_lines_disp <- character(0)
  if (length(so_safe) > 0L) {
    so_titles <- vapply(so_safe, function(sf) {
      idx <- match(sf, fac_safe)
      if (!is.na(idx)) fac_titles[idx] else sf
    }, character(1L))
    if (!is_cfg) {
      gl <- sprintf("gamma_1_%d", seq_along(so_safe))
      t_safe <- paste0(gl, "*", so_safe)
      t_disp <- paste0(gl, "*", so_titles)
    } else {
      t_safe <- vapply(seq_along(so_safe), function(j) {
        gl <- paste0("gamma_1_", j, "_", seq_len(n_groups), collapse = ",")
        sprintf("c(%s)*%s", gl, so_safe[j])
      }, character(1L))
      t_disp <- vapply(seq_along(so_safe), function(j) {
        gl <- paste0("gamma_1_", j, "_", seq_len(n_groups), collapse = ",")
        sprintf("c(%s)*%s", gl, so_titles[j])
      }, character(1L))
    }
    so_lines_safe <- paste0("SO1 =~ ", paste(t_safe, collapse = " + "))
    so_lines_disp <- paste0("SecondOrder =~ ", paste(t_disp, collapse = " + "))
  }

  rc_safe <- character(0)
  rc_disp <- character(0)
  if (length(rescov_pairs) > 0L) {
    for (pr in rescov_pairs) {
      s1 <- amap$token_to_safe[[pr[1L]]]
      s2 <- amap$token_to_safe[[pr[2L]]]
      d1 <- amap$token_to_disp[[pr[1L]]]
      d2 <- amap$token_to_disp[[pr[2L]]]
      if (!is.null(s1) && !is.null(s2)) {
        rc_safe <- c(rc_safe, paste(s1, "~~", s2))
        rc_disp <- c(rc_disp, paste(d1, "~~", d2))
      }
    }
  }

  blocks_safe <- c(paste(c("# Factors", fo_safe), collapse = "\n"))
  blocks_disp <- c(paste(c("# Factors", fo_disp), collapse = "\n"))
  if (length(so_lines_safe) > 0L) {
    blocks_safe <- c(blocks_safe, paste(c("# Second-order factor", so_lines_safe), collapse = "\n"))
    blocks_disp <- c(blocks_disp, paste(c("# Second-order factor", so_lines_disp), collapse = "\n"))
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
    has_na <- anyNA(df_safe)
    eff_miss <- if (has_na) {
      switch(na_action,
        twoStage       = "two.stage",
        robustTwoStage = "robust.two.stage",
        na_action
      )
    } else {
      "listwise"
    }
    dt_arg <- df_safe
    cov_arg <- NULL
    n_arg <- NULL
  } else {
    eff_miss <- "listwise"
    dt_arg <- NULL
    cov_arg <- samp_cov
    n_arg <- as.integer(sample_size)
  }

  # Match Classic confirmatoryfactoranalysis.R:258-260: enable mean structure for explicit
  # meanStructure, ordered indicators, scalar/strict/structural invariance, or FIML/two-stage missingness.
  ordered_in_df <- !is.null(dt_arg) && any(vapply(dt_arg, is.ordered, logical(1L)))
  mean_eff <- isTRUE(mean_structure) || ordered_in_df ||
    any(geq %in% c("intercepts", "means")) ||
    (eff_miss %in% c("fiml", "two.stage", "robust.two.stage"))

  if (mean_eff) {
    int_ov <- mean_fixed %in% c("latent", "meanManifest")
    int_lv <- mean_fixed %in% c("manifest", "meanManifest")
    eff_code <- if (identical(model_id, "effectsCoding")) {
      TRUE
    } else if (identical(mean_fixed, "meanManifest")) {
      "intercepts"
    } else {
      FALSE
    }
  } else {
    int_ov <- FALSE
    int_lv <- FALSE
    eff_code <- identical(model_id, "effectsCoding")
  }

  fit <- tryCatch(
    suppressWarnings(lavaan::lavaan(
      model           = mod_safe,
      data            = dt_arg,
      sample.cov      = cov_arg,
      sample.nobs     = n_arg,
      group           = if (has_grp) grp_col else NULL,
      group.equal     = geq,
      meanstructure   = mean_eff,
      se              = eff_se,
      std.lv          = identical(model_id, "factorVariance"),
      auto.fix.first  = identical(model_id, "markerVariable"),
      orthogonal      = isTRUE(factors_uncorr),
      int.ov.free     = int_ov,
      int.lv.free     = int_lv,
      effect.coding   = eff_code,
      auto.fix.single = TRUE,
      auto.var        = TRUE,
      auto.cov.lv.x   = TRUE,
      auto.th         = TRUE,
      auto.delta      = TRUE,
      auto.cov.y      = TRUE,
      mimic           = mimic,
      estimator       = eff_est,
      missing         = eff_miss
    )),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    err <- conditionMessage(fit)
    if (!(eff_est %in% c("default", "ML")) && identical(na_action, "fiml")) {
      jaspNg::jasp_validation_error("FIML missing data handling is only available with ML-type estimators.")
    }
    if (identical(eff_est, "GLS") && identical(se_type, "robust")) {
      jaspNg::jasp_validation_error("Robust standard errors are not available with the GLS estimator.")
    }
    jaspNg::jasp_validation_error(sprintf("The model could not be estimated. Error message: %s", err))
  }

  post_ok <- tryCatch(
    suppressWarnings(lavaan::lavInspect(fit, "post.check")),
    error = function(e) TRUE
  )
  if (!isTRUE(post_ok)) {
    jaspNg::jasp_validation_error("The fitted CFA model is not admissible (e.g., negative variance or non-positive definite covariance matrix).")
  }
  if (!isTRUE(fit@optim$converged)) {
    jaspNg::jasp_validation_error("The model could not be estimated due to nonconvergence.")
  }
  fm_df <- suppressWarnings(as.numeric(lavaan::fitmeasures(fit, "df")))
  if (is.finite(fm_df) && fm_df < 0) {
    jaspNg::jasp_validation_error("The model could not be estimated: no degrees of freedom left.")
  }

  fit
}

.cfa_bootstrap_impl <- function(fit, bootstrap_samples, standardized, seed = NULL) {
  iseed <- if (!is.null(seed)) as.integer(seed) else NULL
  use_std <- !identical(standardized, "none")
  std_type <- switch(standardized,
    all                   = "std.all",
    latentVariables       = "std.lv",
    noExogenousCovariates = "std.nox",
    "std.all"
  )
  boot_fun <- if (!use_std) {
    function(lav_obj) {
      jaspNg::jasp_check_cancelled()
      lavaan::coef(lav_obj)
    }
  } else {
    function(lav_obj) {
      jaspNg::jasp_check_cancelled()
      suppressWarnings(lavaan::standardizedSolution(lav_obj, type = std_type))$est.std
    }
  }
  run_boot <- function() {
    tryCatch(
      suppressWarnings(lavaan::bootstrapLavaan(
        object = fit,
        R      = as.integer(bootstrap_samples),
        FUN    = boot_fun,
        iseed  = iseed,
        type   = "nonparametric"
      )),
      error = function(e) e
    )
  }
  boot_res <- jaspNg::jasp_with_optional_seed(!is.null(iseed), iseed, run_boot())
  if (inherits(boot_res, "error")) {
    jaspNg::jasp_validation_error(sprintf("Bootstrap estimation failed: %s", conditionMessage(boot_res)))
  }
  err_id <- attr(boot_res, "error.idx")
  if (length(err_id) > 0L) {
    boot_res <- boot_res[-err_id, , drop = FALSE]
  }
  fit@boot <- list(coef = boot_res)
  fit@Options$se <- "bootstrap"
  free_pars <- which(fit@ParTable$free != 0L)
  if (!use_std) {
    fit@ParTable$se[free_pars] <- apply(boot_res, 2L, stats::sd)
  } else {
    p_boot <- ncol(boot_res)
    fit@ParTable$se[seq_len(p_boot)] <- apply(boot_res, 2L, stats::sd)
    fit@boot$coef <- boot_res[, free_pars, drop = FALSE]
    std_sol <- suppressWarnings(lavaan::standardizedSolution(fit, type = std_type))
    fit@ParTable$est[seq_len(p_boot)] <- std_sol$est.std
  }
  fit
}

.step_cfa_bootstrap <- jaspNg::jasp_step(cache = "always") %jasp% function(
    lav, bootstrap_samples, standardized, seed = 1L) {
  .cfa_bootstrap_impl(lav, bootstrap_samples = bootstrap_samples, standardized = standardized, seed = seed)
}

.step_cfa_modindices <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(suppressWarnings(lavaan::modindices(lav)), error = function(e) e)
}

.step_cfa_ave <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(suppressWarnings(semTools::AVE(lav)), error = function(e) e)
}

.step_cfa_htmt <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    lav, htmt_mod, group_name = NULL, samp_cov = NULL) {
  ord_vars <- lavaan::lavNames(lav, "ov.ord")
  miss_mode <- lav@Options[["missing"]]
  if (!is.null(group_name)) {
    dl <- lavaan::lavInspect(lav, "data")
    ov_list <- lav@Data@ov.names
    gi <- match(group_name, names(dl))
    dg <- as.data.frame(dl[[group_name]])
    colnames(dg) <- ov_list[[gi]]
    return(tryCatch(
      suppressWarnings(semTools::htmt(model = htmt_mod, data = dg, missing = miss_mode, ordered = ord_vars)),
      error = function(e) NULL
    ))
  }
  if (is.null(samp_cov)) {
    d_ht <- as.data.frame(lavaan::lavInspect(lav, "data"))
    colnames(d_ht) <- lav@Data@ov.names[[1L]]
    sc_ht <- NULL
  } else {
    d_ht <- NULL
    sc_ht <- samp_cov
    colnames(sc_ht) <- rownames(sc_ht) <- lav@Data@ov.names[[1L]]
  }
  tryCatch(
    suppressWarnings(semTools::htmt(model = htmt_mod, data = d_ht, sample.cov = sc_ht, missing = miss_mode, ordered = ord_vars)),
    error = function(e) NULL
  )
}

.step_cfa_reliability <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav, latents_safe) {
  tryCatch(.cfa_reliability_coeffs(lav, latents_safe), error = function(e) e)
}

.step_cfa_predict <- jaspNg::jasp_step(cache = "auto") %jasp% function(lav) {
  tryCatch(lavaan::lavPredict(lav), error = function(e) NULL)
}

.cfa_reliability_coeffs <- function(fit, latents_safe) {
  pt <- lavaan::parTable(fit)
  loads <- pt[pt$op == "=~" & pt$block == 1L, , drop = FALSE]
  indics <- stats::setNames(lapply(latents_safe, function(f) loads$rhs[loads$lhs == f]), latents_safe)
  so_facs <- loads$rhs[loads$lhs == "SO1"]

  comps <- c(latents_safe, if (length(latents_safe) > 1L) "total", if (length(so_facs) > 0L) "SO1")
  ng <- lavaan::lavInspect(fit, "ngroups")
  empty_rel <- matrix(NA_real_, nrow = ng, ncol = length(comps), dimnames = list(NULL, comps))
  fill_mat <- function(vals) {
    out <- empty_rel
    if (is.null(vals)) return(out)
    vals_list <- if (is.data.frame(vals)) as.list(vals[setdiff(names(vals), "group")]) else as.list(vals)
    for (cc in intersect(comps, names(vals_list))) {
      out[, cc] <- as.numeric(vals_list[[cc]])
    }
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

  omega <- suppressWarnings(semTools::compRelSEM(fit, W = W_str(names(comp_indics)), true = true_list))
  if (length(alpha_comps) == 0L) {
    alpha <- NULL
  } else if (isTRUE(lavaan::lavInspect(fit, "categorical"))) {
    raw_list <- lavaan::lavInspect(fit, "data", drop.list.single.group = FALSE)
    alpha <- lapply(comp_indics[alpha_comps], function(items) {
      vapply(raw_list, function(x) {
        S <- stats::cov(x[, items, drop = FALSE], use = "pairwise.complete.obs")
        length(items) / (length(items) - 1) * (1 - sum(diag(S)) / sum(S))
      }, numeric(1L))
    })
  } else {
    alpha <- suppressWarnings(semTools::compRelSEM(fit, W = W_str(alpha_comps), tau.eq = TRUE))
  }

  list(omega = fill_mat(omega), alpha = fill_mat(alpha))
}

.cfa_translate_label <- function(x, safe_to_disp_map) {
  vapply(as.character(x), function(nm) jaspNg::jasp_safe_lookup(safe_to_disp_map, nm, default = nm),
         character(1L), USE.NAMES = FALSE)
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
      level = "info",
      title = "Confirmatory Factor Analysis"
    )
    return(report)
  }

  for (f in factors) {
    if (length(f$indicators) < 2L) {
      jaspNg::jasp_validation_error("The model could not be estimated. Ensure that factors have at least 2 observed variables.")
    }
  }

  all_indics <- unique(unlist(lapply(factors, `[[`, "indicators"), use.names = FALSE))
  grp_tok <- if (!is.null(opts$group) && nzchar(opts$group)) opts$group else ""
  has_grp <- nzchar(grp_tok)
  cols_needed <- unique(c(all_indics, if (has_grp) grp_tok))

  rescov_parsed <- .cfa_parse_rescov(opts$residuals_covarying, all_indics, data)
  if (!isTRUE(rescov_parsed$ready)) {
    report$callout(
      id = "hint",
      content = "Complete every residual covariance pair to estimate the CFA model.",
      level = "info",
      title = "Confirmatory Factor Analysis"
    )
    return(report)
  }

  sub <- data$select(cols_needed)
  df_raw <- sub$to_data_frame(include_row_id = FALSE)
  amap <- .make_alias_map(all_indics, data, prefix = "v")
  fac_names <- vapply(factors, `[[`, character(1L), "name")
  fac_titles <- vapply(factors, `[[`, character(1L), "title")
  fac_safe <- paste0("F", seq_along(factors))

  # Parse second-order factor indicators (matching title or name)
  so_raw <- opts$second_order
  so_safe <- character(0)
  if (length(so_raw) > 0L) {
    for (sr in so_raw) {
      idx <- match(sr, fac_titles)
      if (is.na(idx)) idx <- match(sr, fac_names)
      if (is.na(idx)) {
        jaspNg::jasp_validation_error(sprintf("Second-order factor indicator '%s' must correspond to a defined factor with at least 2 indicators.", sr))
      }
      so_safe <- c(so_safe, fac_safe[idx])
    }
    so_safe <- unique(so_safe)
  }

  # Lookup table: safe -> display (for both indicators, first-order factors, and SO1)
  safe_to_disp <- c(
    amap$safe_to_display,
    stats::setNames(fac_titles, fac_safe),
    c(SO1 = "Second-Order")
  )

  n_groups <- 1L
  grp_safe <- NULL
  samp_cov <- NULL
  df_safe <- NULL
  complete_mask <- rep(TRUE, nrow(df_raw))
  nrow_all <- nrow(df_raw)

  if (identical(opts$data_type, "raw")) {
    qml_type_map <- character(0)
    for (f in factors) {
      if (length(f$types) > 0L) qml_type_map[names(f$types)] <- unname(f$types)
    }
    var_types <- .infer_var_types(all_indics, df_raw, qml_types = qml_type_map)
    if (nrow(df_raw) <= length(all_indics)) {
      jaspNg::jasp_validation_error("Not more cases than number of variables. Is your data a variance-covariance matrix?")
    }
    safe_cols_list <- vector("list", length(all_indics))
    names(safe_cols_list) <- amap$safe
    for (i in seq_along(all_indics)) {
      tk <- all_indics[i]
      if (identical(var_types[i], "ordinal")) {
        safe_cols_list[[i]] <- ordered(df_raw[[tk]])
      } else {
        safe_cols_list[[i]] <- .coerce_to_numeric(df_raw[[tk]])
      }
    }
    if (has_grp) {
      gv_raw <- df_raw[[grp_tok]]
      lvls <- jaspNg::jasp_factor_levels(gv_raw, observed_only = TRUE)
      lvls <- lvls[nzchar(lvls)]
      gv <- jaspNg::jasp_format_level(gv_raw)
      if (length(lvls) < 2L) {
        grp_disp <- .disp_name(data, grp_tok)
        jaspNg::jasp_validation_error(
          sprintf("Grouping variable '%s' must have at least 2 levels.", grp_disp),
          option = "group",
          variable = grp_disp,
          code = "min_levels"
        )
      }
      safe_cols_list[["grp_col"]] <- factor(gv, levels = lvls)
      grp_safe <- "grp_col"
      n_groups <- length(lvls)
    }
    df_safe <- as.data.frame(safe_cols_list, stringsAsFactors = FALSE)
    complete_mask <- stats::complete.cases(df_safe)
  } else {
    if (has_grp) {
      jaspNg::jasp_validation_error("Multigroup CFA is not supported with variance-covariance matrix input.")
    }
    prep_cov <- .prepare_pca_efa_data(
      data        = data,
      vars        = all_indics,
      data_type   = "varianceCovariance",
      sample_size = opts$sample_size
    )
    samp_cov <- prep_cov$cov_mat
  }

  syn <- .cfa_build_syntax(
    factors      = factors,
    so_safe      = so_safe,
    rescov_pairs = rescov_parsed$pairs,
    amap         = amap,
    fac_safe     = fac_safe,
    fac_titles   = fac_titles,
    has_group    = has_grp,
    inv          = opts$invariance_testing,
    n_groups     = n_groups
  )

  if (identical(opts$data_type, "varianceCovariance") && opts$se_type %in% c("robust", "bootstrap")) {
    jaspNg::jasp_validation_error("Robust and bootstrap standard errors are not available for variance-covariance matrix input.")
  }

  lav <- .step_cfa_fit(
    mod_safe       = syn$model,
    df_safe        = df_safe,
    samp_cov       = samp_cov,
    sample_size    = opts$sample_size,
    data_type      = opts$data_type,
    grp_col        = grp_safe,
    inv_testing    = opts$invariance_testing,
    mean_structure = opts$mean_structure,
    mean_fixed     = opts$mean_structure_intercept_fixed_to_zero,
    model_id       = opts$model_identification,
    factors_uncorr = opts$factors_uncorrelated,
    mimic          = opts$package_mimiced,
    estimator      = opts$estimator,
    se_type        = if (identical(opts$se_type, "bootstrap")) "standard" else opts$se_type,
    na_action      = opts$na_action
  )

  if (identical(opts$se_type, "bootstrap")) {
    lav <- if (isTRUE(opts$set_seed)) {
      .step_cfa_bootstrap(
        lav               = lav,
        bootstrap_samples = as.integer(opts$bootstrap_samples),
        standardized      = opts$standardized,
        seed              = as.integer(opts$seed)
      )
    } else {
      .cfa_bootstrap_impl(
        fit               = lav,
        bootstrap_samples = as.integer(opts$bootstrap_samples),
        standardized      = opts$standardized,
        seed              = NULL
      )
    }
  }

  fit_opts <- lavaan::lavInspect(lav, "options")
  fm <- lavaan::fitmeasures(lav)
  ordered_vars <- isTRUE(lavaan::lavInspect(lav, "categorical"))
  has_robust_test <- !all(fit_opts$test == "standard")
  use_scaled <- ("chisq.scaled" %in% names(fm)) && is.finite(fm[["chisq.scaled"]]) && (ordered_vars || has_robust_test)

  # 1. Main Chi-square Test table
  test_names <- fit_opts$test
  if (length(test_names) > 1L) test_names <- test_names[test_names != "standard"]
  fn_main <- sprintf("The estimator is %s. The test statistic is %s. The standard error method is %s.",
                     fit_opts$estimator, paste(test_names, collapse = ", "), fit_opts$se)
  if (use_scaled && identical(opts$se_type, "standard") && ordered_vars) {
    fn_main <- paste("You may consider changing the standard error method to 'robust'.", fn_main)
  }

  if (use_scaled) {
    chi_rows <- list(
      list(model = "Baseline model", chisq = as.numeric(fm[["baseline.chisq.scaled"]]), df = as.integer(round(fm[["baseline.df.scaled"]])), pvalue = NULL),
      list(model = "Factor model",   chisq = as.numeric(fm[["chisq.scaled"]]),          df = as.integer(round(fm[["df.scaled"]])),          pvalue = as.numeric(fm[["pvalue.scaled"]]))
    )
  } else {
    chi_rows <- list(
      list(model = "Baseline model", chisq = as.numeric(fm[["baseline.chisq"]]), df = as.integer(round(fm[["baseline.df"]])), pvalue = NULL),
      list(model = "Factor model",   chisq = as.numeric(fm[["chisq"]]),          df = as.integer(round(fm[["df"]])),          pvalue = as.numeric(fm[["pvalue"]]))
    )
  }

  report$table(
    id = "fit/chisq",
    title = "Chi-square test",
    columns = list(
      jaspNg::jasp_col("model", "Model", "string"),
      jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("pvalue", "p", "pvalue")
    ),
    rows = chi_rows,
    footnotes = fn_main
  )

  # 2. Additional Fit Measures
  if (isTRUE(opts$fit_measures)) {
    get_fm <- function(k, alt = NULL) {
      if (k %in% names(fm) && is.finite(fm[[k]])) return(as.numeric(fm[[k]]))
      if (!is.null(alt) && alt %in% names(fm) && is.finite(fm[[alt]])) return(as.numeric(fm[[alt]]))
      v <- tryCatch(as.numeric(lavaan::fitmeasures(lav, k)), error = function(e) NA_real_)
      if (is.finite(v)) v else NA_real_
    }

    if (use_scaled) {
      idx_rows <- list(
        list(index = "Comparative Fit Index (CFI)",              value = get_fm("cfi.scaled", "cfi")),
        list(index = "Tucker-Lewis Index (TLI)",                 value = get_fm("tli.scaled", "tli")),
        list(index = "Bentler-Bonett Non-normed Fit Index (NNFI)", value = get_fm("nnfi.scaled", "nnfi")),
        list(index = "Bentler-Bonett Normed Fit Index (NFI)",    value = get_fm("nfi.scaled", "nfi")),
        list(index = "Parsimony Normed Fit Index (PNFI)",        value = get_fm("pnfi")),
        list(index = "Bollen's Relative Fit Index (RFI)",        value = get_fm("rfi.scaled", "rfi")),
        list(index = "Bollen's Incremental Fit Index (IFI)",     value = get_fm("ifi.scaled", "ifi")),
        list(index = "Relative Noncentrality Index (RNI)",       value = get_fm("rni.scaled", "rni"))
      )
      idx_fn <- if (ordered_vars) {
        "Except for the PNFI, the fit indices are scaled because of categorical variables in the data."
      } else {
        "Except for the PNFI, the fit indices are scaled because a robust estimator was used."
      }
    } else {
      idx_rows <- list(
        list(index = "Comparative Fit Index (CFI)",              value = get_fm("cfi")),
        list(index = "Tucker-Lewis Index (TLI)",                 value = get_fm("tli")),
        list(index = "Bentler-Bonett Non-normed Fit Index (NNFI)", value = get_fm("nnfi")),
        list(index = "Bentler-Bonett Normed Fit Index (NFI)",    value = get_fm("nfi")),
        list(index = "Parsimony Normed Fit Index (PNFI)",        value = get_fm("pnfi")),
        list(index = "Bollen's Relative Fit Index (RFI)",        value = get_fm("rfi")),
        list(index = "Bollen's Incremental Fit Index (IFI)",     value = get_fm("ifi")),
        list(index = "Relative Noncentrality Index (RNI)",       value = get_fm("rni"))
      )
      idx_fn <- NULL
    }
    report$table(
      id = "fit/indices",
      title = "Fit indices",
      columns = list(jaspNg::jasp_col("index", "Index", "string"), jaspNg::jasp_col("value", "Value", "number")),
      rows = idx_rows,
      footnotes = idx_fn
    )

    ic_rows <- list(
      list(index = "Log-likelihood",                        value = get_fm("logl")),
      list(index = "Number of free parameters",             value = get_fm("npar")),
      list(index = "Akaike (AIC)",                          value = get_fm("aic")),
      list(index = "Bayesian (BIC)",                        value = get_fm("bic")),
      list(index = "Sample-size adjusted Bayesian (SSABIC)", value = get_fm("bic2"))
    )
    ic_fn <- if (all(is.na(c(get_fm("logl"), get_fm("aic"), get_fm("bic"))))) {
      "Information criteria are only available with ML-type estimators."
    } else NULL
    report$table(
      id = "fit/ic",
      title = "Information criteria",
      columns = list(jaspNg::jasp_col("index", "", "string"), jaspNg::jasp_col("value", "Value", "number")),
      rows = ic_rows,
      footnotes = ic_fn
    )

    oth_rows <- if (use_scaled) {
      list(
        list(index = "Root mean square error of approximation (RMSEA)", value = get_fm("rmsea.scaled", "rmsea")),
        list(index = "RMSEA 90% CI lower bound",                        value = get_fm("rmsea.ci.lower.scaled", "rmsea.ci.lower")),
        list(index = "RMSEA 90% CI upper bound",                        value = get_fm("rmsea.ci.upper.scaled", "rmsea.ci.upper")),
        list(index = "RMSEA p-value",                                   value = get_fm("rmsea.pvalue.scaled", "rmsea.pvalue")),
        list(index = "Standardized root mean square residual (SRMR)",   value = get_fm("srmr")),
        list(index = "Hoelter's critical N (\u03b1 = .05)",              value = get_fm("cn_05")),
        list(index = "Hoelter's critical N (\u03b1 = .01)",              value = get_fm("cn_01")),
        list(index = "Goodness of fit index (GFI)",                     value = get_fm("gfi_lisrel", "gfi")),
        list(index = "McDonald fit index (MFI)",                        value = get_fm("mfi")),
        list(index = "Expected cross validation index (ECVI)",          value = get_fm("ecvi"))
      )
    } else {
      list(
        list(index = "Root mean square error of approximation (RMSEA)", value = get_fm("rmsea")),
        list(index = "RMSEA 90% CI lower bound",                        value = get_fm("rmsea.ci.lower")),
        list(index = "RMSEA 90% CI upper bound",                        value = get_fm("rmsea.ci.upper")),
        list(index = "RMSEA p-value",                                   value = get_fm("rmsea.pvalue")),
        list(index = "Standardized root mean square residual (SRMR)",   value = get_fm("srmr")),
        list(index = "Hoelter's critical N (\u03b1 = .05)",              value = get_fm("cn_05")),
        list(index = "Hoelter's critical N (\u03b1 = .01)",              value = get_fm("cn_01")),
        list(index = "Goodness of fit index (GFI)",                     value = get_fm("gfi_lisrel", "gfi")),
        list(index = "McDonald fit index (MFI)",                        value = get_fm("mfi")),
        list(index = "Expected cross validation index (ECVI)",          value = get_fm("ecvi"))
      )
    }
    oth_fn <- if (use_scaled) {
      if (ordered_vars) "The RMSEA results are scaled because of categorical variables in the data."
      else "The RMSEA results are scaled because a robust estimator was used."
    } else NULL
    report$table(
      id = "fit/others",
      title = "Other fit measures",
      columns = list(jaspNg::jasp_col("index", "Metric", "string"), jaspNg::jasp_col("value", "Value", "number")),
      rows = oth_rows,
      footnotes = oth_fn
    )
  }

  # 3. KMO & Bartlett's tests
  if (isTRUE(opts$kaiser_meyer_olkin_test) || isTRUE(opts$bartlett_test)) {
    cov_impl <- lavaan::fitted(lav)
    cov_res  <- lavaan::resid(lav)
    if (has_grp) {
      grp_labs <- names(cov_impl)
      ind_safe <- colnames(cov_impl[[1L]]$cov)
      ind_disp <- c(.cfa_translate_label(ind_safe, safe_to_disp), "Overall")
      if (isTRUE(opts$kaiser_meyer_olkin_test)) {
        kmo_cols <- c(list(jaspNg::jasp_col("indicator", "Indicator", "string")),
                      lapply(seq_along(grp_labs), function(gi) jaspNg::jasp_col(paste0("g", gi), grp_labs[gi], "number", overtitle = "MSA")))
        kmo_mats <- lapply(grp_labs, function(gl) {
          kr <- .step_kmo(jaspStatsNg::js_cov2cor(cov_impl[[gl]]$cov + cov_res[[gl]]$cov), is_cor = TRUE)
          c(as.numeric(kr$MSAi), as.numeric(kr$MSA))
        })
        kmo_rows <- lapply(seq_along(ind_disp), function(ri) {
          r <- list(indicator = ind_disp[ri])
          for (gi in seq_along(grp_labs)) r[[paste0("g", gi)]] <- kmo_mats[[gi]][ri]
          r
        })
        report$table(id = "assumptions/kmo", title = "Kaiser-Meyer-Olkin (KMO) test", columns = kmo_cols, rows = kmo_rows)
      }
      if (isTRUE(opts$bartlett_test)) {
        ns <- lavaan::lavInspect(lav, what = "nobs")
        b_cols <- list()
        b_row <- list()
        for (gi in seq_along(grp_labs)) {
          gl <- grp_labs[gi]
          br <- .step_bartlett(jaspStatsNg::js_cov2cor(cov_impl[[gl]]$cov + cov_res[[gl]]$cov), n_obs = ns[gi])
          b_cols <- c(b_cols, list(
            jaspNg::jasp_col(paste0("chisq_", gi), "\u03a7\u00b2", "number", overtitle = gl),
            jaspNg::jasp_col(paste0("df_", gi), "df", "int", overtitle = gl),
            jaspNg::jasp_col(paste0("p_", gi), "p", "pvalue", overtitle = gl)
          ))
          b_row[[paste0("chisq_", gi)]] <- as.numeric(br$chisq)
          b_row[[paste0("df_", gi)]]    <- as.integer(round(br$df))
          b_row[[paste0("p_", gi)]]     <- as.numeric(br$p.value)
        }
        report$table(id = "assumptions/bartlett", title = "Bartlett's test of sphericity", columns = b_cols, rows = list(b_row))
      }
    } else {
      obs_cor <- jaspStatsNg::js_cov2cor(cov_impl$cov + cov_res$cov)
      if (isTRUE(opts$kaiser_meyer_olkin_test)) {
        kr <- .step_kmo(obs_cor, is_cor = TRUE)
        vars_k <- names(kr$MSAi)
        disp_k <- c(.cfa_translate_label(vars_k, safe_to_disp), "Overall")
        vals_k <- c(as.numeric(kr$MSAi), as.numeric(kr$MSA))
        kmo_rows <- lapply(seq_along(disp_k), function(ri) list(indicator = disp_k[ri], msa = vals_k[ri]))
        report$table(
          id = "assumptions/kmo",
          title = "Kaiser-Meyer-Olkin (KMO) test",
          columns = list(
            jaspNg::jasp_col("indicator", "Indicator", "string"),
            jaspNg::jasp_col("msa", "MSA", "number")
          ),
          rows = kmo_rows
        )
      }
      if (isTRUE(opts$bartlett_test)) {
        n_lav <- lavaan::lavInspect(lav, what = "nobs")
        br <- .step_bartlett(obs_cor, n_obs = n_lav)
        .emit_bartlett_table(report, br)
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
        for (gi in seq_along(lvls)) r[[paste0("g", gi)]] <- as.numeric(r2_res[[gi]][ri])
        r
      })
    } else {
      vnames <- .cfa_translate_label(names(r2_res), safe_to_disp)
      r2_cols <- list(jaspNg::jasp_col("variable", "Variable", "string"), jaspNg::jasp_col("r2", "R\u00b2", "number"))
      r2_rows <- lapply(seq_along(vnames), function(ri) list(variable = vnames[ri], r2 = as.numeric(r2_res[ri])))
    }
    report$table(id = "r_squared", title = "R-Squared", columns = r2_cols, rows = r2_rows)
  }

  # 5. Parameter Estimates Tables
  ci_lvl <- opts$ci_level
  ci_ot <- sprintf("%g%% Confidence Interval", round(ci_lvl * 100, 2))
  want_std <- !identical(opts$standardized, "none")
  std_type <- switch(opts$standardized,
    latentVariables       = "std.lv",
    all                   = "std.all",
    noExogenousCovariates = "std.nox",
    "std.all"
  )

  pe_unstd <- suppressWarnings(as.data.frame(lavaan::parameterEstimates(
    lav, remove.eq = FALSE, remove.system.eq = TRUE, remove.ineq = FALSE,
    remove.def = FALSE, add.attributes = TRUE, boot.ci.type = "perc", level = ci_lvl
  )))
  std_sol_all <- NULL
  if (want_std && !identical(opts$se_type, "bootstrap")) {
    pe_df <- suppressWarnings(as.data.frame(lavaan::standardizedSolution(
      lav, level = ci_lvl, type = std_type, remove.eq = FALSE, remove.ineq = FALSE, remove.def = FALSE
    )))
    pe_df$est <- as.numeric(pe_df$est.std)
    if (identical(std_type, "std.all")) std_sol_all <- pe_df
  } else {
    pe_df <- pe_unstd
  }

  grp_labs <- if (has_grp) lav@Data@group.label else NULL
  boot_fn <- if (identical(opts$se_type, "bootstrap") && !is.null(lav@boot$coef) && nrow(lav@boot$coef) < opts$bootstrap_samples) {
    sprintf("Not all bootstrap samples were successful: CI based on %.0f samples.", nrow(lav@boot$coef))
  } else NULL

  build_pe_rows <- function(sub_df, cols_keep, op_sym = NULL) {
    if (nrow(sub_df) == 0L) return(list())
    lapply(seq_len(nrow(sub_df)), function(ri) {
      r <- list()
      if (has_grp) {
        gi <- sub_df$group[ri]
        r$group <- if (!is.null(gi) && gi >= 1L && gi <= length(grp_labs)) grp_labs[gi] else ""
      }
      r$lhs <- .cfa_translate_label(sub_df$lhs[ri], safe_to_disp)
      if (!is.null(op_sym)) r$op <- op_sym
      if ("rhs" %in% cols_keep) r$rhs <- .cfa_translate_label(sub_df$rhs[ri], safe_to_disp)
      r$est <- as.numeric(sub_df$est[ri])
      r$se <- as.numeric(sub_df$se[ri])
      r$z <- if (is.finite(sub_df$z[ri])) as.numeric(sub_df$z[ri]) else NULL
      r$pvalue <- if (is.finite(sub_df$pvalue[ri])) as.numeric(sub_df$pvalue[ri]) else NULL
      r$ci_lower <- if (is.finite(sub_df$ci.lower[ri])) as.numeric(sub_df$ci.lower[ri]) else NULL
      r$ci_upper <- if (is.finite(sub_df$ci.upper[ri])) as.numeric(sub_df$ci.upper[ri]) else NULL
      r
    })
  }

  pe_stat_cols <- function(include_rhs = TRUE, lhs_title = "Factor", rhs_title = "Indicator", include_op = FALSE) {
    cols <- list()
    if (has_grp) cols <- c(cols, list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE)))
    cols <- c(cols, list(jaspNg::jasp_col("lhs", lhs_title, "string", combine_above = !include_op && include_rhs)))
    if (include_op) cols <- c(cols, list(jaspNg::jasp_col("op", "", "string")))
    if (include_rhs) cols <- c(cols, list(jaspNg::jasp_col("rhs", rhs_title, "string")))
    cols <- c(cols, list(
      jaspNg::jasp_col("est", if (want_std) "Std. estimate" else "Estimate", "number"),
      jaspNg::jasp_col("se", "Std. Error", "number"),
      jaspNg::jasp_col("z", "z-value", "number"),
      jaspNg::jasp_col("pvalue", "p", "pvalue"),
      jaspNg::jasp_col("ci_lower", "Lower", "number", overtitle = ci_ot),
      jaspNg::jasp_col("ci_upper", "Upper", "number", overtitle = ci_ot)
    ))
    cols
  }

  # First-order factor loadings
  fl1 <- pe_df[pe_df$op == "=~" & !(pe_df$rhs %in% fac_safe), , drop = FALSE]
  report$table(
    id = "estimates/loadings",
    title = "Factor loadings",
    columns = pe_stat_cols(include_rhs = TRUE, lhs_title = "Factor", rhs_title = "Indicator"),
    rows = build_pe_rows(fl1, c("lhs", "rhs")),
    footnotes = boot_fn
  )

  # Second-order factor loadings
  if (length(so_safe) > 0L) {
    fl2 <- pe_df[pe_df$op == "=~" & (pe_df$rhs %in% fac_safe), , drop = FALSE]
    report$table(
      id = "estimates/second_order_loadings",
      title = "Second-order factor loadings",
      columns = pe_stat_cols(include_rhs = TRUE, lhs_title = "Factor", rhs_title = "Indicator"),
      rows = build_pe_rows(fl2, c("lhs", "rhs")),
      footnotes = boot_fn
    )
  }

  # Factor variances
  fv <- pe_df[pe_df$op == "~~" & (pe_df$lhs %in% c(fac_safe, "SO1")) & pe_df$lhs == pe_df$rhs, , drop = FALSE]
  report$table(
    id = "estimates/factor_variances",
    title = "Factor variances",
    columns = pe_stat_cols(include_rhs = FALSE, lhs_title = "Factor"),
    rows = build_pe_rows(fv, "lhs"),
    footnotes = boot_fn
  )

  # Factor covariances
  has_multi_top <- (length(so_safe) > 1L) || (length(so_safe) == 0L && length(factors) > 1L)
  if (!isTRUE(opts$factors_uncorrelated) && has_multi_top) {
    fc <- pe_df[pe_df$op == "~~" & (pe_df$lhs %in% fac_safe) & pe_df$lhs != pe_df$rhs, , drop = FALSE]
    if (nrow(fc) > 0L) {
      report$table(
        id = "estimates/factor_covariances",
        title = "Factor covariances",
        columns = pe_stat_cols(include_rhs = TRUE, lhs_title = "", rhs_title = "", include_op = TRUE),
        rows = build_pe_rows(fc, c("lhs", "rhs"), op_sym = "\u2194"),
        footnotes = boot_fn
      )
    }
  }

  # Residual variances
  rv <- pe_df[pe_df$op == "~~" & !(pe_df$lhs %in% c(fac_safe, "SO1")) & pe_df$lhs == pe_df$rhs, , drop = FALSE]
  report$table(
    id = "estimates/residual_variances",
    title = "Residual variances",
    columns = pe_stat_cols(include_rhs = FALSE, lhs_title = "Indicator"),
    rows = build_pe_rows(rv, "lhs"),
    footnotes = boot_fn
  )

  # Residual covariances
  if (length(rescov_parsed$pairs) > 0L) {
    rc <- pe_df[pe_df$op == "~~" & !(pe_df$lhs %in% c(fac_safe, "SO1")) & pe_df$lhs != pe_df$rhs, , drop = FALSE]
    if (nrow(rc) > 0L) {
      report$table(
        id = "estimates/residual_covariances",
        title = "Residual covariances",
        columns = pe_stat_cols(include_rhs = TRUE, lhs_title = "", rhs_title = "", include_op = TRUE),
        rows = build_pe_rows(rc, c("lhs", "rhs"), op_sym = "\u2194"),
        footnotes = boot_fn
      )
    }
  }

  # Intercepts (emit whenever fitted model includes a mean structure)
  if (any(pe_df$op == "~1")) {
    if (has_grp || isTRUE(opts$mean_structure)) {
      fi <- pe_df[pe_df$op == "~1" & (pe_df$lhs %in% fac_safe), , drop = FALSE]
      if (nrow(fi) > 0L) {
        report$table(
          id = "estimates/factor_intercepts",
          title = "Factor Intercepts",
          columns = pe_stat_cols(include_rhs = FALSE, lhs_title = "Factor"),
          rows = build_pe_rows(fi, "lhs"),
          footnotes = boot_fn
        )
      }
    }
    vi <- pe_df[pe_df$op == "~1" & !(pe_df$lhs %in% c(fac_safe, "SO1")), , drop = FALSE]
    if (nrow(vi) > 0L) {
      report$table(
        id = "estimates/intercepts",
        title = "Intercepts",
        columns = pe_stat_cols(include_rhs = FALSE, lhs_title = "Indicator"),
        rows = build_pe_rows(vi, "lhs"),
        footnotes = boot_fn
      )
    }
  }

  # Thresholds
  if ("|" %in% pe_df$op) {
    th <- pe_df[pe_df$op == "|", , drop = FALSE]
    report$table(
      id = "estimates/thresholds",
      title = "Thresholds",
      columns = pe_stat_cols(include_rhs = TRUE, lhs_title = "Indicator", rhs_title = "Threshold"),
      rows = build_pe_rows(th, c("lhs", "rhs")),
      footnotes = boot_fn
    )
  }

  # 6. AVE / HTMT / Reliability
  if (isTRUE(opts$average_variance_extracted)) {
    ave_res <- .step_cfa_ave(lav)
    if (!inherits(ave_res, "error")) {
      if (has_grp) {
        ave_mat <- ave_res[, -1L, drop = FALSE]
        ave_rows <- list()
        for (gi in seq_along(grp_labs)) {
          for (fi in seq_along(fac_titles)) {
            ave_rows[[length(ave_rows) + 1L]] <- list(group = grp_labs[gi], factor = fac_titles[fi], ave = as.numeric(ave_mat[gi, fi]))
          }
        }
        ave_cols <- list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE),
                         jaspNg::jasp_col("factor", "Factor", "string"),
                         jaspNg::jasp_col("ave", "AVE", "number"))
      } else {
        ave_rows <- lapply(seq_along(fac_titles), function(fi) list(factor = fac_titles[fi], ave = as.numeric(ave_res[fi])))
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
            v <- as.numeric(hr[ri, ci])
            row[[paste0("f", ci)]] <- if (is.finite(v)) v else NULL
          }
          ht_rows[[length(ht_rows) + 1L]] <- row
        }
      }
      if (length(ht_rows) > 0L) report$table(id = "htmt", title = "Heterotrait-monotrait ratio", columns = ht_cols, rows = ht_rows)
    } else {
      sc_ht <- if (identical(opts$data_type, "raw")) NULL else samp_cov
      hr <- .step_cfa_htmt(lav = lav, htmt_mod = htmt_mod, group_name = NULL, samp_cov = sc_ht)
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
      comp_names <- colnames(rel$omega)
      comp_disp <- vapply(comp_names, function(cn) {
        if (identical(cn, "total")) "Total" else jaspNg::jasp_safe_lookup(safe_to_disp, cn, default = cn)
      }, character(1L))
      rel_cols <- list()
      if (has_grp) rel_cols <- c(rel_cols, list(jaspNg::jasp_col("group", "Group", "string", combine_above = TRUE)))
      rel_cols <- c(rel_cols, list(
        jaspNg::jasp_col("factor", "", "string"),
        jaspNg::jasp_col("omega", "Coefficient \u03c9", "number"),
        jaspNg::jasp_col("alpha", "Coefficient \u03b1", "number")
      ))
      rel_rows <- list()
      for (gi in seq_len(nrow(rel$omega))) {
        for (ci in seq_along(comp_disp)) {
          r <- list()
          if (has_grp) r$group <- grp_labs[gi]
          r$factor <- comp_disp[ci]
          ov <- as.numeric(rel$omega[gi, ci])
          av <- as.numeric(rel$alpha[gi, ci])
          r$omega <- if (is.finite(ov)) ov else NULL
          r$alpha <- if (is.finite(av)) av else NULL
          rel_rows[[length(rel_rows) + 1L]] <- r
        }
      }
      report$table(id = "reliability", title = "Reliability", columns = rel_cols, rows = rel_rows)
    }
  }

  # 7. Implied & Residual Covariance Matrices
  if (isTRUE(opts$implied_covariance_matrix)) {
    fv <- lavaan::fitted.values(lav)
    if (has_grp) {
      for (gi in seq_along(grp_labs)) {
        ic <- fv[[grp_labs[gi]]]$cov
        disp_lbls <- .cfa_translate_label(colnames(ic), safe_to_disp)
        .emit_matrix_table(report, paste0("implied_cov/g", gi), sprintf("Implied covariance matrix \u2014 %s", grp_labs[gi]),
                           ic, disp_lbls, lower_tri_only = TRUE)
      }
    } else {
      ic <- fv$cov
      disp_lbls <- .cfa_translate_label(colnames(ic), safe_to_disp)
      .emit_matrix_table(report, "implied_cov", "Implied covariance matrix", ic, disp_lbls, lower_tri_only = TRUE)
    }
  }

  if (isTRUE(opts$residual_covariance_matrix)) {
    rv_cov <- lavaan::residuals(lav)
    if (has_grp) {
      for (gi in seq_along(grp_labs)) {
        rc <- rv_cov[[grp_labs[gi]]]$cov
        disp_lbls <- .cfa_translate_label(colnames(rc), safe_to_disp)
        .emit_matrix_table(report, paste0("residual_cov/g", gi), sprintf("Residual covariance matrix \u2014 %s", grp_labs[gi]),
                           rc, disp_lbls, lower_tri_only = TRUE)
      }
    } else {
      rc <- rv_cov$cov
      disp_lbls <- .cfa_translate_label(colnames(rc), safe_to_disp)
      .emit_matrix_table(report, "residual_cov", "Residual covariance matrix", rc, disp_lbls, lower_tri_only = TRUE)
    }
  }

  # 8. Modification Indices
  if (isTRUE(opts$modification_indices)) {
    mi_df <- .step_cfa_modindices(lav)
    if (inherits(mi_df, "error")) {
      report$callout(id = "mod_indices/error", content = conditionMessage(mi_df), level = "warning", title = "Modification Indices")
    } else {
      mi_df <- as.data.frame(mi_df)
      cutoff <- opts$modification_indices_cutoff
      emit_mi_group <- function(sub_mi, id_pref, title_suff = "") {
        foc <- sub_mi[sub_mi$op == "=~" & (sub_mi$lhs %in% fac_safe) & !(sub_mi$rhs %in% fac_safe) & sub_mi$mi > cutoff, , drop = FALSE]
        rec <- sub_mi[sub_mi$op == "~~" & !(sub_mi$lhs %in% c(fac_safe, "SO1")) & !(sub_mi$rhs %in% c(fac_safe, "SO1")) & sub_mi$mi > cutoff, , drop = FALSE]
        any_emitted <- FALSE
        if (nrow(foc) > 0L) {
          foc <- foc[order(foc$mi, decreasing = TRUE), , drop = FALSE]
          rows <- lapply(seq_len(nrow(foc)), function(i) list(
            lhs = .cfa_translate_label(foc$lhs[i], safe_to_disp),
            op  = "\u2192",
            rhs = .cfa_translate_label(foc$rhs[i], safe_to_disp),
            mi  = as.numeric(foc$mi[i]),
            epc = as.numeric(foc$epc[i])
          ))
          report$table(
            id = paste0(id_pref, "/cross_loadings"),
            title = paste0("Cross-loadings", title_suff),
            columns = list(
              jaspNg::jasp_col("lhs", "", "string"),
              jaspNg::jasp_col("op", "", "string"),
              jaspNg::jasp_col("rhs", "", "string"),
              jaspNg::jasp_col("mi", "Mod. Ind.", "number"),
              jaspNg::jasp_col("epc", "EPC", "number")
            ),
            rows = rows
          )
          any_emitted <- TRUE
        }
        if (nrow(rec) > 0L) {
          rec <- rec[order(rec$mi, decreasing = TRUE), , drop = FALSE]
          rows <- lapply(seq_len(nrow(rec)), function(i) list(
            lhs = .cfa_translate_label(rec$lhs[i], safe_to_disp),
            op  = "\u2194",
            rhs = .cfa_translate_label(rec$rhs[i], safe_to_disp),
            mi  = as.numeric(rec$mi[i]),
            epc = as.numeric(rec$epc[i])
          ))
          report$table(
            id = paste0(id_pref, "/residual_cov"),
            title = paste0("Residual covariances", title_suff),
            columns = list(
              jaspNg::jasp_col("lhs", "", "string"),
              jaspNg::jasp_col("op", "", "string"),
              jaspNg::jasp_col("rhs", "", "string"),
              jaspNg::jasp_col("mi", "Mod. Ind.", "number"),
              jaspNg::jasp_col("epc", "EPC", "number")
            ),
            rows = rows
          )
          any_emitted <- TRUE
        }
        if (!any_emitted) {
          report$callout(
            id = paste0(id_pref, "/none"),
            content = sprintf("No modification index was above the cutoff (%.2f).", cutoff),
            level = "info",
            title = paste0("Modification Indices", title_suff)
          )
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
      if (!is.null(std_sol_all)) std_sol_all else suppressWarnings(as.data.frame(lavaan::standardizedSolution(lav, type = "std.all")))
    } else {
      pe_unstd
    }
    if (!("est" %in% names(pe_plot)) && ("est.std" %in% names(pe_plot))) {
      pe_plot$est <- pe_plot$est.std
    }

    build_group_path <- function(g_idx) {
      sub_p <- if (has_grp) pe_plot[pe_plot$group == g_idx, , drop = FALSE] else pe_plot
      L <- matrix(0, nrow = length(amap$safe), ncol = length(fac_safe))
      fl <- sub_p[sub_p$op == "=~" & !(sub_p$rhs %in% fac_safe), , drop = FALSE]
      for (ri in seq_len(nrow(fl))) {
        ii <- match(fl$rhs[ri], amap$safe)
        fi <- match(fl$lhs[ri], fac_safe)
        if (!is.na(ii) && !is.na(fi)) L[ii, fi] <- as.numeric(fl$est[ri])
      }
      fcor <- NULL
      if (!isTRUE(opts$factors_uncorrelated) && length(fac_safe) >= 2L && length(so_safe) == 0L) {
        fcor <- diag(length(fac_safe))
        fc_sub <- sub_p[sub_p$op == "~~" & (sub_p$lhs %in% fac_safe) & sub_p$lhs != sub_p$rhs, , drop = FALSE]
        for (ri in seq_len(nrow(fc_sub))) {
          a <- match(fc_sub$lhs[ri], fac_safe); b <- match(fc_sub$rhs[ri], fac_safe)
          if (!is.na(a) && !is.na(b)) fcor[a, b] <- fcor[b, a] <- as.numeric(fc_sub$est[ri])
        }
      }
      rv_sub <- sub_p[sub_p$op == "~~" & (sub_p$lhs %in% amap$safe) & sub_p$lhs == sub_p$rhs, , drop = FALSE]
      rvec <- rep(NA_real_, length(amap$safe))
      for (ri in seq_len(nrow(rv_sub))) {
        ii <- match(rv_sub$lhs[ri], amap$safe)
        if (!is.na(ii)) rvec[ii] <- as.numeric(rv_sub$est[ri])
      }
      lv_sub <- sub_p[sub_p$op == "~~" & (sub_p$lhs %in% fac_safe) & sub_p$lhs == sub_p$rhs, , drop = FALSE]
      lv_vec <- rep(NA_real_, length(fac_safe))
      for (ri in seq_len(nrow(lv_sub))) {
        fi <- match(lv_sub$lhs[ri], fac_safe)
        if (!is.na(fi)) lv_vec[fi] <- as.numeric(lv_sub$est[ri])
      }
      ivec <- NULL
      lm_vec <- NULL
      if (isTRUE(opts$path_plot_mean) && any(sub_p$op == "~1")) {
        iv_sub <- sub_p[sub_p$op == "~1" & (sub_p$lhs %in% amap$safe), , drop = FALSE]
        ivec <- rep(NA_real_, length(amap$safe))
        for (ri in seq_len(nrow(iv_sub))) {
          ii <- match(iv_sub$lhs[ri], amap$safe)
          if (!is.na(ii)) ivec[ii] <- as.numeric(iv_sub$est[ri])
        }
        lm_sub <- sub_p[sub_p$op == "~1" & (sub_p$lhs %in% fac_safe), , drop = FALSE]
        if (nrow(lm_sub) > 0L) {
          lm_vec <- rep(NA_real_, length(fac_safe))
          for (ri in seq_len(nrow(lm_sub))) {
            fi <- match(lm_sub$lhs[ri], fac_safe)
            if (!is.na(fi)) lm_vec[fi] <- as.numeric(lm_sub$est[ri])
          }
        }
      }
      so_arg <- NULL
      if (length(so_safe) > 0L) {
        fl2_sub <- sub_p[sub_p$op == "=~" & (sub_p$lhs == "SO1") & (sub_p$rhs %in% fac_safe), , drop = FALSE]
        idx_s <- match(fl2_sub$rhs, fac_safe)
        ok_s <- !is.na(idx_s)
        if (any(ok_s)) {
          so_arg <- list(label = "Second-Order", indices = idx_s[ok_s], weights = as.numeric(fl2_sub$est[ok_s]))
        }
      }
      p_w <- max(540L, as.integer(opts$plot_width))
      p_h <- if (length(so_safe) > 0L && !isTRUE(opts$path_plot_rotated)) 460L else 360L
      list(
        spec = .plot_path_diagram(
          loadings_mat       = L,
          factor_labels      = fac_titles,
          indicator_labels   = amap$display,
          factor_cor         = fcor,
          resid_var          = rvec,
          latent_var         = lv_vec,
          second_order       = so_arg,
          intercepts         = ivec,
          latent_means       = lm_vec,
          cutoff             = 1e-6,
          show_params        = isTRUE(opts$path_plot_parameter),
          show_variances     = isTRUE(opts$path_plot_variance),
          show_means         = isTRUE(opts$path_plot_mean),
          rotated            = isTRUE(opts$path_plot_rotated),
          font_size          = round(10 * opts$path_plot_font_size),
          reorder_indicators = FALSE,
          width              = p_w,
          height             = p_h
        ),
        width = p_w, height = p_h
      )
    }

    if (has_grp) {
      for (gi in seq_along(grp_labs)) {
        res_p <- build_group_path(gi)
        if (!is.null(res_p$spec)) {
          report$plot(paste0("plots/path_g", gi), sprintf("Model plot \u2014 %s", grp_labs[gi]),
                      res_p$spec, width = res_p$width, height = res_p$height)
        }
      }
    } else {
      res_p <- build_group_path(1L)
      if (!is.null(res_p$spec)) {
        report$plot("plots/path", "Model plot", res_p$spec, width = res_p$width, height = res_p$height)
      }
    }
  }

  if (isTRUE(opts$misfit_plot)) {
    rescor <- lavaan::residuals(lav, type = "cor")
    wh <- max(320L, as.integer(50L + 50L * length(amap$display)))
    if (has_grp) {
      for (gi in seq_along(grp_labs)) {
        cc <- rescor[[gi]]$cov
        disp_lbls <- .cfa_translate_label(colnames(cc), safe_to_disp)
        hm <- .plot_misfit_heatmap(cc, disp_lbls, width = wh, height = wh)
        if (!is.null(hm)) report$plot(paste0("plots/misfit_g", gi), sprintf("Misfit plot \u2014 %s", grp_labs[gi]), hm, width = wh, height = wh)
      }
    } else {
      cc <- rescor$cov
      disp_lbls <- .cfa_translate_label(colnames(cc), safe_to_disp)
      hm <- .plot_misfit_heatmap(cc, disp_lbls, width = wh, height = wh)
      if (!is.null(hm)) report$plot("plots/misfit", "Misfit plot", hm, width = wh, height = wh)
    }
  }

  # 10. Lavaan Syntax Code Block
  if (isTRUE(opts$lavaan_syntax)) {
    report$code("syntax", syn$display, language = "r", title = "Model syntax")
  }

  # 11. Save factor scores to dataset
  if (isTRUE(opts$factor_score_saved_to_data) && identical(opts$data_type, "raw")) {
    sc <- .step_cfa_predict(lav)
    if (!is.null(sc)) {
      if (has_grp && is.list(sc)) {
        for (gi in seq_along(grp_labs)) {
          g_mask <- as.character(df_safe$grp_col) == grp_labs[gi]
          if (identical(opts$na_action, "listwise")) g_mask <- g_mask & complete_mask
          sc_mat <- sc[[gi]]
          col_fnames <- .cfa_translate_label(colnames(sc_mat), safe_to_disp)
          .emit_scores_output_columns(
            report        = report,
            scores_mat    = sc_mat,
            prefix        = paste0(grp_labs[gi], "_", opts$factor_score_saved_to_data_prefix),
            col_suffixes  = col_fnames,
            complete_mask = g_mask,
            nrow_all      = nrow_all,
            data          = data,
            key_prefix    = paste0("cfa_fs_g", gi)
          )
        }
      } else {
        eff_mask <- if (identical(opts$na_action, "listwise") || !identical(opts$na_action, "fiml")) complete_mask else rep(TRUE, nrow_all)
        if (nrow(sc) != sum(eff_mask)) eff_mask <- complete_mask
        col_fnames <- .cfa_translate_label(colnames(sc), safe_to_disp)
        .emit_scores_output_columns(
          report        = report,
          scores_mat    = sc,
          prefix        = opts$factor_score_saved_to_data_prefix,
          col_suffixes  = col_fnames,
          complete_mask = eff_mask,
          nrow_all      = nrow_all,
          data          = data,
          key_prefix    = "cfa_fs"
        )
      }
    }
  }

  report
}
