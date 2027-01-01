# Shared utilities, D11 `_end` token safety, preprocessing, cached steps, and shared PCA/EFA engine.

`%||%` <- function(a, b) if (is.null(a)) b else a

.disp_name <- function(data, col) {
  if (is.null(col) || !nzchar(col)) return("")
  out <- tryCatch(data$display_name(col), error = function(e) col)
  if (startsWith(out, "jasp_enc_hex_")) {
    dec <- tryCatch(jaspNg::decode_jasp_token(out), error = function(e) NULL)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.make_alias_map <- function(cols, data, prefix = "v") {
  am <- jaspNg::jasp_alias_map(cols, prefix = prefix)
  disp <- vapply(am$cols, function(c) .disp_name(data, c), character(1L), USE.NAMES = FALSE)
  safe <- unname(am$to_safe)
  list(
    tokens          = am$cols,
    safe            = safe,
    display         = disp,
    token_to_safe   = am$to_safe,
    safe_to_token   = am$to_orig,
    safe_to_display = stats::setNames(disp, safe),
    token_to_disp   = stats::setNames(disp, am$cols)
  )
}

.infer_var_types <- function(vars, df, qml_types = NULL) {
  vapply(vars, function(v) {
    if (!is.null(qml_types) && length(qml_types) > 0L) {
      decl <- tolower(trimws(jaspNg::jasp_safe_lookup(qml_types, v, default = "")))
      if (decl %in% c("scale", "ordinal", "nominal")) return(decl)
    }
    if (endsWith(v, "_ordinal") || is.ordered(df[[v]])) return("ordinal")
    if (endsWith(v, "_nominal") || is.factor(df[[v]]) || is.character(df[[v]])) return("nominal")
    "scale"
  }, character(1L), USE.NAMES = FALSE)
}

.coerce_to_numeric <- function(x) {
  x_num <- jaspNg::jasp_to_numeric(x)
  if (is.factor(x)) {
    non_miss <- !is.na(x) & nzchar(trimws(as.character(x)))
    if (any(is.na(x_num[non_miss]))) return(as.numeric(x))
  }
  x_num
}

.with_bimin <- function(rotate, expr) {
  if (!identical(rotate, "biquartimin")) return(force(expr))
  had <- exists("vgQ.bimin", envir = .GlobalEnv, inherits = FALSE)
  prev <- if (had) get("vgQ.bimin", envir = .GlobalEnv, inherits = FALSE) else NULL
  assign("vgQ.bimin", psych::vgQ.bimin, envir = .GlobalEnv)
  on.exit({
    if (had) {
      assign("vgQ.bimin", prev, envir = .GlobalEnv)
    } else if (exists("vgQ.bimin", envir = .GlobalEnv, inherits = FALSE)) {
      rm("vgQ.bimin", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expr)
}

.prepare_pca_efa_data <- function(data, vars, data_type = "raw", na_action = "pairwise",
                                  sample_size = 200L, manual_count = NULL, count_label = "components",
                                  qml_types = NULL) {
  sub <- data$select(vars)
  df_raw <- sub$to_data_frame(include_row_id = TRUE)
  var_types <- .infer_var_types(vars, df_raw, qml_types = qml_types)
  amap <- .make_alias_map(vars, data, prefix = "v")

  if (identical(data_type, "varianceCovariance")) {
    mat_df <- df_raw[, vars, drop = FALSE]
    if (nrow(mat_df) != length(vars)) {
      all_cols <- data$columns
      idx <- match(vars, all_cols)
      if (nrow(mat_df) == length(all_cols) && !anyNA(idx)) {
        mat_df <- mat_df[idx, , drop = FALSE]
      } else {
        jaspNg::jasp_validation_error("Input data does not seem to be a square matrix. Please check the format of the input data.")
      }
    }
    num_df <- as.data.frame(lapply(mat_df, .coerce_to_numeric), stringsAsFactors = FALSE)
    names(num_df) <- amap$safe
    mat <- as.matrix(num_df)
    rownames(mat) <- colnames(mat) <- amap$safe
    if (any(!is.finite(mat))) {
      jaspNg::jasp_validation_error("Input covariance matrix contains missing or non-finite values.")
    }
    if (max(abs(mat - t(mat))) > 1e-8) {
      jaspNg::jasp_validation_error("Input data does not seem to be a symmetric matrix. Please check the format of the input data and the order of the variables.")
    }
    mat <- 0.5 * (mat + t(mat))
    if (any(diag(mat) <= 0)) {
      jaspNg::jasp_validation_error("Variance-covariance matrix has non-positive diagonal variances.")
    }
    ev <- eigen(mat, symmetric = TRUE, only.values = TRUE)$values
    if (any(ev < -1e-7)) {
      jaspNg::jasp_validation_error("Variance-covariance matrix is not positive semi-definite.")
    }
    if (!is.null(manual_count) && manual_count > ncol(mat)) {
      jaspNg::jasp_validation_error(sprintf("Too many %s requested (%d) for the amount of included variables (%d).",
                                            count_label, manual_count, ncol(mat)))
    }
    return(list(
      df_safe = as.data.frame(mat, stringsAsFactors = FALSE), cov_mat = mat,
      var_types = var_types, amap = amap, n_obs = as.integer(sample_size),
      complete_mask = rep(TRUE, nrow(mat)), nrow_all = nrow(mat), rids = NULL
    ))
  }

  rids <- as.integer(df_raw[["__row_id"]])
  num_df <- as.data.frame(lapply(df_raw[, vars, drop = FALSE], .coerce_to_numeric), stringsAsFactors = FALSE)
  names(num_df) <- amap$safe

  for (j in seq_along(vars)) {
    if (any(is.infinite(num_df[[j]]))) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' contains infinite values.", amap$display[j]))
    }
  }

  complete_mask <- stats::complete.cases(num_df)
  if (identical(na_action, "listwise")) num_df <- num_df[complete_mask, , drop = FALSE]

  p <- ncol(num_df)
  n <- nrow(num_df)
  if (!is.null(manual_count) && manual_count > p) {
    jaspNg::jasp_validation_error(sprintf("Too many %s requested (%d) for the amount of included variables (%d).",
                                          count_label, manual_count, p))
  }
  if (n < 3L) jaspNg::jasp_validation_error(sprintf("Not enough valid cases (%d) to run this analysis.", n))
  if (n <= p) jaspNg::jasp_validation_error("Not more cases than number of variables. Is your data a variance-covariance matrix?")

  for (j in seq_len(p)) {
    v <- num_df[[j]]
    if (sum(is.finite(v)) < p) {
      jaspNg::jasp_validation_error(sprintf("Data not valid: too many missing values in variable '%s'.", amap$display[j]))
    }
    s <- jaspStatsNg::js_safe_std(v)
    if (!is.finite(s) || s == 0) {
      jaspNg::jasp_validation_error(sprintf("Data not valid: variable '%s' has zero variance.", amap$display[j]))
    }
  }

  row_sds <- apply(as.matrix(num_df), 1L, jaspStatsNg::js_safe_std)
  if (all(!is.na(row_sds) & row_sds == 0)) {
    jaspNg::jasp_validation_error("Data not valid: variance is zero in each row.")
  }

  cor_chk <- jaspStatsNg::js_safe_cor_matrix(num_df)
  if (any(!is.finite(cor_chk))) {
    jaspNg::jasp_validation_error("Correlation matrix could not be computed due to missing pairwise overlap or zero variance.")
  }
  if (all(abs(cor_chk - 1.0) < 1e-12)) {
    jaspNg::jasp_validation_error("Data not valid: all variables are collinear.")
  }

  list(
    df_safe = num_df, cov_mat = NULL, var_types = var_types, amap = amap,
    n_obs = as.integer(n), complete_mask = complete_mask,
    nrow_all = length(complete_mask), rids = rids
  )
}

.step_poly_cor <- jaspNg::jasp_step(cache = "auto") %jasp% function(df_safe, var_types) {
  safe_cols <- names(df_safe)
  df_work   <- df_safe
  scales    <- safe_cols[var_types == "scale"]
  cat_cols  <- safe_cols[var_types %in% c("ordinal", "nominal")]

  # `psych::mixedCor` separates categorical variables by observed cardinality:
  #   - `d` (tetrachoric) requires strictly dichotomous (2-level) data
  #   - `p` (polychoric) handles polytomous (>2-level) data
  # Routing solely by QML/Arrow "ordinal" vs "nominal" fails whenever a 3+-level
  # indicator arrives as an unordered factor / "nominal" (or a 2-level indicator
  # arrives as "ordinal").
  poly   <- character(0)
  dichot <- character(0)
  for (col in cat_cols) {
    u <- sort(unique(stats::na.omit(df_work[[col]])))
    k <- length(u)
    if (k == 2L) {
      if (any(abs(u - round(u)) > 1e-12) || (max(u) - min(u)) != 1) {
        df_work[[col]] <- match(df_work[[col]], u)
      }
      dichot <- c(dichot, col)
    } else {
      if (k <= 8L && (any(abs(u - round(u)) > 1e-12) || (max(u) - min(u) + 1) > 8L)) {
        df_work[[col]] <- match(df_work[[col]], u)
      }
      poly <- c(poly, col)
    }
  }

  res <- tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      psych::mixedCor(
        data = df_work,
        c = if (length(scales) > 0L) scales else NULL,
        p = if (length(poly) > 0L) poly else NULL,
        d = if (length(dichot) > 0L) dichot else NULL
      ),
      quiet = TRUE, suppress_warnings = TRUE
    ),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    ord_idx <- which(var_types %in% c("ordinal", "nominal"))
    rest <- integer(0)
    if (length(ord_idx) > 0L) {
      n_lvls <- vapply(ord_idx, function(i) length(unique(stats::na.omit(df_safe[[i]]))), integer(1L))
      rest <- ord_idx[n_lvls < max(n_lvls)]
    }
    return(list(ok = FALSE, rest = rest, msg = conditionMessage(res)))
  }
  rho <- res$rho
  if (!is.null(colnames(rho)) && all(safe_cols %in% colnames(rho))) {
    rho <- rho[safe_cols, safe_cols, drop = FALSE]
  }
  rownames(rho) <- colnames(rho) <- safe_cols
  list(ok = TRUE, rho = rho)
}

.get_poly_cor <- function(df_safe, var_types, disp_names) {
  res <- .step_poly_cor(df_safe, var_types)
  if (!isTRUE(res$ok)) {
    if (length(res$rest) > 0L) {
      jaspNg::jasp_validation_error(sprintf(
        "Unfortunately, the estimation of the polychoric/tetrachoric correlation matrix failed. This might be due to variable(s) %s not having the full range of response categories. (%s)",
        paste(disp_names[res$rest], collapse = ", "), res$msg
      ))
    }
    jaspNg::jasp_validation_error(sprintf(
      "Unfortunately, the estimation of the polychoric/tetrachoric correlation matrix failed. This is likely due to a small sample size. (%s)",
      res$msg
    ))
  }
  res$rho
}

.step_factor_scores <- jaspNg::jasp_step(cache = "auto") %jasp% function(df_safe, fit) {
  tryCatch(
    jaspNg::jasp_with_sandbox_guards(
      psych::factor.scores(df_safe, fit, method = "Thurstone")$scores,
      quiet = TRUE, suppress_warnings = TRUE
    ),
    error = function(e) NULL
  )
}

.step_kmo <- jaspNg::jasp_step(cache = "auto") %jasp% function(mat_or_df, is_cor = FALSE) {
  jaspNg::jasp_with_sandbox_guards(
    psych::KMO(if (isTRUE(is_cor)) as.matrix(mat_or_df) else mat_or_df),
    quiet = TRUE, suppress_warnings = TRUE
  )
}

.step_bartlett <- jaspNg::jasp_step(cache = "auto") %jasp% function(mat_or_df, n_obs = NULL) {
  jaspNg::jasp_with_sandbox_guards(
    if (is.matrix(mat_or_df)) psych::cortest.bartlett(mat_or_df, n = n_obs) else psych::cortest.bartlett(mat_or_df),
    quiet = TRUE, suppress_warnings = TRUE
  )
}

.step_mardia <- jaspNg::jasp_step(cache = "auto") %jasp% function(df_safe) {
  res <- jaspStatsNg::js_mardia_test(df_safe, ddof = 1L)
  if (!is.finite(res$skew)) NULL else res
}

#' Uniform covariance-scale helper for `psych::principal`/`psych::fa` when `covar = TRUE`.
#' Prevents `cor.smooth()` clamping eigenvalues < 1e-16 on tiny-scale (~1e-100) data
#' and overflow on huge-scale (~1e99) data.
.rescale_cov_input <- function(r_input, data_type) {
  if (identical(data_type, "varianceCovariance") && is.matrix(r_input)) {
    sc <- jaspStatsNg::js_scale_cov_mat(r_input)
    return(list(input = sc$scaled, scale = sqrt(sc$scale)))
  }
  if (is.data.frame(r_input)) {
    sds <- vapply(r_input, jaspStatsNg::js_safe_std, numeric(1L))
    s <- max(sds[is.finite(sds)], 0)
    if (!is.finite(s) || s <= 0 || (s >= 1e-3 && s <= 1e3)) {
      return(list(input = r_input, scale = 1.0))
    }
    df_s <- as.data.frame(lapply(r_input, function(v) as.numeric(v) / s), stringsAsFactors = FALSE)
    names(df_s) <- names(r_input)
    return(list(input = df_s, scale = s))
  }
  list(input = r_input, scale = 1.0)
}

.unscale_cov_fit <- function(fit, s) {
  if (!is.finite(s) || s == 1.0) return(fit)
  s2 <- s * s
  for (k in c("values", "e.values", "uniquenesses", "communality", "communalities", "residual")) {
    if (!is.null(fit[[k]])) fit[[k]] <- fit[[k]] * s2
  }
  for (k in c("loadings", "Structure")) {
    if (!is.null(fit[[k]])) fit[[k]][] <- unclass(fit[[k]]) * s
  }
  if (!is.null(fit$Vaccounted) && "SS loadings" %in% rownames(fit$Vaccounted)) {
    fit$Vaccounted["SS loadings", ] <- fit$Vaccounted["SS loadings", ] * s2
  }
  fit
}

.parallel_analysis_impl <- function(mat_or_df, fa_method = "pc", n_iter = 20L, n_obs = NULL, seed = NULL) {
  pa <- jaspNg::jasp_with_optional_seed(
    !is.null(seed), seed,
    jaspNg::jasp_with_sandbox_guards(
      if (is.matrix(mat_or_df)) {
        psych::fa.parallel(mat_or_df, plot = FALSE, fa = fa_method, n.obs = n_obs, n.iter = as.integer(n_iter))
      } else {
        psych::fa.parallel(mat_or_df, plot = FALSE, fa = fa_method, n.iter = as.integer(n_iter))
      },
      single_core = TRUE, null_device = TRUE, quiet = TRUE, suppress_warnings = TRUE
    )
  )

  pc_based <- identical(fa_method, "pc")
  real_eig <- as.numeric(if (pc_based) pa$pc.values else pa$fa.values)
  p <- length(real_eig)
  vals <- pa$values
  sim_eig <- vals[, (ncol(vals) - p + 1L):ncol(vals), drop = FALSE]

  list(
    real_eig  = real_eig,
    pc_values = as.numeric(pa$pc.values),
    fa_values = as.numeric(pa$fa.values),
    thresholds = list(
      mean         = unname(colMeans(sim_eig, na.rm = TRUE)),
      percentile95 = unname(apply(sim_eig, 2L, stats::quantile, probs = 0.95, na.rm = TRUE))
    ),
    sim_mean = as.numeric(if (pc_based) pa$pc.sim else pa$fa.sim)
  )
}

.step_parallel_analysis <- jaspNg::jasp_step(cache = "always") %jasp% function(
    mat_or_df, fa_method = "pc", n_iter = 20L, n_obs = NULL, seed = 1L) {
  .parallel_analysis_impl(mat_or_df, fa_method = fa_method, n_iter = n_iter, n_obs = n_obs, seed = seed)
}

.run_parallel_analysis <- function(mat_or_df, fa_method, n_iter, n_obs, set_seed, seed) {
  if (isTRUE(set_seed)) {
    .step_parallel_analysis(
      mat_or_df = mat_or_df, fa_method = fa_method,
      n_iter = as.integer(n_iter), n_obs = n_obs, seed = as.integer(seed)
    )
  } else {
    .parallel_analysis_impl(
      mat_or_df = mat_or_df, fa_method = fa_method,
      n_iter = as.integer(n_iter), n_obs = n_obs, seed = NULL
    )
  }
}

.pa_suggested_count <- function(real_eig, sim_thr) {
  idx <- which(!(real_eig > sim_thr))[1L]
  if (is.na(idx)) length(real_eig) else as.integer(idx - 1L)
}

.emit_kmo_table <- function(report, kmo_res, amap, id = "assumptions/kmo") {
  vars <- names(kmo_res$MSAi)
  disp_vars <- vapply(vars, function(v) jaspNg::jasp_safe_lookup(amap$safe_to_display, v, default = v),
                      character(1L), USE.NAMES = FALSE)
  rows <- c(
    list(list(variable = "Overall", msa = jaspNg::jasp_cell_num(kmo_res$MSA))),
    lapply(seq_along(vars), function(i) list(variable = disp_vars[i], msa = jaspNg::jasp_cell_num(kmo_res$MSAi[i])))
  )
  report$table(
    id = id, title = "Kaiser-Meyer-Olkin Test",
    columns = list(jaspNg::jasp_col("variable", "", "string"), jaspNg::jasp_col("msa", "MSA", "number")),
    rows = rows
  )
}

.emit_bartlett_table <- function(report, bar_res, id = "assumptions/bartlett") {
  report$table(
    id = id, title = "Bartlett's Test",
    columns = list(
      jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = list(list(
      chisq = jaspNg::jasp_cell_num(bar_res$chisq),
      df    = jaspNg::jasp_cell_int(bar_res$df),
      p     = jaspNg::jasp_cell_num(bar_res$p.value)
    ))
  )
}

.emit_mardia_table <- function(report, mar_res, k, id = "assumptions/mardia") {
  df_skew <- jaspNg::jasp_cell_int((k * (k + 1L) * (k + 2L)) / 6L)
  ok <- !is.null(mar_res) && is.finite(mar_res$skew)
  rows <- if (ok) {
    list(
      list(test = "Skewness",              coef = jaspNg::jasp_cell_num(mar_res$skew), stat = jaspNg::jasp_cell_num(mar_res$large_skew_stat), df = df_skew, p = jaspNg::jasp_cell_num(mar_res$large_skew_p)),
      list(test = "Small Sample Skewness", coef = jaspNg::jasp_cell_num(mar_res$skew), stat = jaspNg::jasp_cell_num(mar_res$small_skew_stat), df = df_skew, p = jaspNg::jasp_cell_num(mar_res$small_skew_p)),
      list(test = "Kurtosis",              coef = jaspNg::jasp_cell_num(mar_res$kurt), stat = jaspNg::jasp_cell_num(mar_res$kurt_stat),       df = NULL,    p = jaspNg::jasp_cell_num(mar_res$kurt_p))
    )
  } else {
    list(
      list(test = "Skewness",              coef = NULL, stat = NULL, df = df_skew, p = NULL),
      list(test = "Small Sample Skewness", coef = NULL, stat = NULL, df = df_skew, p = NULL),
      list(test = "Kurtosis",              coef = NULL, stat = NULL, df = NULL,    p = NULL)
    )
  }
  fns <- if (ok) {
    "The statistic for skewness is assumed to be Chi-squared distributed and the statistic for kurtosis standard normal."
  } else {
    "Mardia's test could not be computed because the covariance matrix is singular."
  }
  report$table(
    id = id, title = "Mardia's Test of Multivariate Normality",
    columns = list(
      jaspNg::jasp_col("test", "", "string"),
      jaspNg::jasp_col("coef", "Value", "number"),
      jaspNg::jasp_col("stat", "Statistic", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = rows, footnotes = fns
  )
}

.emit_matrix_table <- function(report, id, title, mat, row_labels, col_labels = row_labels,
                               lower_tri_only = FALSE, row_col = "var", row_title = "",
                               col_prefix = "c", footnotes = NULL) {
  p <- ncol(mat)
  col_keys <- paste0(col_prefix, seq_len(p))
  cols <- c(
    list(jaspNg::jasp_col(row_col, row_title, "string")),
    lapply(seq_len(p), function(j) jaspNg::jasp_col(col_keys[j], col_labels[j], "number"))
  )
  rows <- lapply(seq_len(nrow(mat)), function(i) {
    r <- stats::setNames(list(row_labels[i]), row_col)
    for (j in seq_len(p)) {
      val <- if (isTRUE(lower_tri_only) && j > i) NULL else jaspNg::jasp_cell_num(mat[i, j], allow_nan = FALSE, allow_inf = FALSE)
      r[col_keys[j]] <- list(val)
    }
    r
  })
  report$table(id = id, title = title, columns = cols, rows = rows, footnotes = footnotes)
}

.emit_scores_output_columns <- function(report, scores_mat, prefix, col_suffixes, complete_mask,
                                        nrow_all, data, key_prefix = "score") {
  if (is.null(scores_mat) || ncol(scores_mat) == 0L) return(invisible(NULL))
  for (j in seq_len(ncol(scores_mat))) {
    suf <- if (j <= length(col_suffixes)) col_suffixes[j] else as.character(j)
    vals <- rep(NA_real_, nrow_all)
    vals[complete_mask] <- as.numeric(scores_mat[, j])
    jaspNg::jasp_emit_output_column(
      report      = report,
      target      = data,
      key         = paste0(key_prefix, "_", j),
      name        = suf,
      prefix      = prefix,
      values      = vals,
      column_type = "scale"
    )
  }
  invisible(NULL)
}

# ── Shared PCA / EFA options, cached fit step, and report engine ──────────────

.pca_efa_options <- function(..., score_prefix_default = "PC") {
  base_opts <- list(
    variables                     = jaspNg::opt_vars(default = character(0)),
    data_type                     = jaspNg::opt_enum(c("raw", "varianceCovariance"), default = "raw"),
    sample_size                   = jaspNg::opt_int(default = 200L, min = 2L),
    eigenvalue_threshold          = jaspNg::opt_number(default = 1.0),
    parallel_analysis_threshold   = jaspNg::opt_enum(c("percentile95", "mean"), default = "percentile95"),
    parallel_analysis_iterations  = jaspNg::opt_int(default = 20L, min = 2L),
    rotation_method               = jaspNg::opt_enum(c("orthogonal", "oblique"), default = "oblique"),
    rotation_method_orthogonal    = jaspNg::opt_enum(c("none", "varimax", "quartimax", "bentlerT", "equamax", "geominT"), default = "none"),
    rotation_method_oblique       = jaspNg::opt_enum(c("promax", "oblimin", "simplimax", "bentlerQ", "biquartimin", "cluster", "geominQ"), default = "promax"),
    base_decomposition_on         = jaspNg::opt_enum(c("correlationMatrix", "covarianceMatrix", "polychoricTetrachoricCorrelationMatrix"), default = "correlationMatrix"),
    na_action                     = jaspNg::opt_enum(c("pairwise", "listwise"), default = "pairwise"),
    factoring_method              = jaspNg::opt_enum(c("minimumResidual", "maximumLikelihood", "principalAxis", "ordinaryLeastSquares", "weightedLeastSquares", "generalizedLeastSquares", "minimumChiSquare", "minimumRank"), default = "minimumResidual"),
    loadings_display_limit        = jaspNg::opt_number(default = 0.4, min = 0.0, max = 1.0),
    loading_order                 = jaspNg::opt_enum(c("size", "variables"), default = "size"),
    size                          = jaspNg::opt_any(default = NULL),
    fit_indices                   = jaspNg::opt_bool(default = FALSE),
    residual_matrix               = jaspNg::opt_bool(default = FALSE),
    path_diagram                  = jaspNg::opt_bool(default = FALSE),
    scree_plot                    = jaspNg::opt_bool(default = FALSE),
    scree_plot_parallel_analysis  = jaspNg::opt_bool(default = TRUE),
    kaiser_meyer_olkin_test       = jaspNg::opt_bool(default = FALSE),
    bartlett_test                 = jaspNg::opt_bool(default = FALSE),
    mardia_test                   = jaspNg::opt_bool(default = FALSE),
    anti_image_correlation_matrix = jaspNg::opt_bool(default = FALSE),
    score_saved_to_data           = jaspNg::opt_bool(default = FALSE),
    score_saved_to_data_prefix    = jaspNg::opt_string(default = score_prefix_default),
    set_seed                      = jaspNg::opt_bool(default = FALSE),
    seed                          = jaspNg::opt_int(default = 1L),
    plot_width                    = jaspNg::opt_int(default = 480L),
    plot_height                   = jaspNg::opt_int(default = 320L)
  )
  do.call(jaspNg::jasp_options, c(base_opts, list(...)))
}

.step_pca_efa_fit <- jaspNg::jasp_step(cache = "auto") %jasp% function(
    mode, df_safe, cov_mat, poly_cor, n_extract, rotate, fm_method, base_decomp, data_type, n_obs) {
  use_cov <- identical(base_decomp, "covarianceMatrix")
  use_poly <- !is.null(poly_cor)
  r_input <- if (use_poly) poly_cor else if (identical(data_type, "varianceCovariance")) cov_mat else df_safe
  cor_arg <- if (use_poly) "cor" else switch(base_decomp,
    correlationMatrix                      = "cor",
    covarianceMatrix                       = "cov",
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
    .with_bimin(rotate, jaspNg::jasp_with_sandbox_guards(
      if (identical(mode, "pca")) {
        psych::principal(
          r = r_input, nfactors = as.integer(n_extract), rotate = rotate,
          scores = !is.matrix(r_input), covar = use_cov, cor = cor_arg, n.obs = as.integer(n_obs)
        )
      } else {
        psych::fa(
          r = r_input, nfactors = as.integer(n_extract), rotate = rotate,
          scores = if (is.matrix(r_input)) "none" else "regression",
          covar = use_cov, cor = cor_arg, fm = fm_method, n.obs = as.integer(n_obs)
        )
      },
      quiet = TRUE, suppress_warnings = TRUE
    )),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    msg <- conditionMessage(fit)
    hint_codes <- c("L-BFGS-B needs finite values of 'fn'", "missing value where TRUE/FALSE needed",
                    "reciprocal condition number = 0", "infinite or missing values in 'x'")
    if (identical(mode, "efa") && msg %in% hint_codes) {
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

.emit_pca_efa_assumptions <- function(report, prep, cor_mat_for_checks, opts) {
  if (isTRUE(opts$kaiser_meyer_olkin_test) || isTRUE(opts$anti_image_correlation_matrix)) {
    kmo_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    kmo_res <- .step_kmo(kmo_in, is_cor = !is.null(cor_mat_for_checks))
    if (isTRUE(opts$kaiser_meyer_olkin_test)) .emit_kmo_table(report, kmo_res, prep$amap)
    if (isTRUE(opts$anti_image_correlation_matrix)) {
      .emit_matrix_table(report, "assumptions/anti_image", "Anti-Image Correlation Matrix",
                         kmo_res$Image, prep$amap$display, lower_tri_only = TRUE)
    }
  }
  if (isTRUE(opts$bartlett_test)) {
    bar_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    bar_n  <- if (!is.null(cor_mat_for_checks)) prep$n_obs else NULL
    .emit_bartlett_table(report, .step_bartlett(bar_in, n_obs = bar_n))
  }
  if (isTRUE(opts$mardia_test) && identical(opts$data_type, "raw")) {
    .emit_mardia_table(report, .step_mardia(prep$df_safe), ncol(prep$df_safe))
  }
}

.emit_pca_efa_loadings_table <- function(report, id, title, mat_disp, order_idx, disp_vars,
                                         col_names, uniqueness = NULL, footnotes = NULL) {
  k <- ncol(mat_disp)
  cols <- c(
    list(jaspNg::jasp_col("variable", "", "string")),
    lapply(seq_len(k), function(i) jaspNg::jasp_col(paste0("c", i), col_names[i], "number")),
    if (!is.null(uniqueness)) list(jaspNg::jasp_col("uniqueness", "Uniqueness", "number"))
  )
  rows <- lapply(order_idx, function(ri) {
    r <- list(variable = disp_vars[ri])
    for (ci in seq_len(k)) {
      r[paste0("c", ci)] <- list(jaspNg::jasp_cell_num(mat_disp[ri, ci], allow_nan = FALSE, allow_inf = FALSE))
    }
    if (!is.null(uniqueness)) r["uniqueness"] <- list(jaspNg::jasp_cell_num(uniqueness[ri]))
    r
  })
  report$table(id = id, title = title, columns = cols, rows = rows, footnotes = footnotes)
}

.run_pca_efa <- function(data, opts, mode = c("pca", "efa")) {
  mode <- match.arg(mode)
  is_pca <- identical(mode, "pca")
  entity_cap   <- if (is_pca) "Component" else "Factor"
  entity_low   <- if (is_pca) "component" else "factor"
  entity_pl    <- if (is_pca) "components" else "factors"
  full_title   <- if (is_pca) "Principal Component Analysis" else "Exploratory Factor Analysis"
  count_method <- if (is_pca) opts$component_count_method else opts$factor_count_method
  manual_n     <- if (is_pca) opts$manual_number_of_components else opts$manual_number_of_factors
  want_struct  <- isTRUE(if (is_pca) opts$component_structure else opts$factor_structure)
  want_corrs   <- isTRUE(if (is_pca) opts$component_correlations else opts$factor_correlations)

  report <- jaspNg::jasp_report()
  if (length(opts$variables) < 2L) {
    report$callout(
      id = "hint",
      content = sprintf("Assign at least two variables to perform %s.", full_title),
      level = "info", title = full_title
    )
    return(report)
  }

  prep <- .prepare_pca_efa_data(
    data = data, vars = opts$variables, data_type = opts$data_type,
    na_action = opts$na_action, sample_size = opts$sample_size,
    manual_count = if (identical(count_method, "manual")) manual_n else NULL,
    count_label = entity_pl, qml_types = jaspNg::jasp_qml_type_map(opts, "variables")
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

  need_pa <- identical(count_method, "parallelAnalysis") ||
    (isTRUE(opts$scree_plot) && isTRUE(opts$scree_plot_parallel_analysis))
  pa_res <- if (need_pa) {
    pa_in <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else prep$df_safe
    pa_n  <- if (!is.null(cor_mat_for_checks)) prep$n_obs else NULL
    .run_parallel_analysis(
      mat_or_df = pa_in, fa_method = if (is_pca) "pc" else "fa",
      n_iter = opts$parallel_analysis_iterations, n_obs = pa_n,
      set_seed = opts$set_seed, seed = opts$seed
    )
  } else NULL

  n_extract <- switch(count_method,
    parallelAnalysis = max(1L, .pa_suggested_count(pa_res$real_eig, pa_res$thresholds[[opts$parallel_analysis_threshold]])),
    eigenAbove = {
      cm <- if (!is.null(cor_mat_for_checks)) cor_mat_for_checks else jaspStatsNg::js_safe_cor_matrix(prep$df_safe)
      ev <- eigen(cm, symmetric = TRUE, only.values = TRUE)$values
      max(1L, as.integer(sum(ev > opts$eigenvalue_threshold)))
    },
    manual_n
  )
  n_extract <- min(as.integer(n_extract), ncol(prep$df_safe))

  rotate <- if (identical(opts$rotation_method, "orthogonal")) {
    opts$rotation_method_orthogonal
  } else {
    opts$rotation_method_oblique
  }
  fm_code <- if (is_pca) NULL else switch(opts$factoring_method,
    minimumResidual         = "minres",
    maximumLikelihood       = "ml",
    principalAxis           = "pa",
    ordinaryLeastSquares    = "ols",
    weightedLeastSquares    = "wls",
    generalizedLeastSquares = "gls",
    minimumChiSquare        = "minchi",
    minimumRank             = "minrank"
  )

  fit_out <- .step_pca_efa_fit(
    mode = mode, df_safe = prep$df_safe, cov_mat = prep$cov_mat, poly_cor = poly_cor,
    n_extract = n_extract, rotate = rotate, fm_method = fm_code,
    base_decomp = opts$base_decomposition_on, data_type = opts$data_type, n_obs = prep$n_obs
  )
  res <- fit_out$fit

  # EFA emits assumption checks at top (matching Classic order); PCA emits after residual matrix.
  if (!is_pca) .emit_pca_efa_assumptions(report, prep, cor_mat_for_checks, opts)

  # Goodness of Fit (Chi-Squared Test)
  gof_fn <- if (!is.null(res$dof) && res$dof < 0) "Degrees of freedom below 0, model is unidentified." else NULL
  report$table(
    id = "goodness_of_fit", title = "Chi-Squared Test",
    columns = list(
      jaspNg::jasp_col("model", "", "string"),
      jaspNg::jasp_col("chisq", "Value", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = list(list(
      model = "Model",
      chisq = jaspNg::jasp_cell_num(res$STATISTIC),
      df    = jaspNg::jasp_cell_int(res$dof),
      p     = jaspNg::jasp_cell_num(res$PVAL)
    )),
    footnotes = gof_fn
  )

  # Pattern Loadings
  loads_raw <- unclass(stats::loadings(res))
  col_names <- colnames(loads_raw)
  k <- ncol(loads_raw)
  disp_vars <- vapply(rownames(loads_raw),
                      function(v) jaspNg::jasp_safe_lookup(prep$amap$safe_to_display, v, default = v),
                      character(1L), USE.NAMES = FALSE)
  loads_disp <- loads_raw
  loads_disp[abs(loads_disp) < opts$loadings_display_limit] <- NA_real_
  order_idx <- if (identical(opts$loading_order, "size")) {
    do.call(order, c(as.data.frame(abs(loads_disp)), list(na.last = TRUE, decreasing = TRUE)))
  } else {
    seq_len(nrow(loads_disp))
  }
  rot_fn <- if (identical(opts$rotation_method, "orthogonal") && identical(opts$rotation_method_orthogonal, "none")) {
    "No rotation method applied."
  } else if (k == 1L) {
    sprintf("No rotation applied, because there is only one %s.", entity_low)
  } else {
    sprintf("Applied rotation method is %s.", rotate)
  }
  .emit_pca_efa_loadings_table(
    report = report, id = "loadings",
    title = if (identical(opts$rotation_method, "oblique")) sprintf("%s Loadings (Pattern Matrix)", entity_cap) else sprintf("%s Loadings", entity_cap),
    mat_disp = loads_disp, order_idx = order_idx, disp_vars = disp_vars,
    col_names = col_names, uniqueness = res$uniquenesses, footnotes = rot_fn
  )

  # Structure Matrix (oblique only)
  if (want_struct && identical(opts$rotation_method, "oblique")) {
    correlated <- k > 1L && !is.null(res$Phi)
    struct_mat <- if (is_pca) {
      if (correlated) loads_raw %*% res$Phi else loads_raw
    } else {
      unclass(res$Structure %||% loads_raw)
    }
    struct_disp <- struct_mat
    struct_disp[abs(struct_disp) < opts$loadings_display_limit] <- NA_real_
    s_fns <- if (is_pca) {
      c(
        if (correlated) sprintf("Applied rotation method is %s.", opts$rotation_method_oblique)
        else "No rotation applied, because there is only one component; the structure matrix equals the component loadings.",
        if (identical(opts$base_decomposition_on, "covarianceMatrix")) {
          "Based on the covariance matrix: the values are covariances between the variables and the components, not correlations."
        }
      )
    } else {
      if (k == 1L) "No rotation applied, because there is only one factor."
      else sprintf("Applied rotation method is %s.", opts$rotation_method_oblique)
    }
    .emit_pca_efa_loadings_table(
      report = report, id = "structure",
      title = sprintf("%s Loadings (Structure Matrix)", entity_cap),
      mat_disp = struct_disp, order_idx = order_idx, disp_vars = disp_vars,
      col_names = col_names, footnotes = s_fns
    )
  }

  # Characteristics (Eigenvalues & Variance Accounted)
  eigv <- as.numeric(res$values)
  tot_eig <- if (is_pca) sum(eigv) else sum(as.numeric(res$e.values))
  vacc <- res$Vaccounted
  rotated <- !identical(rotate, "none")
  e_cols <- list(jaspNg::jasp_col(entity_low, "", "string"))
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
      jaspNg::jasp_col("eigenvalue_unrotated", if (is_pca) "Eigenvalue" else "SumSq. Loadings", "number"),
      jaspNg::jasp_col("prop_var_unrotated", "Proportion var.", "number"),
      jaspNg::jasp_col("cum_var_unrotated", "Cumulative", "number")
    ))
  }
  cum_eig <- cumsum(eigv)
  e_rows <- lapply(seq_len(k), function(i) {
    row <- stats::setNames(list(col_names[i]), entity_low)
    row["eigenvalue_unrotated"] <- list(jaspNg::jasp_cell_num(eigv[i]))
    row["prop_var_unrotated"]   <- list(jaspNg::jasp_cell_num(eigv[i] / tot_eig))
    row["cum_var_unrotated"]    <- list(jaspNg::jasp_cell_num(cum_eig[i] / tot_eig))
    if (rotated) {
      row["ss_rotated"]       <- list(jaspNg::jasp_cell_num(vacc["SS loadings", i]))
      row["prop_var_rotated"] <- list(jaspNg::jasp_cell_num(vacc["Proportion Var", i]))
      row["cum_var_rotated"]  <- list(jaspNg::jasp_cell_num(if (k == 1L) vacc["Proportion Var", i] else vacc["Cumulative Var", i]))
    }
    row
  })
  e_fn <- if (identical(opts$rotation_method, "oblique") && k > 1L) {
    sprintf("With an oblique rotation, the sums of squared loadings take the %s correlations into account (sum of pattern \u00d7 structure loadings).", entity_low)
  } else NULL
  report$table(id = "eigen", title = sprintf("%s Characteristics", entity_cap), columns = e_cols, rows = e_rows, footnotes = e_fn)

  # Correlations (oblique only)
  if (want_corrs && identical(opts$rotation_method, "oblique")) {
    cors <- if (k == 1L || is.null(res$Phi)) diag(k) else zapsmall(res$Phi)
    .emit_matrix_table(report, "correlations", sprintf("%s Correlations", entity_cap), cors,
                       col_names, col_names, row_col = entity_low)
  }

  # Additional Fit Indices (EFA only)
  if (!is_pca && isTRUE(opts$fit_indices)) {
    phi <- if (is.null(res$Phi)) diag(k) else res$Phi
    impl <- loads_raw %*% phi %*% t(loads_raw) + diag(diag(res$residual))
    cmat_data <- res$r
    srmr <- sqrt(mean((impl[!lower.tri(impl)] - cmat_data[!lower.tri(cmat_data)])^2))
    d0 <- (res$null.chisq %||% NA_real_) - (res$null.dof %||% NA_real_)
    dmod <- (res$STATISTIC %||% NA_real_) - (res$dof %||% NA_real_)
    cfi <- if (is.finite(d0) && is.finite(dmod) && max(d0, dmod, 0) > 0) 1 - (max(dmod, 0) / max(d0, dmod, 0)) else NA_real_
    rmsea_v <- function(idx) if (length(res$RMSEA) >= idx) jaspNg::jasp_cell_num(res$RMSEA[idx]) else NULL
    report$table(
      id = "fit", title = "Additional fit indices",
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
        chisq    = jaspNg::jasp_cell_num(res$STATISTIC),
        df       = jaspNg::jasp_cell_int(res$dof),
        p        = jaspNg::jasp_cell_num(res$PVAL),
        rmsea    = rmsea_v(1L),
        rmsea_lo = rmsea_v(2L),
        rmsea_hi = rmsea_v(3L),
        srmr     = jaspNg::jasp_cell_num(srmr),
        tli      = jaspNg::jasp_cell_num(res$TLI),
        cfi      = jaspNg::jasp_cell_num(cfi),
        bic      = jaspNg::jasp_cell_num(res$BIC)
      ))
    )
  }

  # Residual Matrix
  if (isTRUE(opts$residual_matrix)) {
    .emit_matrix_table(report, "residual", "Residual Matrix", res$residual, prep$amap$display)
  }

  # PCA emits assumption checks after residual matrix (matching Classic order).
  if (is_pca) .emit_pca_efa_assumptions(report, prep, cor_mat_for_checks, opts)

  # Scree & Path Plots
  if (isTRUE(opts$scree_plot)) {
    sim_thr <- if (!is.null(pa_res)) pa_res$thresholds[[opts$parallel_analysis_threshold]] else NULL
    .emit_scree_plot(
      report = report, real_eigs = eigv, sim_eigs = sim_thr,
      thr_key = opts$parallel_analysis_threshold,
      include_pa = isTRUE(opts$scree_plot_parallel_analysis),
      threshold = opts$eigenvalue_threshold, x_label = entity_cap, opts = opts
    )
  }
  if (isTRUE(opts$path_diagram)) {
    fcor <- if (k > 1L) (if (is_pca) res$r.scores else res$Phi) else NULL
    p_h <- max(320L, as.integer(round(1 + 299 * (length(disp_vars) / 5))))
    path_spec <- .plot_path_diagram(
      loadings_mat = loads_raw, factor_labels = col_names, indicator_labels = disp_vars,
      factor_cor = fcor, resid_var = as.numeric(res$uniquenesses),
      cutoff = opts$loadings_display_limit, show_params = TRUE, show_variances = TRUE,
      rotated = TRUE, width = 540L, height = p_h
    )
    if (!is.null(path_spec)) report$plot("plots/path", "Path Diagram", path_spec, width = 540L, height = p_h)
  }

  # Save scores to dataset
  if (isTRUE(opts$score_saved_to_data) && identical(opts$data_type, "raw")) {
    scores_mat <- fit_out$scores %||% .step_factor_scores(prep$df_safe, res)
    if (!is.null(scores_mat)) {
      .emit_scores_output_columns(
        report = report, scores_mat = scores_mat, prefix = opts$score_saved_to_data_prefix,
        col_suffixes = as.character(seq_len(ncol(scores_mat))),
        complete_mask = prep$complete_mask, nrow_all = prep$nrow_all, data = data,
        key_prefix = if (is_pca) "pc_score" else "fa_score"
      )
    }
  }

  report
}
