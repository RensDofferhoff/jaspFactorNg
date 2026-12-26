# Shared utilities, D11 `_end` token safety, preprocessing, and cached steps for `jaspFactorNg`.

`%||%` <- function(a, b) if (is.null(a)) b else a

.norm_ci <- function(v) {
  v <- suppressWarnings(as.numeric(v)[1L])
  if (is.finite(v) && v > 1.0 && v <= 100.0) v / 100.0 else if (is.finite(v) && v > 0 && v < 1) v else 0.95
}

.bt <- function(x) paste0("`", gsub("`", "", as.character(x), fixed = TRUE), "`")

.make_fn <- function(texts) {
  if (is.null(texts) || length(texts) == 0L) return(NULL)
  texts <- as.character(unlist(texts, use.names = FALSE))
  texts <- texts[nzchar(texts)]
  if (length(texts) == 0L) return(NULL)
  lapply(seq_along(texts), function(i) jaspNg::jasp_footnote(paste0("fn", i), texts[i]))
}

.disp_name <- function(data, col) {
  if (is.null(col) || !nzchar(col)) return("")
  out <- tryCatch(data$display_name(col), error = function(e) col)
  if (startsWith(out, "jasp_enc_hex_")) {
    dec <- tryCatch(jaspNg::decode_jasp_token(out), error = function(e) NULL)
    if (!is.null(dec) && nzchar(dec)) return(dec)
  }
  out
}

.unwrap_val <- function(x) {
  if (is.list(x) && !is.null(names(x)) && "value" %in% names(x)) x$value else x
}

.unwrap_var_vec <- function(x) {
  v <- .unwrap_val(x)
  if (is.null(v)) return(character(0))
  if (is.list(v)) {
    vals <- unlist(lapply(v, function(el) {
      u <- .unwrap_val(el)
      if (is.null(u)) character(0) else as.character(u)
    }), use.names = FALSE)
  } else {
    vals <- as.character(v)
  }
  vals[!is.na(vals) & nzchar(vals)]
}

.make_alias_map <- function(cols, data, prefix = "v") {
  cols <- unique(as.character(cols))
  safe <- paste0(prefix, seq_along(cols))
  disp <- vapply(cols, function(c) .disp_name(data, c), character(1L), USE.NAMES = FALSE)
  list(
    tokens          = cols,
    safe            = safe,
    display         = disp,
    token_to_safe   = stats::setNames(safe, cols),
    safe_to_token   = stats::setNames(cols, safe),
    safe_to_display = stats::setNames(disp, safe),
    token_to_disp   = stats::setNames(disp, cols)
  )
}

.infer_var_types <- function(vars, df) {
  vapply(vars, function(v) {
    if (endsWith(v, "_ordinal") || is.ordered(df[[v]])) return("ordinal")
    if (endsWith(v, "_nominal") || is.factor(df[[v]]) || is.character(df[[v]])) return("nominal")
    "scale"
  }, character(1L), USE.NAMES = FALSE)
}

.coerce_to_numeric <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  x_char <- as.character(x)
  x_num <- suppressWarnings(as.numeric(x_char))
  if (is.factor(x) || is.ordered(x)) {
    non_miss <- !is.na(x_char) & nzchar(x_char)
    if (all(!is.na(x_num[non_miss]))) return(x_num)
    return(as.numeric(x))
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
                                  sample_size = 200L, manual_count = NULL, count_label = "components") {
  sub <- data$select(vars)
  df_raw <- sub$to_data_frame(include_row_id = TRUE)
  var_types <- .infer_var_types(vars, df_raw)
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
    rownames(mat) <- amap$safe
    colnames(mat) <- amap$safe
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
      df_safe       = as.data.frame(mat, stringsAsFactors = FALSE),
      cov_mat       = mat,
      var_types     = var_types,
      amap          = amap,
      n_obs         = as.integer(sample_size),
      complete_mask = rep(TRUE, nrow(mat)),
      nrow_all      = nrow(mat),
      rids          = NULL
    ))
  }

  rids <- as.integer(df_raw[["__row_id"]])
  raw_sub <- df_raw[, vars, drop = FALSE]
  num_list <- lapply(raw_sub, .coerce_to_numeric)
  num_df <- as.data.frame(num_list, stringsAsFactors = FALSE)
  names(num_df) <- amap$safe

  for (j in seq_along(vars)) {
    v <- num_df[[j]]
    if (any(is.infinite(v))) {
      jaspNg::jasp_validation_error(sprintf("Variable '%s' contains infinite values.", amap$display[j]))
    }
  }

  complete_mask <- stats::complete.cases(num_df)
  if (identical(na_action, "listwise")) {
    num_df <- num_df[complete_mask, , drop = FALSE]
  }

  p <- ncol(num_df)
  n <- nrow(num_df)

  if (!is.null(manual_count) && manual_count > p) {
    jaspNg::jasp_validation_error(sprintf("Too many %s requested (%d) for the amount of included variables (%d).",
                                          count_label, manual_count, p))
  }
  if (n < 3L) {
    jaspNg::jasp_validation_error(sprintf("Not enough valid cases (%d) to run this analysis.", n))
  }
  if (n <= p) {
    jaspNg::jasp_validation_error("Not more cases than number of variables. Is your data a variance-covariance matrix?")
  }

  for (j in seq_len(p)) {
    v <- num_df[[j]]
    if (sum(is.finite(v)) < p) {
      jaspNg::jasp_validation_error(sprintf("Data not valid: too many missing values in variable '%s'.", amap$display[j]))
    }
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) {
      jaspNg::jasp_validation_error(sprintf("Data not valid: variable '%s' has zero variance.", amap$display[j]))
    }
  }

  row_sds <- apply(as.matrix(num_df), 1L, stats::sd, na.rm = TRUE)
  if (all(!is.na(row_sds) & row_sds == 0)) {
    jaspNg::jasp_validation_error("Data not valid: variance is zero in each row.")
  }

  cor_chk <- suppressWarnings(stats::cor(num_df, use = "pairwise.complete.obs"))
  if (any(!is.finite(cor_chk))) {
    jaspNg::jasp_validation_error("Correlation matrix could not be computed due to missing pairwise overlap or zero variance.")
  }
  if (all(abs(cor_chk - 1.0) < 1e-12)) {
    jaspNg::jasp_validation_error("Data not valid: all variables are collinear.")
  }

  list(
    df_safe       = num_df,
    cov_mat       = NULL,
    var_types     = var_types,
    amap          = amap,
    n_obs         = as.integer(n),
    complete_mask = complete_mask,
    nrow_all      = length(complete_mask),
    rids          = rids
  )
}

.step_poly_cor <- jaspNg::jasp_step(cache = "auto") %jasp% function(df_safe, var_types) {
  safe_cols <- names(df_safe)
  scales   <- safe_cols[var_types == "scale"]
  ordinals <- safe_cols[var_types == "ordinal"]
  nominals <- safe_cols[var_types == "nominal"]

  res <- tryCatch(
    suppressWarnings(psych::mixedCor(
      data = df_safe,
      c = if (length(scales) > 0L) scales else NULL,
      p = if (length(ordinals) > 0L) ordinals else NULL,
      d = if (length(nominals) > 0L) nominals else NULL
    )),
    error = function(e) e
  )
  if (inherits(res, "error")) {
    msg <- conditionMessage(res)
    ord_idx <- which(var_types %in% c("ordinal", "nominal"))
    rest <- integer(0)
    if (length(ord_idx) > 0L) {
      n_lvls <- vapply(ord_idx, function(i) length(unique(stats::na.omit(df_safe[[i]]))), integer(1L))
      max_l <- max(n_lvls)
      rest <- ord_idx[n_lvls < max_l]
    }
    return(list(ok = FALSE, rest = rest, msg = msg))
  }
  rho <- res$rho
  rownames(rho) <- safe_cols
  colnames(rho) <- safe_cols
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
    psych::factor.scores(df_safe, fit, method = "Thurstone")$scores,
    error = function(e) NULL
  )
}

.step_kmo <- jaspNg::jasp_step(cache = "auto") %jasp% function(mat_or_df, is_cor = FALSE) {
  if (isTRUE(is_cor)) {
    psych::KMO(as.matrix(mat_or_df))
  } else {
    psych::KMO(mat_or_df)
  }
}

.step_bartlett <- jaspNg::jasp_step(cache = "auto") %jasp% function(mat_or_df, n_obs = NULL) {
  if (is.matrix(mat_or_df)) {
    psych::cortest.bartlett(mat_or_df, n = n_obs)
  } else {
    psych::cortest.bartlett(mat_or_df)
  }
}

.step_mardia <- jaspNg::jasp_step(cache = "auto") %jasp% function(df_safe) {
  # Standardize columns before Mardia's test (affine-invariant) so mixed-scale data
  # like contExpon (~1e57 alongside ~1) does not trigger false singularity in solve(S).
  df_s <- df_safe
  for (j in seq_along(df_s)) {
    v <- as.numeric(df_s[[j]])
    s <- stats::sd(v, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(NULL)
    df_s[[j]] <- (v - mean(v, na.rm = TRUE)) / s
  }
  tryCatch(
    suppressWarnings(psych::mardia(df_s, plot = FALSE)),
    error = function(e) NULL
  )
}

#' Uniform covariance-scale helper for `psych::principal`/`psych::fa` when `covar = TRUE`.
#' Prevents `cor.smooth()` clamping eigenvalues < 1e-16 on tiny-scale (~1e-100) data
#' and overflow on huge-scale (~1e99) data.
.rescale_cov_input <- function(r_input, data_type) {
  if (identical(data_type, "varianceCovariance") && is.matrix(r_input)) {
    s <- sqrt(max(diag(r_input)))
    if (!is.finite(s) || s <= 0 || (s >= 1e-3 && s <= 1e3)) {
      return(list(input = r_input, scale = 1.0))
    }
    return(list(input = r_input / (s * s), scale = s))
  }
  if (is.data.frame(r_input)) {
    sds <- vapply(r_input, function(v) stats::sd(as.numeric(v), na.rm = TRUE), numeric(1L))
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
  if (!is.null(fit$values))       fit$values       <- fit$values * s2
  if (!is.null(fit$e.values))     fit$e.values     <- fit$e.values * s2
  if (!is.null(fit$loadings))     fit$loadings[]   <- unclass(fit$loadings) * s
  if (!is.null(fit$Structure))    fit$Structure[]  <- unclass(fit$Structure) * s
  if (!is.null(fit$uniquenesses)) fit$uniquenesses <- fit$uniquenesses * s2
  if (!is.null(fit$communality))  fit$communality  <- fit$communality * s2
  if (!is.null(fit$communalities)) fit$communalities <- fit$communalities * s2
  if (!is.null(fit$residual))     fit$residual     <- fit$residual * s2
  if (!is.null(fit$Vaccounted) && "SS loadings" %in% rownames(fit$Vaccounted)) {
    fit$Vaccounted["SS loadings", ] <- fit$Vaccounted["SS loadings", ] * s2
  }
  fit
}

.parallel_analysis_impl <- function(
    mat_or_df, fa_method = "pc", n_iter = 20L, n_obs = NULL, seed = NULL) {
  old_mc <- options(mc.cores = 1L)
  on.exit(options(old_mc), add = TRUE)

  run_pa <- function() {
    if (is.matrix(mat_or_df)) {
      suppressWarnings(suppressMessages(
        psych::fa.parallel(mat_or_df, plot = FALSE, fa = fa_method, n.obs = n_obs, n.iter = as.integer(n_iter))
      ))
    } else {
      suppressWarnings(suppressMessages(
        psych::fa.parallel(mat_or_df, plot = FALSE, fa = fa_method, n.iter = as.integer(n_iter))
      ))
    }
  }

  pa <- if (!is.null(seed)) {
    jaspNg::jasp_with_seed(as.integer(seed), run_pa())
  } else {
    run_pa()
  }

  pc_based <- identical(fa_method, "pc")
  real_eig <- if (pc_based) as.numeric(pa$pc.values) else as.numeric(pa$fa.values)
  sim_mean <- if (pc_based) as.numeric(pa$pc.sim) else as.numeric(pa$fa.sim)
  p <- length(real_eig)
  vals <- pa$values
  sim_eig <- vals[, (ncol(vals) - p + 1L):ncol(vals), drop = FALSE]

  list(
    real_eig = real_eig,
    pc_values = as.numeric(pa$pc.values),
    fa_values = as.numeric(pa$fa.values),
    thresholds = list(
      mean         = unname(colMeans(sim_eig, na.rm = TRUE)),
      percentile95 = unname(apply(sim_eig, 2L, stats::quantile, probs = 0.95, na.rm = TRUE))
    ),
    sim_mean = sim_mean
  )
}

.step_parallel_analysis <- jaspNg::jasp_step(cache = "always") %jasp% function(
    mat_or_df, fa_method = "pc", n_iter = 20L, n_obs = NULL, seed = 1L) {
  .parallel_analysis_impl(mat_or_df, fa_method = fa_method, n_iter = n_iter, n_obs = n_obs, seed = seed)
}

.run_parallel_analysis <- function(mat_or_df, fa_method, n_iter, n_obs, set_seed, seed) {
  if (isTRUE(set_seed)) {
    .step_parallel_analysis(
      mat_or_df = mat_or_df,
      fa_method = fa_method,
      n_iter    = as.integer(n_iter),
      n_obs     = n_obs,
      seed      = as.integer(seed)
    )
  } else {
    .parallel_analysis_impl(
      mat_or_df = mat_or_df,
      fa_method = fa_method,
      n_iter    = as.integer(n_iter),
      n_obs     = n_obs,
      seed      = NULL
    )
  }
}

.pa_suggested_count <- function(real_eig, sim_thr) {
  idx <- which(!(real_eig > sim_thr))[1L]
  if (is.na(idx)) length(real_eig) else as.integer(idx - 1L)
}

.emit_kmo_table <- function(report, kmo_res, amap, id = "assumptions/kmo") {
  vars <- names(kmo_res$MSAi)
  disp_vars <- vapply(vars, function(v) amap$safe_to_display[[v]] %||% v, character(1L), USE.NAMES = FALSE)
  rows <- vector("list", length(vars) + 1L)
  rows[[1L]] <- list(variable = "Overall", msa = as.numeric(kmo_res$MSA))
  for (i in seq_along(vars)) {
    rows[[i + 1L]] <- list(variable = disp_vars[i], msa = as.numeric(kmo_res$MSAi[i]))
  }
  report$table(
    id = id,
    title = "Kaiser-Meyer-Olkin Test",
    columns = list(
      jaspNg::jasp_col("variable", "", "string"),
      jaspNg::jasp_col("msa", "MSA", "number")
    ),
    rows = rows
  )
}

.emit_bartlett_table <- function(report, bar_res, id = "assumptions/bartlett") {
  report$table(
    id = id,
    title = "Bartlett's Test",
    columns = list(
      jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = list(list(
      chisq = as.numeric(bar_res$chisq),
      df    = as.integer(round(bar_res$df)),
      p     = as.numeric(bar_res$p.value)
    ))
  )
}

.emit_mardia_table <- function(report, mar_res, k, id = "assumptions/mardia") {
  df_skew <- as.integer(round((k * (k + 1L) * (k + 2L)) / 6L))
  if (is.null(mar_res)) {
    rows <- list(
      list(test = "Skewness", coef = NA_real_, stat = NA_real_, df = df_skew, p = NA_real_),
      list(test = "Small Sample Skewness", coef = NA_real_, stat = NA_real_, df = df_skew, p = NA_real_),
      list(test = "Kurtosis", coef = NA_real_, stat = NA_real_, df = NULL, p = NA_real_)
    )
    fns <- .make_fn("Mardia's test could not be computed because the covariance matrix is singular.")
  } else {
    rows <- list(
      list(test = "Skewness", coef = as.numeric(mar_res$b1p), stat = as.numeric(mar_res$skew), df = df_skew, p = as.numeric(mar_res$p.skew)),
      list(test = "Small Sample Skewness", coef = as.numeric(mar_res$b1p), stat = as.numeric(mar_res$small.skew), df = df_skew, p = as.numeric(mar_res$p.small)),
      list(test = "Kurtosis", coef = as.numeric(mar_res$b2p), stat = as.numeric(mar_res$kurtosis), df = NULL, p = as.numeric(mar_res$p.kurt))
    )
    fns <- .make_fn("The statistic for skewness is assumed to be Chi-squared distributed and the statistic for kurtosis standard normal.")
  }
  report$table(
    id = id,
    title = "Mardia's Test of Multivariate Normality",
    columns = list(
      jaspNg::jasp_col("test", "", "string"),
      jaspNg::jasp_col("coef", "Value", "number"),
      jaspNg::jasp_col("stat", "Statistic", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ),
    rows = rows,
    footnotes = fns
  )
}

.emit_matrix_table <- function(report, id, title, mat, row_labels, col_labels = row_labels,
                               lower_tri_only = FALSE) {
  p <- ncol(mat)
  cols <- list(jaspNg::jasp_col("var", "", "string"))
  for (j in seq_len(p)) {
    cols[[j + 1L]] <- jaspNg::jasp_col(paste0("c", j), col_labels[j], "number")
  }
  rows <- vector("list", nrow(mat))
  for (i in seq_len(nrow(mat))) {
    r <- list(var = row_labels[i])
    for (j in seq_len(p)) {
      if (isTRUE(lower_tri_only) && j > i) {
        r[[paste0("c", j)]] <- NULL
      } else {
        v <- as.numeric(mat[i, j])
        r[[paste0("c", j)]] <- if (is.finite(v)) v else NULL
      }
    }
    rows[[i]] <- r
  }
  report$table(id = id, title = title, columns = cols, rows = rows)
}

.emit_scores_output_columns <- function(report, scores_mat, prefix, col_suffixes, complete_mask,
                                        nrow_all, data, key_prefix = "score") {
  if (is.null(scores_mat) || ncol(scores_mat) == 0L) return(invisible(NULL))
  k <- ncol(scores_mat)
  for (j in seq_len(k)) {
    suf <- if (j <= length(col_suffixes)) col_suffixes[j] else as.character(j)
    cname <- paste0(prefix, "_", suf)
    vals <- rep(NA_real_, nrow_all)
    vals[complete_mask] <- as.numeric(scores_mat[, j])
    report$output_column(
      key         = paste0(key_prefix, "_", j),
      name        = cname,
      values      = vals,
      target      = data,
      column_type = "scale"
    )
  }
  invisible(NULL)
}
