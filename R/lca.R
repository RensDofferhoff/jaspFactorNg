# Latent Class Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `latentClassAnalysis.qml` with Classic numerical parity.

latentClassAnalysisOptions <- jaspNg::jasp_options(
  indicators                                   = jaspNg::opt_vars(default = character(0)),
  number_of_classes                            = jaspNg::opt_int(default = 1L, min = 1L),
  model_selection                              = jaspNg::opt_enum(c("all", "bic", "aic", "manual"), default = "all"),
  selected_classes                             = jaspNg::opt_int(default = 1L, min = 1L),
  number_of_random_starts                      = jaspNg::opt_int(default = 1L, min = 1L, alias = "nrep"),
  max_iterations                               = jaspNg::opt_int(default = 1000L, min = 1L),
  set_seed                                     = jaspNg::opt_bool(default = FALSE),
  seed                                         = jaspNg::opt_int(default = 1L),
  na_action                                    = jaspNg::opt_enum(c("include", "listwise"), default = "include", alias = "missingValues"),
  item_response_probabilities                  = jaspNg::opt_bool(default = TRUE),
  item_response_probabilities_plot             = jaspNg::opt_bool(default = FALSE),
  item_response_probabilities_plot_label_rotation = jaspNg::opt_bool(default = FALSE, alias = "rotatePlotLabels"),
  item_response_probabilities_plot_legend      = jaspNg::opt_bool(default = FALSE, alias = "showLevelsLegend"),
  number_of_classes_saved_to_data              = jaspNg::opt_int(default = 1L, min = 1L, alias = "saveForClasses"),
  class_probability_saved_to_data              = jaspNg::opt_bool(default = FALSE, alias = "saveClassProbabilities"),
  class_probability_saved_to_data_prefix       = jaspNg::opt_string(default = "classProb", alias = "saveClassProbabilitiesPrefix"),
  classification_saved_to_data                 = jaspNg::opt_bool(default = FALSE, alias = "saveClassification"),
  classification_saved_to_data_column          = jaspNg::opt_string(default = "classAssignment", alias = "saveClassificationColumn"),
  plot_width                                   = jaspNg::opt_int(default = 480L),
  plot_height                                  = jaspNg::opt_int(default = 320L)
)

.lca_relative_entropy <- function(fit, k) {
  if (is.null(fit) || inherits(fit, "error") || k <= 1L || is.null(fit$posterior)) return(NA_real_)
  post <- fit$posterior
  n <- nrow(post)
  if (n < 1L) return(NA_real_)
  p_safe <- pmax(post, 1e-300)
  ent <- 1.0 - sum(-post * log(p_safe)) / (n * log(k))
  max(0.0, min(1.0, ent))
}

.lca_fit_k_impl <- function(lca_df, k, max_iter, nrep, na_rm, seed = NULL) {
  safe_cols <- names(lca_df)
  f <- stats::as.formula(paste0("cbind(", paste(safe_cols, collapse = ", "), ") ~ 1"), env = baseenv())

  run_one_k <- function() {
    if (k == 1L || nrep <= 1L) {
      jaspNg::jasp_check_cancelled()
      return(tryCatch(
        suppressWarnings(poLCA::poLCA(
          formula = f,
          data    = lca_df,
          nclass  = as.integer(k),
          maxiter = as.integer(max_iter),
          nrep    = 1L,
          na.rm   = isTRUE(na_rm),
          verbose = FALSE,
          graphs  = FALSE,
          calc.se = TRUE
        )),
        error = function(e) e
      ))
    }

    best_fit <- NULL
    best_llik <- -Inf
    last_err <- NULL
    for (r in seq_len(nrep)) {
      jaspNg::jasp_check_cancelled()
      fit_r <- tryCatch(
        suppressWarnings(poLCA::poLCA(
          formula = f,
          data    = lca_df,
          nclass  = as.integer(k),
          maxiter = as.integer(max_iter),
          nrep    = 1L,
          na.rm   = isTRUE(na_rm),
          verbose = FALSE,
          graphs  = FALSE,
          calc.se = TRUE
        )),
        error = function(e) e
      )
      if (inherits(fit_r, "error")) {
        last_err <- fit_r
      } else if (!is.null(fit_r) && is.finite(fit_r$llik) && fit_r$llik > best_llik) {
        best_llik <- fit_r$llik
        best_fit <- fit_r
      }
    }
    if (!is.null(best_fit)) best_fit else (last_err %||% simpleError("poLCA estimation failed."))
  }

  if (!is.null(seed)) {
    jaspNg::jasp_with_seed(as.integer(seed), run_one_k())
  } else {
    run_one_k()
  }
}

.step_lca_fit_k <- jaspNg::jasp_step(cache = "always") %jasp% function(
    lca_df, k, max_iter, nrep, na_rm, seed = 1L) {
  .lca_fit_k_impl(lca_df, k = k, max_iter = max_iter, nrep = nrep, na_rm = na_rm, seed = seed)
}

.lca_emit_model_outputs <- function(report, fit, k, indicators, amap, lvls_by_var, opts,
                                    section_id = NULL, section_title = NULL) {
  prev_rows <- if (is.null(fit) || inherits(fit, "error")) {
    list()
  } else {
    modal_props <- tabulate(fit$predclass, nbins = k) / max(1L, length(fit$predclass))
    lapply(seq_len(k), function(ci) {
      se_v <- if (!is.null(fit$P.se) && length(fit$P.se) >= ci && is.finite(fit$P.se[ci])) as.numeric(fit$P.se[ci]) else NULL
      list(
        class_num        = as.integer(ci),
        class            = sprintf("Class %d", ci),
        proportion       = as.numeric(fit$P[ci]),
        se               = se_v,
        modal_proportion = as.numeric(modal_props[ci])
      )
    })
  }

  prev_id <- if (is.null(section_id)) "prevalences" else paste0(section_id, "/prevalences")
  prev_node <- report$table(
    id = prev_id,
    title = if (is.null(section_title)) "Class Prevalences" else sprintf("Class Prevalences (%s)", section_title),
    columns = list(
      jaspNg::jasp_col("class_num", "Class #", "int"),
      jaspNg::jasp_col("class", "Class", "string"),
      jaspNg::jasp_col("proportion", "Proportion", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("modal_proportion", "Modal proportion", "number")
    ),
    rows = prev_rows
  )

  if (is.null(fit) || inherits(fit, "error")) return(invisible(NULL))

  if (isTRUE(opts$item_response_probabilities)) {
    for (i in seq_along(indicators)) {
      sv <- amap$safe[i]
      dv <- amap$display[i]
      lvls <- lvls_by_var[[sv]]
      pmat <- fit$probs[[sv]]
      cols <- c(
        list(jaspNg::jasp_col("class", "Class", "string")),
        lapply(seq_along(lvls), function(j) jaspNg::jasp_col(paste0("cat", j), lvls[j], "number"))
      )
      rows <- lapply(seq_len(k), function(ci) {
        r <- list(class = sprintf("Class %d", ci))
        for (j in seq_along(lvls)) r[[paste0("cat", j)]] <- as.numeric(pmat[ci, j])
        r
      })
      tid <- if (is.null(section_id)) paste0("probs/", sv) else paste0(section_id, "/probs/", sv)
      ttitle <- if (is.null(section_title)) dv else sprintf("%s (%s)", dv, section_title)
      report$table(id = tid, title = ttitle, columns = cols, rows = rows)
    }
  }

  if (isTRUE(opts$item_response_probabilities_plot)) {
    all_same <- length(lvls_by_var) <= 1L || all(vapply(lvls_by_var[-1L], identical, logical(1L), lvls_by_var[[1L]]))
    parts <- list()
    for (i in seq_along(indicators)) {
      sv <- amap$safe[i]
      dv <- amap$display[i]
      lvls <- lvls_by_var[[sv]]
      pmat <- fit$probs[[sv]]
      for (ci in seq_len(k)) {
        ck <- if (all_same) lvls else paste0(dv, ": ", lvls)
        parts[[length(parts) + 1L]] <- data.frame(
          indicator    = rep(dv, length(lvls)),
          class        = rep(sprintf("Class %d", ci), length(lvls)),
          category     = lvls,
          category_key = ck,
          probability  = as.numeric(pmat[ci, ]),
          stringsAsFactors = FALSE
        )
      }
    }
    prob_df <- do.call(rbind, parts)
    class_lvls <- sprintf("Class %d", seq_len(k))
    p_w <- max(420L, as.integer(120L * length(indicators) + if (isTRUE(opts$item_response_probabilities_plot_legend)) 140L else 0L))
    pan_h <- max(140L, as.integer(180L + if (isTRUE(opts$item_response_probabilities_plot_label_rotation)) 40L else 0L))
    tot_h <- pan_h * k
    spec <- .plot_lca_item_probs(
      prob_df          = prob_df,
      indicator_labels = amap$display,
      class_levels     = class_lvls,
      rotate_labels    = opts$item_response_probabilities_plot_label_rotation,
      show_legend      = opts$item_response_probabilities_plot_legend,
      width            = p_w,
      panel_height     = pan_h
    )
    if (!is.null(spec)) {
      pid <- if (is.null(section_id)) "plots/item_probs" else paste0("plots/item_probs_", k)
      ptitle <- if (is.null(section_title)) "Item-Response Probabilities" else sprintf("Item-Response Probabilities (%s)", section_title)
      report$plot(pid, ptitle, spec, width = p_w, height = tot_h)
    }
  }
  invisible(prev_node)
}

#' Latent Class Analysis (`jaspFactorNg`).
#' @export
latentClassAnalysis <- jaspNg::jasp_analysis(
  "latentClassAnalysis",
  options = latentClassAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$indicators) < 2L) {
    report$callout(
      id = "hint",
      content = "Assign at least two categorical indicators to perform Latent Class Analysis.",
      level = "info",
      title = "Latent Class Analysis"
    )
    return(report)
  }

  indics <- opts$indicators
  sub <- data$select(indics)
  df_raw <- sub$to_data_frame(include_row_id = FALSE)
  amap <- .make_alias_map(indics, data, prefix = "v")

  lca_cols <- vector("list", length(indics))
  names(lca_cols) <- amap$safe
  lvls_by_var <- vector("list", length(indics))
  names(lvls_by_var) <- amap$safe

  for (i in seq_along(indics)) {
    raw_col <- df_raw[[indics[i]]]
    lvls <- jaspNg::jasp_factor_levels(raw_col, observed_only = TRUE)
    fvec <- factor(jaspNg::jasp_format_level(raw_col), levels = lvls)
    if (nlevels(fvec) < 2L) {
      jaspNg::jasp_validation_error(
        sprintf("Indicator '%s' must have at least 2 distinct observed categories.", amap$display[i]),
        option = "indicators",
        variable = amap$display[i],
        code = "min_levels"
      )
    }
    lvls_by_var[[i]] <- levels(fvec)
    lca_cols[[i]] <- as.integer(fvec)
  }
  lca_df <- as.data.frame(lca_cols, stringsAsFactors = FALSE)
  complete_mask <- stats::complete.cases(lca_df)
  nrow_all <- nrow(lca_df)
  na_rm <- identical(opts$na_action, "listwise")
  if (sum(complete_mask) < 2L && isTRUE(na_rm)) {
    jaspNg::jasp_validation_error("Not enough complete cases to fit Latent Class Analysis.")
  }

  K <- as.integer(opts$number_of_classes)
  fits <- vector("list", K)
  for (k in seq_len(K)) {
    jaspNg::jasp_check_cancelled()
    fits[[k]] <- if (isTRUE(opts$set_seed)) {
      .step_lca_fit_k(
        lca_df   = lca_df,
        k        = k,
        max_iter = opts$max_iterations,
        nrep     = opts$number_of_random_starts,
        na_rm    = na_rm,
        seed     = as.integer(opts$seed)
      )
    } else {
      .lca_fit_k_impl(
        lca_df   = lca_df,
        k        = k,
        max_iter = opts$max_iterations,
        nrep     = opts$number_of_random_starts,
        na_rm    = na_rm,
        seed     = NULL
      )
    }
  }

  # 1. Model Fit comparison table
  fit_rows <- lapply(seq_len(K), function(k) {
    fk <- fits[[k]]
    if (is.null(fk) || inherits(fk, "error")) {
      return(list(classes = as.integer(k), aic = NULL, bic = NULL, llik = NULL,
                  gsq = NULL, chisq = NULL, df = NULL, nobs = NULL, entropy = NULL))
    }
    list(
      classes = as.integer(k),
      aic     = as.numeric(fk$aic),
      bic     = as.numeric(fk$bic),
      llik    = as.numeric(fk$llik),
      gsq     = as.numeric(fk$Gsq),
      chisq   = as.numeric(fk$Chisq),
      df      = as.integer(fk$resid.df),
      nobs    = as.integer(fk$Nobs),
      entropy = .lca_relative_entropy(fk, k)
    )
  })
  report$table(
    id = "fit",
    title = "Model Fit",
    columns = list(
      jaspNg::jasp_col("classes", "Classes", "int"),
      jaspNg::jasp_col("aic", "AIC", "number"),
      jaspNg::jasp_col("bic", "BIC", "number"),
      jaspNg::jasp_col("llik", "Log-likelihood", "number"),
      jaspNg::jasp_col("gsq", "G\u00b2", "number"),
      jaspNg::jasp_col("chisq", "\u03a7\u00b2", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("nobs", "N", "int"),
      jaspNg::jasp_col("entropy", "Entropy", "number")
    ),
    rows = fit_rows
  )

  # 2. Per-model or selected-model outputs
  if (identical(opts$model_selection, "all")) {
    for (k in seq_len(K)) {
      sec_id <- paste0("model_", k)
      sec_title <- sprintf("%d %s", k, if (k == 1L) "Class" else "Classes")
      .lca_emit_model_outputs(report, fits[[k]], k, indics, amap, lvls_by_var, opts,
                              section_id = sec_id, section_title = sec_title)
    }
  } else {
    bics <- vapply(fits, function(f) if (is.null(f) || inherits(f, "error")) Inf else as.numeric(f$bic), numeric(1L))
    aics <- vapply(fits, function(f) if (is.null(f) || inherits(f, "error")) Inf else as.numeric(f$aic), numeric(1L))
    best_k <- switch(opts$model_selection,
      bic    = if (any(is.finite(bics))) which.min(bics) else 1L,
      aic    = if (any(is.finite(aics))) which.min(aics) else 1L,
      manual = min(max(1L, as.integer(opts$selected_classes)), K),
      1L
    )
    .lca_emit_model_outputs(report, fits[[best_k]], best_k, indics, amap, lvls_by_var, opts)
  }

  # 3. Save class probabilities & classification to dataset
  want_probs <- isTRUE(opts$class_probability_saved_to_data)
  want_class <- isTRUE(opts$classification_saved_to_data)
  if (want_probs || want_class) {
    save_k <- min(max(1L, as.integer(opts$number_of_classes_saved_to_data)), K)
    save_fit <- fits[[save_k]]
    if (!is.null(save_fit) && !inherits(save_fit, "error")) {
      eff_mask <- if (isTRUE(na_rm)) complete_mask else rep(TRUE, nrow_all)
      if (nrow(save_fit$posterior) == sum(eff_mask)) {
        if (want_probs) {
          .emit_scores_output_columns(
            report        = report,
            scores_mat    = save_fit$posterior,
            prefix        = opts$class_probability_saved_to_data_prefix,
            col_suffixes  = paste0("C", seq_len(save_k)),
            complete_mask = eff_mask,
            nrow_all      = nrow_all,
            data          = data,
            key_prefix    = "lca_prob"
          )
        }
        if (want_class) {
          cls_vals <- rep(NA_character_, nrow_all)
          cls_vals[eff_mask] <- paste0("Class ", save_fit$predclass)
          report$output_column(
            key         = "lca_class",
            name        = opts$classification_saved_to_data_column,
            values      = cls_vals,
            target      = data,
            column_type = "nominal",
            levels      = paste0("Class ", seq_len(save_k))
          )
        }
      }
    }
  }

  report
}
