# Comprehensive 4-layer test suite for `jaspFactorNg` (all 5 analyses).

test_that("Layer 0: jaspFactorNg passes strict jasp_check() and manifest schema checks", {
  warnings <- jaspNg::jasp_check(jaspFactorNg::MODULE, check_qml_options = TRUE)
  expect_equal(warnings, character(0))

  ui_dir <- jaspFactorNg::MODULE$ui_dir
  manifest <- jsonlite::fromJSON(file.path(ui_dir, "jasp-module.json"), simplifyVector = FALSE)
  expect_identical(manifest$name, "jaspFactorNg")
  expect_identical(manifest$runtime, "r-ng")
  expect_identical(manifest$minJaspVersion, "0.96.0")
  expect_identical(
    unlist(manifest$analyses, use.names = FALSE),
    c("numberOfFactors", "principalComponentAnalysis", "exploratoryFactorAnalysis",
      "confirmatoryFactorAnalysis", "latentClassAnalysis")
  )
})

test_that("Layer 1: Classic oracle parity across ALL 5 analyses (all 9 oracle cases)", {
  oracle <- jsonlite::fromJSON(
    testthat::test_path("fixtures/classic_factor_oracle.json"),
    simplifyVector = FALSE
  )
  df_ma  <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)
  df_dbg <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  df_lca <- utils::read.csv(testthat::test_path("fixtures/lca_items.csv"), stringsAsFactors = FALSE)

  td <- tempfile("jasp_factor_oracle_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  ds_ma  <- jaspNg::jasp_dataset_from_df(df_ma, file.path(td, "mental_ability.arrow"), dataset_id = "ma")
  ds_dbg <- jaspNg::jasp_dataset_from_df(df_dbg, file.path(td, "debug.arrow"), dataset_id = "dbg")
  ds_lca <- jaspNg::jasp_dataset_from_df(df_lca, file.path(td, "lca.arrow"), dataset_id = "lca")

  num_or_na <- function(x) {
    if (is.null(x) || length(x) == 0L || identical(x, "")) return(NA_real_)
    suppressWarnings(as.numeric(x))
  }
  expect_num <- function(got, want, tol = 1e-6, info = "") {
    g <- num_or_na(got); w <- num_or_na(want)
    if (is.na(w)) {
      expect_true(is.na(g), info = paste(info, "expected NA, got", format(g)))
    } else {
      limit <- tol * max(1, abs(w))
      expect_true(
        is.finite(g) && abs(g - w) <= limit,
        info = sprintf("%s got %s want %s (|diff|=%s > %s)", info, format(g), format(w), format(abs(g - w)), format(limit))
      )
    }
  }
  run_case <- function(cname) {
    cobj <- oracle$cases[[cname]]
    ds <- switch(cobj$dataset,
      mental_ability.csv = ds_ma,
      debug.csv          = ds_dbg,
      lca_items.csv      = ds_lca,
      stop("Unknown dataset: ", cobj$dataset)
    )
    fn <- jaspFactorNg::MODULE$analyses[[cobj$analysis]]
    res <- jaspNg::jasp_test_run(fn, ds, cobj$options)
    jaspNg::expect_valid_document(res$document)
    list(cobj = cobj, res = res)
  }

  # 1 & 2. nof_pc and nof_fa
  for (cname in c("nof_pc", "nof_fa")) {
    out <- run_case(cname)
    ct <- out$cobj$tables
    nt_sum <- out$res$table("summary")$rows
    co_sum <- ct[["nofContainer/collection/nofContainer_summaryTable"]]$rows
    expect_equal(length(nt_sum), length(co_sum), info = cname)
    for (i in seq_along(co_sum)) {
      expect_identical(nt_sum[[i]]$method, co_sum[[i]]$method)
      expect_equal(nt_sum[[i]]$n, as.integer(co_sum[[i]]$n), info = paste(cname, "summary", i))
    }

    nt_pa <- out$res$table("parallel")$rows
    co_pa <- ct[["nofContainer/collection/nofContainer_parallelTable"]]$rows
    expect_equal(length(nt_pa), length(co_pa), info = cname)
    for (i in seq_along(co_pa)) {
      expect_identical(nt_pa[[i]]$col, co_pa[[i]]$col)
      expect_num(nt_pa[[i]]$val1, co_pa[[i]]$val1, 1e-6, paste(cname, "PA val1", i))
      expect_num(nt_pa[[i]]$val2, co_pa[[i]]$val2, 1e-6, paste(cname, "PA val2", i))
    }

    nt_map <- out$res$table("map")$rows
    co_map <- ct[["nofContainer/collection/nofContainer_mapTable"]]$rows
    expect_equal(length(nt_map), length(co_map), info = cname)
    for (i in seq_along(co_map)) {
      expect_identical(nt_map[[i]]$col, co_map[[i]]$col)
      expect_num(nt_map[[i]]$val, co_map[[i]]$val, 1e-6, paste(cname, "MAP", i))
    }
    expect_true("plots/scree" %in% out$res$node_ids)
  }

  by_var <- function(rows) {
    stats::setNames(rows, vapply(rows, function(r) r$variable, character(1L)))
  }

  # 3. pca_promax_parallel
  r3 <- run_case("pca_promax_parallel")
  ct3 <- r3$cobj$tables
  nt3_l <- by_var(r3$res$table("loadings")$rows)
  co3_l <- ct3$loadingsTable$rows
  expect_equal(length(nt3_l), length(co3_l))
  for (i in seq_along(co3_l)) {
    v <- co3_l[[i]]$variable
    expect_true(v %in% names(nt3_l), info = paste("pca3 var", v))
    expect_num(nt3_l[[v]]$c1, co3_l[[i]]$RC1, 1e-6, paste("pca3 c1", v))
    expect_num(nt3_l[[v]]$c2, co3_l[[i]]$RC3, 1e-6, paste("pca3 c2", v))
    expect_num(nt3_l[[v]]$c3, co3_l[[i]]$RC2, 1e-6, paste("pca3 c3", v))
    expect_num(nt3_l[[v]]$uniqueness, co3_l[[i]]$uniqueness, 1e-6, paste("pca3 uni", v))
  }
  r3_vars <- jaspNg::jasp_test_run(
    jaspFactorNg::principalComponentAnalysis, ds_ma,
    utils::modifyList(r3$cobj$options, list(loadingOrder = "variables"))
  )
  expect_identical(
    vapply(r3_vars$table("loadings")$rows, function(r) r$variable, character(1L)),
    paste0("x", 1:9)
  )
  nt3_e <- r3$res$table("eigen")$rows
  co3_e <- ct3$eigenTable$rows
  for (i in seq_along(co3_e)) {
    expect_num(nt3_e[[i]]$eigenvalue_unrotated, co3_e[[i]]$eigenvalue_unrotated, 1e-6)
    expect_num(nt3_e[[i]]$ss_rotated, co3_e[[i]]$ss_rotated, 1e-6)
    expect_num(nt3_e[[i]]$prop_var_rotated, co3_e[[i]]$prop_var_rotated, 1e-6)
    expect_num(nt3_e[[i]]$cum_var_rotated, co3_e[[i]]$cum_var_rotated, 1e-6)
  }
  nt3_c <- r3$res$table("correlations")$rows
  co3_c <- ct3$corTable$rows
  for (i in seq_along(co3_c)) {
    expect_num(nt3_c[[i]]$c1, co3_c[[i]]$RC1, 1e-6)
    expect_num(nt3_c[[i]]$c2, co3_c[[i]]$RC3, 1e-6)
    expect_num(nt3_c[[i]]$c3, co3_c[[i]]$RC2, 1e-6)
  }
  nt3_k <- r3$res$table("assumptions/kmo")$rows
  co3_k <- ct3$kmoTable$rows
  for (i in seq_along(co3_k)) {
    expect_num(nt3_k[[i]]$msa, co3_k[[i]]$msa, 1e-6)
  }
  nt3_b <- r3$res$table("assumptions/bartlett")$rows[[1L]]
  co3_b <- ct3$bartlettTable$rows[[1L]]
  expect_num(nt3_b$chisq, co3_b$chisq, 1e-6)
  expect_equal(nt3_b$df, as.integer(co3_b$df))
  expect_num(nt3_b$p, co3_b$p, 1e-10)

  # 4. pca_varimax_manual
  r4 <- run_case("pca_varimax_manual")
  ct4 <- r4$cobj$tables
  nt4_l <- by_var(r4$res$table("loadings")$rows)
  co4_l <- ct4$loadingsTable$rows
  expect_equal(length(nt4_l), length(co4_l))
  for (i in seq_along(co4_l)) {
    v <- co4_l[[i]]$variable
    expect_true(v %in% names(nt4_l), info = paste("pca4 var", v))
    expect_num(nt4_l[[v]]$c1, co4_l[[i]]$RC1, 1e-6)
    expect_num(nt4_l[[v]]$c2, co4_l[[i]]$RC3, 1e-6)
    expect_num(nt4_l[[v]]$c3, co4_l[[i]]$RC2, 1e-6)
    expect_num(nt4_l[[v]]$uniqueness, co4_l[[i]]$uniqueness, 1e-6)
  }
  nt4_e <- r4$res$table("eigen")$rows
  co4_e <- ct4$eigenTable$rows
  for (i in seq_along(co4_e)) {
    expect_num(nt4_e[[i]]$ss_rotated, co4_e[[i]]$ss_rotated, 1e-6)
    expect_num(nt4_e[[i]]$prop_var_rotated, co4_e[[i]]$prop_var_rotated, 1e-6)
    expect_num(nt4_e[[i]]$cum_var_rotated, co4_e[[i]]$cum_var_rotated, 1e-6)
  }

  # 5. efa_minres_promax
  r5 <- run_case("efa_minres_promax")
  ct5 <- r5$cobj$tables
  nt5_l <- by_var(r5$res$table("loadings")$rows)
  co5_l <- ct5$loadingsTable$rows
  expect_equal(length(nt5_l), length(co5_l))
  for (i in seq_along(co5_l)) {
    v <- co5_l[[i]]$variable
    expect_true(v %in% names(nt5_l), info = paste("efa minres var", v))
    expect_num(nt5_l[[v]]$c1, co5_l[[i]]$MR1, 1e-4, paste("efa minres MR1", v))
    expect_num(nt5_l[[v]]$c2, co5_l[[i]]$MR2, 1e-4, paste("efa minres MR2", v))
    expect_num(nt5_l[[v]]$c3, co5_l[[i]]$MR3, 1e-4, paste("efa minres MR3", v))
    expect_num(nt5_l[[v]]$uniqueness, co5_l[[i]]$uniqueness, 1e-4)
  }
  nt5_f <- r5$res$table("fit")$rows[[1L]]
  co5_f <- ct5$fitTable$rows[[1L]]
  expect_num(nt5_f$chisq, co5_f$chisq, 1e-4)
  expect_equal(nt5_f$df, as.integer(co5_f$df))
  expect_num(nt5_f$p, co5_f$p, 1e-4)
  expect_num(nt5_f$rmsea, co5_f$rmsea, 1e-4)
  expect_num(nt5_f$rmsea_lo, co5_f$rmsea_lo, 1e-4)
  expect_num(nt5_f$rmsea_hi, co5_f$rmsea_hi, 1e-4)
  expect_num(nt5_f$tli, co5_f$tli, 1e-4)
  expect_num(nt5_f$bic, co5_f$bic, 1e-4)

  nt5_c <- r5$res$table("correlations")$rows
  co5_c <- ct5$corTable$rows
  for (i in seq_along(co5_c)) {
    expect_num(nt5_c[[i]]$c1, co5_c[[i]]$MR1, 1e-4)
    expect_num(nt5_c[[i]]$c2, co5_c[[i]]$MR2, 1e-4)
    expect_num(nt5_c[[i]]$c3, co5_c[[i]]$MR3, 1e-4)
  }

  # 6. efa_ml_oblimin
  r6 <- run_case("efa_ml_oblimin")
  ct6 <- r6$cobj$tables
  nt6_l <- by_var(r6$res$table("loadings")$rows)
  co6_l <- ct6$loadingsTable$rows
  expect_equal(length(nt6_l), length(co6_l))
  for (i in seq_along(co6_l)) {
    v <- co6_l[[i]]$variable
    expect_true(v %in% names(nt6_l), info = paste("efa ml var", v))
    expect_num(nt6_l[[v]]$c1, co6_l[[i]]$ML1, 1e-4)
    expect_num(nt6_l[[v]]$c2, co6_l[[i]]$ML3, 1e-4)
    expect_num(nt6_l[[v]]$c3, co6_l[[i]]$ML2, 1e-4)
    expect_num(nt6_l[[v]]$uniqueness, co6_l[[i]]$uniqueness, 1e-4)
  }
  nt6_f <- r6$res$table("fit")$rows[[1L]]
  co6_f <- ct6$fitTable$rows[[1L]]
  expect_num(nt6_f$chisq, co6_f$chisq, 1e-4)
  expect_num(nt6_f$p, co6_f$p, 1e-4)
  expect_num(nt6_f$rmsea, co6_f$rmsea, 1e-4)
  expect_num(nt6_f$tli, co6_f$tli, 1e-4)
  expect_num(nt6_f$bic, co6_f$bic, 1e-4)

  # 7. cfa_holzinger_3factor
  r7 <- run_case("cfa_holzinger_3factor")
  ct7 <- r7$cobj$tables
  co7_fit <- ct7$fitTable$rows[[1L]]
  nt7_chi <- r7$res$table("fit/chisq")$rows[[2L]]
  expect_num(nt7_chi$chisq, co7_fit$chisq, 1e-6)
  expect_equal(nt7_chi$df, as.integer(co7_fit$df))
  expect_num(nt7_chi$pvalue, co7_fit$pvalue, 1e-8)

  idx_rows <- stats::setNames(r7$res$table("fit/indices")$rows, vapply(r7$res$table("fit/indices")$rows, `[[`, character(1L), "index"))
  ic_rows  <- stats::setNames(r7$res$table("fit/ic")$rows, vapply(r7$res$table("fit/ic")$rows, `[[`, character(1L), "index"))
  oth_rows <- stats::setNames(r7$res$table("fit/others")$rows, vapply(r7$res$table("fit/others")$rows, `[[`, character(1L), "index"))

  expect_num(idx_rows[["Comparative Fit Index (CFI)"]]$value, co7_fit$cfi, 1e-6)
  expect_num(idx_rows[["Tucker-Lewis Index (TLI)"]]$value, co7_fit$tli, 1e-6)
  expect_num(idx_rows[["Bentler-Bonett Non-normed Fit Index (NNFI)"]]$value, co7_fit$nnfi, 1e-6)
  expect_num(idx_rows[["Bentler-Bonett Normed Fit Index (NFI)"]]$value, co7_fit$nfi, 1e-6)
  expect_num(idx_rows[["Parsimony Normed Fit Index (PNFI)"]]$value, co7_fit$pnfi, 1e-6)
  expect_num(idx_rows[["Bollen's Relative Fit Index (RFI)"]]$value, co7_fit$rfi, 1e-6)
  expect_num(idx_rows[["Bollen's Incremental Fit Index (IFI)"]]$value, co7_fit$ifi, 1e-6)
  expect_num(idx_rows[["Relative Noncentrality Index (RNI)"]]$value, co7_fit$rni, 1e-6)
  expect_num(ic_rows[["Number of free parameters"]]$value, co7_fit$npar, 1e-12)
  expect_num(ic_rows[["Akaike (AIC)"]]$value, co7_fit$aic, 1e-6)
  expect_num(ic_rows[["Bayesian (BIC)"]]$value, co7_fit$bic, 1e-6)
  expect_num(ic_rows[["Sample-size adjusted Bayesian (SSABIC)"]]$value, co7_fit$bic2, 1e-6)
  expect_num(oth_rows[["Root mean square error of approximation (RMSEA)"]]$value, co7_fit$rmsea, 1e-6)
  expect_num(oth_rows[["RMSEA 90% CI lower bound"]]$value, co7_fit$rmsea.ci.lower, 1e-6)
  expect_num(oth_rows[["RMSEA 90% CI upper bound"]]$value, co7_fit$rmsea.ci.upper, 1e-6)
  expect_num(oth_rows[["RMSEA p-value"]]$value, co7_fit$rmsea.pvalue, 1e-6)
  expect_num(oth_rows[["Standardized root mean square residual (SRMR)"]]$value, co7_fit$srmr, 1e-6)
  expect_num(oth_rows[["Goodness of fit index (GFI)"]]$value, co7_fit$gfi, 1e-6)
  expect_false("Adjusted goodness of fit index (AGFI)" %in% names(oth_rows))
  expect_num(oth_rows[["Expected cross validation index (ECVI)"]]$value, co7_fit$ecvi, 1e-6)

  nt7_fl_tbl <- r7$res$table("estimates/loadings")
  expect_identical(nt7_fl_tbl$columns[[3L]]$label, "Std. estimate")
  nt7_fl <- nt7_fl_tbl$rows
  co7_fl <- ct7$loadingsTable$rows
  for (i in seq_along(co7_fl)) {
    expect_identical(nt7_fl[[i]]$lhs, co7_fl[[i]]$lhs)
    expect_identical(nt7_fl[[i]]$rhs, co7_fl[[i]]$rhs)
    expect_num(nt7_fl[[i]]$est, co7_fl[[i]]$std.all, 1e-6)
  }
  nt7_fc <- r7$res$table("estimates/factor_covariances")$rows
  co7_fc <- ct7$covariancesTable$rows
  for (i in seq_along(co7_fc)) {
    expect_num(nt7_fc[[i]]$est, co7_fc[[i]]$std.all, 1e-6)
  }
  nt7_r2 <- r7$res$table("r_squared")$rows
  co7_r2 <- ct7$rSquaredTable$rows
  for (i in seq_along(co7_r2)) {
    expect_num(nt7_r2[[i]]$r2, co7_r2[[i]]$r2, 1e-6)
  }

  # 8. lca_debug
  r8 <- run_case("lca_debug")
  ct8 <- r8$cobj$tables
  nt8_fit <- r8$res$table("fit")$rows
  co8_fit <- ct8[["modelContainer/collection/modelContainer_fitTable"]]$rows
  expect_equal(length(nt8_fit), length(co8_fit))
  for (i in seq_along(co8_fit)) {
    expect_equal(nt8_fit[[i]]$classes, as.integer(co8_fit[[i]]$classes))
    expect_num(nt8_fit[[i]]$aic, co8_fit[[i]]$aic, 1e-6)
    expect_num(nt8_fit[[i]]$bic, co8_fit[[i]]$bic, 1e-6)
    expect_num(nt8_fit[[i]]$llik, co8_fit[[i]]$llik, 1e-6)
    expect_num(nt8_fit[[i]]$gsq, co8_fit[[i]]$gsq, 1e-6)
    expect_equal(nt8_fit[[i]]$df, as.integer(co8_fit[[i]]$df))
    expect_equal(nt8_fit[[i]]$nobs, as.integer(co8_fit[[i]]$nobs))
  }
  for (k in 1:2) {
    nt_p <- r8$res$table(sprintf("model_%d/prevalences", k))$rows
    co_p <- ct8[[sprintf("modelContainer/collection/modelContainer_model_%d/collection/modelContainer_model_%d_prevalencesTable", k, k)]]$rows
    expect_equal(length(nt_p), length(co_p))
    for (ci in seq_along(co_p)) {
      expect_num(nt_p[[ci]]$proportion, co_p[[ci]]$proportion, 1e-6)
      expect_num(nt_p[[ci]]$se, co_p[[ci]]$se, 1e-6)
      expect_num(nt_p[[ci]]$modal_proportion, co_p[[ci]]$modalProportion, 1e-6)
    }
    inds <- c("facGender", "facExperim", "facFive", "contBinom")
    for (vi in seq_along(inds)) {
      v <- inds[vi]
      nt_pr <- r8$res$table(sprintf("model_%d/probs/v%d", k, vi))$rows
      co_pr <- ct8[[sprintf("modelContainer/collection/modelContainer_model_%d/collection/modelContainer_model_%d_probsContainer/collection/modelContainer_model_%d_probsContainer_%s", k, k, k, v)]]$rows
      for (ci in seq_along(co_pr)) {
        for (cname in grep("^cat", names(co_pr[[ci]]), value = TRUE)) {
          expect_num(nt_pr[[ci]][[cname]], co_pr[[ci]][[cname]], 1e-6, paste(k, v, ci, cname))
        }
      }
    }
  }

  # 9. lca_two_class
  r9 <- run_case("lca_two_class")
  ct9 <- r9$cobj$tables
  nt9_fit <- r9$res$table("fit")$rows
  co9_fit <- ct9$fitTable$rows
  expect_equal(length(nt9_fit), length(co9_fit))
  for (i in seq_along(co9_fit)) {
    expect_equal(nt9_fit[[i]]$classes, as.integer(co9_fit[[i]]$classes))
    expect_num(nt9_fit[[i]]$aic, co9_fit[[i]]$aic, 1e-6)
    expect_num(nt9_fit[[i]]$bic, co9_fit[[i]]$bic, 1e-6)
    expect_num(nt9_fit[[i]]$llik, co9_fit[[i]]$llik, 1e-6)
    expect_num(nt9_fit[[i]]$gsq, co9_fit[[i]]$gsq, 1e-6)
    expect_num(nt9_fit[[i]]$chisq, co9_fit[[i]]$chisq, 1e-6)
    expect_equal(nt9_fit[[i]]$df, as.integer(co9_fit[[i]]$df))
    expect_equal(nt9_fit[[i]]$nobs, as.integer(co9_fit[[i]]$nobs))
  }
  nt9_p <- r9$res$table("prevalences")$rows
  co9_p <- ct9$prevalencesTable$rows
  expect_equal(length(nt9_p), length(co9_p))
  for (i in seq_along(co9_p)) {
    expect_num(nt9_p[[i]]$proportion, co9_p[[i]]$proportion, 1e-6)
  }
})

test_that("Layer 2: Step DAG & CAS hits across all 5 analyses when toggling display/plot options", {
  df_ma  <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)
  df_lca <- utils::read.csv(testthat::test_path("fixtures/lca_items.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_factor_cas_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  ds_ma  <- jaspNg::jasp_dataset_from_df(df_ma, file.path(td, "ma.arrow"))
  ds_lca <- jaspNg::jasp_dataset_from_df(df_lca, file.path(td, "lca.arrow"))
  cas    <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))

  vars_x <- paste0("x", 1:9)

  # NoF CAS
  nof_o1 <- list(variables = vars_x, parallelAnalysisThreshold = "percentile95", setSeed = TRUE, seed = 1L, mapTable = FALSE)
  r_nof1 <- jaspNg::jasp_run_analysis(jaspFactorNg::numberOfFactors, ds_ma, nof_o1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_nof1$stats$misses_persisted, 2L)
  nof_o2 <- list(variables = vars_x, parallelAnalysisThreshold = "mean", setSeed = TRUE, seed = 1L, mapTable = TRUE, eigenvalueThreshold = 0.8)
  r_nof2 <- jaspNg::jasp_run_analysis(jaspFactorNg::numberOfFactors, ds_ma, nof_o2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_nof2$stats$hits, 2L)

  # PCA CAS
  pca_o1 <- list(variables = vars_x, manualNumberOfComponents = 3L, loadingsDisplayLimit = 0.0, pathDiagram = FALSE)
  r_pca1 <- jaspNg::jasp_run_analysis(jaspFactorNg::principalComponentAnalysis, ds_ma, pca_o1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_pca1$stats$misses_persisted, 1L)
  pca_o2 <- list(variables = vars_x, manualNumberOfComponents = 3L, loadingsDisplayLimit = 0.4, loadingOrder = "variables", componentStructure = TRUE, componentCorrelations = TRUE, pathDiagram = TRUE, screePlot = TRUE)
  r_pca2 <- jaspNg::jasp_run_analysis(jaspFactorNg::principalComponentAnalysis, ds_ma, pca_o2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_pca2$stats$hits, 1L)

  # EFA CAS
  efa_o1 <- list(variables = vars_x, manualNumberOfFactors = 3L, factoringMethod = "minimumResidual", loadingsDisplayLimit = 0.0)
  r_efa1 <- jaspNg::jasp_run_analysis(jaspFactorNg::exploratoryFactorAnalysis, ds_ma, efa_o1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_efa1$stats$misses_persisted, 1L)
  efa_o2 <- list(variables = vars_x, manualNumberOfFactors = 3L, factoringMethod = "minimumResidual", loadingsDisplayLimit = 0.4, fitIndices = TRUE, residualMatrix = TRUE, pathDiagram = TRUE)
  r_efa2 <- jaspNg::jasp_run_analysis(jaspFactorNg::exploratoryFactorAnalysis, ds_ma, efa_o2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_efa2$stats$hits, 1L)

  # CFA CAS
  cfa_o1 <- list(
    factors = list(
      list(name = "Visual", title = "Visual", indicators = c("x1", "x2", "x3")),
      list(name = "Textual", title = "Textual", indicators = c("x4", "x5", "x6"))
    ),
    fitMeasures = FALSE, pathPlot = FALSE
  )
  r_cfa1 <- jaspNg::jasp_run_analysis(jaspFactorNg::confirmatoryFactorAnalysis, ds_ma, cfa_o1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_cfa1$stats$misses_persisted, 1L)
  cfa_o2 <- cfa_o1
  cfa_o2$fitMeasures <- TRUE; cfa_o2$ciLevel <- 0.90; cfa_o2$standardized <- "all"
  cfa_o2$pathPlot <- TRUE; cfa_o2$pathPlotParameter <- TRUE; cfa_o2$misfitPlot <- TRUE
  r_cfa2 <- jaspNg::jasp_run_analysis(jaspFactorNg::confirmatoryFactorAnalysis, ds_ma, cfa_o2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_cfa2$stats$hits, 1L)

  # LCA CAS: increasing K from 2 -> 3 hits k=1 and k=2 from CAS!
  lca_o1 <- list(indicators = c("item1", "item2", "item3", "item4"), numberOfClasses = 2L, setSeed = TRUE, seed = 1L)
  r_lca1 <- jaspNg::jasp_run_analysis(jaspFactorNg::latentClassAnalysis, ds_lca, lca_o1, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_lca1$stats$misses_persisted, 2L)
  lca_o2 <- list(indicators = c("item1", "item2", "item3", "item4"), numberOfClasses = 3L, setSeed = TRUE, seed = 1L, itemResponseProbabilitiesPlot = TRUE)
  r_lca2 <- jaspNg::jasp_run_analysis(jaspFactorNg::latentClassAnalysis, ds_lca, lca_o2, cache = cas, cas_threshold_ms = 0)
  expect_gte(r_lca2$stats$hits, 2L)
})

test_that("Layer 3: D11 _end encoded dataset, QML envelopes, output columns, advanced modes, and all plots", {
  df_ma <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_factor_l3_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  enc_df <- data.frame(
    "Visual (\u03b1)" = df_ma$x1,
    "Spatial / 2"     = df_ma$x2,
    "Cube + Rot"      = df_ma$x3,
    "Word Meaning"    = df_ma$x4,
    "Sentence [Comp]" = df_ma$x5,
    "Para * Test"     = df_ma$x6,
    "Add ~ Speed"     = df_ma$x7,
    "Count (Dots)"    = df_ma$x8,
    "Caps \u2605"     = df_ma$x9,
    "School Arm"      = factor(df_ma$school),
    "Ord Item 1"      = ordered(pmin(5L, pmax(1L, as.integer(round(df_ma$x1))))),
    "Ord Item 2"      = ordered(pmin(5L, pmax(1L, as.integer(round(df_ma$x2))))),
    "Ord Item 3"      = ordered(pmin(5L, pmax(1L, as.integer(round(df_ma$x4))))),
    "Bin Code"        = factor(ifelse(df_ma$sex == 1, "0", "1")),
    check.names       = FALSE,
    stringsAsFactors  = FALSE
  )
  # Exercise jasp_test_run(..., encoded = TRUE) directly with display names & QML envelopes
  r_enc_auto <- jaspNg::jasp_test_run(
    jaspFactorNg::principalComponentAnalysis,
    enc_df,
    list(
      variables = list(types = list("scale", "scale", "scale", "scale"),
                       value = list("Visual (\u03b1)", "Spatial / 2", "Cube + Rot", "Caps \u2605")),
      manualNumberOfComponents = 2L,
      componentStructure = TRUE,
      componentCorrelations = TRUE,
      pathDiagram = TRUE,
      screePlot = TRUE,
      scoreSavedToData = TRUE
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(r_enc_auto$document)
  jaspNg::expect_no_leaked_tokens(r_enc_auto$document)
  expect_equal(length(r_enc_auto$output_column("pc_score_1")), nrow(df_ma))

  enc <- jaspNg::jasp_make_encoded_dataset(enc_df, td)
  d2t <- enc$display_to_token
  v_disp <- c("Visual (\u03b1)", "Spatial / 2", "Cube + Rot", "Word Meaning",
              "Sentence [Comp]", "Para * Test", "Add ~ Speed", "Count (Dots)", "Caps \u2605")
  v_toks <- unname(d2t[v_disp])

  # 1. NoF: polychoric + ordinal encoded items + Scree plot
  ord_toks <- unname(d2t[c("Ord Item 1", "Ord Item 2", "Ord Item 3", "Bin Code")])
  r_nof <- jaspNg::jasp_test_run(
    jaspFactorNg::numberOfFactors,
    enc$dataset,
    list(
      variables = list(types = list("ordinal", "ordinal", "ordinal", "nominal"), value = as.list(ord_toks)),
      correlationMatrix = "polychoricTetrachoric",
      eigenvalueMethod = "factors",
      parallelAnalysisThreshold = "mean",
      parallelAnalysisIterations = 10L,
      setSeed = TRUE, seed = 42L,
      mapTable = TRUE, screePlot = TRUE, screePlotParallelAnalysis = TRUE
    ),
    encoded = FALSE # already encoded tokens!
  )
  jaspNg::expect_valid_document(r_nof$document)
  jaspNg::expect_no_leaked_tokens(r_nof$document)
  expect_true("plots/scree" %in% r_nof$node_ids)

  # 2. PCA: biquartimin + structure + correlations + Mardia + anti-image + residual + scree + path + output columns
  r_pca <- jaspNg::jasp_test_run(
    jaspFactorNg::principalComponentAnalysis,
    enc$dataset,
    list(
      variables = list(types = as.list(rep("scale", 9L)), value = as.list(v_toks)),
      manualNumberOfComponents = 3L,
      rotationMethod = "oblique",
      rotationMethodOblique = "biquartimin",
      componentStructure = TRUE,
      componentCorrelations = TRUE,
      residualMatrix = TRUE,
      kaiserMeyerOlkinTest = TRUE,
      bartlettTest = TRUE,
      mardiaTest = TRUE,
      antiImageCorrelationMatrix = TRUE,
      pathDiagram = TRUE,
      screePlot = TRUE,
      scoreSavedToData = TRUE,
      scoreSavedToDataPrefix = "PC_Out"
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_pca$document)
  jaspNg::expect_no_leaked_tokens(r_pca$document)
  expect_true("plots/path" %in% r_pca$node_ids)
  expect_true("plots/scree" %in% r_pca$node_ids)
  expect_equal(length(r_pca$output_column("pc_score_1")), nrow(df_ma))

  # 3. EFA: minimumRank (Rcsdp) + path diagram + scree + output columns
  r_efa <- jaspNg::jasp_test_run(
    jaspFactorNg::exploratoryFactorAnalysis,
    enc$dataset,
    list(
      variables = list(types = as.list(rep("scale", 9L)), value = as.list(v_toks)),
      manualNumberOfFactors = 3L,
      factoringMethod = "minimumRank",
      rotationMethod = "orthogonal",
      rotationMethodOrthogonal = "varimax",
      fitIndices = TRUE,
      residualMatrix = TRUE,
      pathDiagram = TRUE,
      screePlot = TRUE,
      screePlotParallelAnalysis = FALSE,
      scoreSavedToData = TRUE,
      scoreSavedToDataPrefix = "FA_MR"
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_efa$document)
  jaspNg::expect_no_leaked_tokens(r_efa$document)
  expect_true("plots/path" %in% r_efa$node_ids)
  expect_equal(length(r_efa$output_column("fa_score_1")), nrow(df_ma))

  # 4a. CFA: Second-order factor + residual covariances + meanStructure + AVE/HTMT/Reliability + syntax + both plots + scores
  r_cfa_so <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    enc$dataset,
    list(
      factors = list(
        list(name = "Factor1", title = "Visual",  indicators = as.list(v_toks[1:3])),
        list(name = "Factor2", title = "Textual", indicators = as.list(v_toks[4:6])),
        list(name = "Factor3", title = "Speed",   indicators = as.list(v_toks[7:9]))
      ),
      secondOrder = list(types = list("unknown"), value = list("Visual", "Textual", "Speed")),
      residualsCovarying = list(list(v_toks[1L], v_toks[2L])),
      meanStructure = TRUE,
      fitMeasures = TRUE,
      kaiserMeyerOlkinTest = TRUE,
      bartlettTest = TRUE,
      rSquared = TRUE,
      averageVarianceExtracted = TRUE,
      heterotraitMonotraitRatio = TRUE,
      reliability = TRUE,
      impliedCovarianceMatrix = TRUE,
      residualCovarianceMatrix = TRUE,
      modificationIndices = TRUE,
      lavaanSyntax = TRUE,
      pathPlot = TRUE,
      pathPlotParameter = TRUE,
      pathPlotStandardized = TRUE,
      pathPlotMean = TRUE,
      pathPlotVariance = TRUE,
      pathPlotRotated = FALSE,
      misfitPlot = TRUE,
      factorScoreSavedToData = TRUE,
      factorScoreSavedToDataPrefix = "FS_SO"
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_cfa_so$document)
  jaspNg::expect_no_leaked_tokens(r_cfa_so$document)
  expect_true("plots/path" %in% r_cfa_so$node_ids)
  expect_true("plots/misfit" %in% r_cfa_so$node_ids)
  expect_true("syntax" %in% r_cfa_so$node_ids)
  expect_equal(length(r_cfa_so$output_column("cfa_fs_1")), nrow(df_ma))

  # 4b. CFA: Multigroup invariance + rotated path plot + bootstrap
  r_cfa_mg <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    enc$dataset,
    list(
      factors = list(
        list(name = "Factor1", title = "Visual",  indicators = as.list(v_toks[1:3])),
        list(name = "Factor2", title = "Textual", indicators = as.list(v_toks[4:6]))
      ),
      group = list(types = "nominal", value = d2t[["School Arm"]]),
      invarianceTesting = "metric",
      averageVarianceExtracted = TRUE,
      heterotraitMonotraitRatio = TRUE,
      reliability = TRUE,
      pathPlot = TRUE,
      pathPlotParameter = TRUE,
      pathPlotRotated = TRUE,
      misfitPlot = TRUE,
      modificationIndices = TRUE
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_cfa_mg$document)
  jaspNg::expect_no_leaked_tokens(r_cfa_mg$document)
  expect_true("plots/path_g1" %in% r_cfa_mg$node_ids)
  expect_true("plots/misfit_g1" %in% r_cfa_mg$node_ids)

  r_cfa_boot <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    enc$dataset,
    list(
      factors = list(
        list(name = "Factor1", title = "Visual",  indicators = as.list(v_toks[1:3])),
        list(name = "Factor2", title = "Textual", indicators = as.list(v_toks[4:6]))
      ),
      seType = "bootstrap",
      bootstrapSamples = 15L,
      setSeed = TRUE, seed = 7L,
      standardized = "all"
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_cfa_boot$document)
  jaspNg::expect_no_leaked_tokens(r_cfa_boot$document)

  # 5. LCA: encoded indicators + numeric-level factor + profile plot (rotated + legend) + saved columns
  r_lca <- jaspNg::jasp_test_run(
    jaspFactorNg::latentClassAnalysis,
    enc$dataset,
    list(
      indicators = list(types = list("ordinal", "ordinal", "ordinal", "nominal"), value = as.list(ord_toks)),
      numberOfClasses = 2L,
      numberOfRandomStarts = 2L,
      setSeed = TRUE, seed = 1L,
      itemResponseProbabilities = TRUE,
      itemResponseProbabilitiesPlot = TRUE,
      itemResponseProbabilitiesPlotLabelRotation = TRUE,
      itemResponseProbabilitiesPlotLegend = TRUE,
      numberOfClassesSavedToData = 2L,
      classProbabilitySavedToData = TRUE,
      classProbabilitySavedToDataPrefix = "LcaProb",
      classificationSavedToData = TRUE,
      classificationSavedToDataColumn = "LcaClass"
    ),
    encoded = FALSE
  )
  jaspNg::expect_valid_document(r_lca$document)
  jaspNg::expect_no_leaked_tokens(r_lca$document)
  expect_true("plots/item_probs_1" %in% r_lca$node_ids)
  expect_true("plots/item_probs_2" %in% r_lca$node_ids)
  expect_equal(length(r_lca$output_column("lca_prob_1")), nrow(df_ma))
  expect_equal(length(r_lca$output_column("lca_class")), nrow(df_ma))
})

test_that("Layer 5: Wave 2C remediation regressions (CFA FIML mean_eff, metric multigroup, KMO order, adaptive misfit, LCA modalProportion)", {
  td <- tempfile("jasp_fac_w2c_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. CFA FIML with missing data must enable meanstructure (df = 8 for 6 indicators, 2 factors)
  set.seed(101)
  n <- 120
  f1 <- stats::rnorm(n); f2 <- 0.4 * f1 + stats::rnorm(n, sd = 0.9)
  df_fiml <- data.frame(
    x1 = 0.8 * f1 + stats::rnorm(n, sd = 0.6),
    x2 = 0.7 * f1 + stats::rnorm(n, sd = 0.6),
    x3 = 0.9 * f1 + stats::rnorm(n, sd = 0.5),
    x4 = 0.8 * f2 + stats::rnorm(n, sd = 0.6),
    x5 = 0.7 * f2 + stats::rnorm(n, sd = 0.6),
    x6 = 0.85 * f2 + stats::rnorm(n, sd = 0.5),
    grp = factor(rep(c("North", "South"), each = n / 2))
  )
  df_fiml_na <- df_fiml
  df_fiml_na$x1[1:6] <- NA; df_fiml_na$x4[7:12] <- NA
  ds_fiml <- jaspNg::jasp_dataset_from_df(df_fiml_na, file.path(td, "fiml.arrow"))
  r_fiml <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    ds_fiml,
    list(
      factors = list(
        list(name = "Factor1", title = "F1", indicators = list("x1", "x2", "x3")),
        list(name = "Factor2", title = "F2", indicators = list("x4", "x5", "x6"))
      ),
      meanStructure = FALSE,
      naAction = "fiml",
      standardized = "noExogenousCovariates",
      kaiserMeyerOlkinTest = TRUE,
      misfitPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_fiml$document)
  expect_equal(r_fiml$table("fit/chisq")$rows[[2L]]$df, 8L)
  expect_true("estimates/intercepts" %in% r_fiml$node_ids)
  expect_identical(r_fiml$table("estimates/loadings")$columns[[3L]]$label, "Std. estimate")
  # KMO "Overall" is LAST
  kmo_rows <- r_fiml$table("assumptions/kmo")$rows
  expect_identical(kmo_rows[[length(kmo_rows)]]$indicator, "Overall")
  # Misfit heatmap adaptive domain (< 1.0 when residuals are small)
  hm_node <- r_fiml$node("plots/misfit")
  hm_dom <- hm_node$spec$layer[[1L]]$encoding$color$scale$domain
  expect_true(is.null(hm_dom) || hm_dom[[2L]] < 1.0)
  hm_vals <- hm_node$spec$layer[[1L]]$data$values$plot_val
  expect_true(max(hm_vals, na.rm = TRUE) < 1.0)

  # 2. Metric multigroup CFA with meanStructure=FALSE must NOT force intercepts
  ds_mg <- jaspNg::jasp_dataset_from_df(df_fiml, file.path(td, "mg.arrow"))
  r_mg <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    ds_mg,
    list(
      factors = list(
        list(name = "Factor1", title = "F1", indicators = list("x1", "x2", "x3")),
        list(name = "Factor2", title = "F2", indicators = list("x4", "x5", "x6"))
      ),
      group = "grp",
      invarianceTesting = "metric",
      meanStructure = FALSE,
      fitMeasures = TRUE,
      standardized = "latentVariables"
    )
  )
  jaspNg::expect_valid_document(r_mg$document)
  expect_false("estimates/intercepts" %in% r_mg$node_ids)
  ic_mg <- stats::setNames(r_mg$table("fit/ic")$rows, vapply(r_mg$table("fit/ic")$rows, function(r) r$index, character(1L)))
  expect_equal(ic_mg[["Number of free parameters"]]$value, 22)

  # 3. LCA modalProportion under naAction='include' must sum to 1.0 (never > 1.0) and K=1 facet sort is array
  set.seed(7)
  df_lca <- data.frame(
    a = factor(sample(c("Lo", "Hi"), 60, TRUE)),
    b = factor(sample(c("No", "Yes"), 60, TRUE)),
    c = factor(sample(c("A", "B", "C"), 60, TRUE))
  )
  df_lca$a[1:5] <- NA
  ds_lca <- jaspNg::jasp_dataset_from_df(df_lca, file.path(td, "lca.arrow"))
  r_lca <- jaspNg::jasp_test_run(
    jaspFactorNg::latentClassAnalysis,
    ds_lca,
    list(
      indicators = c("a", "b", "c"),
      numberOfClasses = 2L,
      naAction = "include",
      numberOfRandomStarts = 2L,
      setSeed = TRUE, seed = 1L,
      itemResponseProbabilitiesPlot = TRUE
    )
  )
  jaspNg::expect_valid_document(r_lca$document)
  mp1 <- r_lca$table("model_1/prevalences")$rows[[1L]]$modal_proportion
  expect_equal(mp1, 1.0, tolerance = 1e-12)
  mp2 <- sum(vapply(r_lca$table("model_2/prevalences")$rows, function(r) r$modal_proportion, numeric(1L)))
  expect_equal(mp2, 1.0, tolerance = 1e-12)
  # K=1 facet.row.sort must serialize as JSON array ["Class 1"]
  p1_json <- jsonlite::toJSON(r_lca$node("plots/item_probs_1")$spec, auto_unbox = TRUE)
  expect_true(grepl('"sort":\\["Class 1"\\]', p1_json))
})

test_that("Consolidation: CFA opt_ci percent normalization, opt_list(item_schema) data.frame & QML type overrides", {
  df_ma <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)

  # 1. CFA factors as jsonlite data.frame + opt_ci("90%") matches list + 0.90
  fac_df <- data.frame(
    name       = c("Visual", "Textual"),
    title      = c("Visual", "Textual"),
    indicators = I(list(c("x1", "x2", "x3"), c("x4", "x5", "x6"))),
    stringsAsFactors = FALSE
  )
  r_list <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis, df_ma,
    list(
      factors = list(
        list(name = "Visual", title = "Visual", indicators = c("x1", "x2", "x3")),
        list(name = "Textual", title = "Textual", indicators = c("x4", "x5", "x6"))
      ),
      ciLevel = 0.90
    )
  )
  r_df <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis, df_ma,
    list(factors = fac_df, ciLevel = "90%")
  )
  jaspNg::expect_valid_document(r_df$document)
  expect_equal(r_df$table("estimates/loadings")$rows[[2L]]$ci_lower,
               r_list$table("estimates/loadings")$rows[[2L]]$ci_lower, tolerance = 1e-12)
  expect_equal(r_df$table("estimates/loadings")$rows[[2L]]$ci_upper,
               r_list$table("estimates/loadings")$rows[[2L]]$ci_upper, tolerance = 1e-12)

  # 2. CFA QML indicator type override ("ordinal") captured via opt_list(item_schema) + jasp_qml_type_map
  df_ord <- data.frame(
    i1 = as.integer(pmin(4L, pmax(1L, round(df_ma$x1)))),
    i2 = as.integer(pmin(4L, pmax(1L, round(df_ma$x2)))),
    i3 = as.integer(pmin(4L, pmax(1L, round(df_ma$x3))))
  )
  r_ord <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis, df_ord,
    list(
      factors = list(
        list(
          name = "F1", title = "OrdinalFactor",
          indicators = list(value = list("i1", "i2", "i3"), types = list("ordinal", "ordinal", "ordinal"))
        )
      )
    )
  )
  jaspNg::expect_valid_document(r_ord$document)
  expect_true("estimates/thresholds" %in% r_ord$node_ids)
})

test_that("Regression: polychoric/tetrachoric mixedCor routes by observed cardinality, not nominal-vs-ordinal label", {
  set.seed(2026)
  n <- 108L
  og <- stats::rnorm(n)
  oa <- 0.5 * og + sqrt(0.75) * stats::rnorm(n)
  ob <- 0.5 * og + sqrt(0.75) * stats::rnorm(n)
  to_ord4 <- function(lat, loading) {
    z <- loading * lat + sqrt(1 - loading^2) * stats::rnorm(n)
    qs <- stats::quantile(z, c(0.25, 0.5, 0.75))
    factor(as.character(findInterval(z, qs) + 1L), levels = c("1", "2", "3", "4"))
  }

  # Unordered 4-level factors (inferred as "nominal" when no QML ordinal type envelope is sent)
  df_nom4 <- data.frame(
    ord1 = to_ord4(oa, 0.85), ord2 = to_ord4(oa, 0.82), ord3 = to_ord4(oa, 0.78),
    ord4 = to_ord4(ob, 0.84), ord5 = to_ord4(ob, 0.80), ord6 = to_ord4(ob, 0.77),
    stringsAsFactors = FALSE
  )
  df_ord4 <- as.data.frame(lapply(df_nom4, ordered), stringsAsFactors = FALSE)

  nof_opts <- list(
    variables = paste0("ord", 1:6),
    correlationMatrix = "polychoricTetrachoric",
    eigenvalueMethod = "principalComponents",
    eigenvalueThreshold = 1.0,
    parallelAnalysisThreshold = "percentile95",
    parallelAnalysisIterations = 20L,
    setSeed = TRUE, seed = 103L,
    naAction = "pairwise",
    parallelAnalysisTable = TRUE,
    mapTable = TRUE,
    screePlot = TRUE,
    screePlotParallelAnalysis = TRUE
  )

  r_nom <- jaspNg::jasp_test_run(jaspFactorNg::numberOfFactors, df_nom4, nof_opts)
  r_ord <- jaspNg::jasp_test_run(jaspFactorNg::numberOfFactors, df_ord4, nof_opts)
  jaspNg::expect_valid_document(r_nom$document)
  jaspNg::expect_valid_document(r_ord$document)

  # Unordered 4-level factors must match explicit ordered factors identically
  sum_nom <- r_nom$table("summary")$rows
  expect_equal(sum_nom[[1L]]$n, 2L)
  expect_equal(sum_nom[[2L]]$n, 2L)
  expect_equal(sum_nom[[3L]]$n, 2L)

  pa_nom <- r_nom$table("parallel")$rows
  pa_ord <- r_ord$table("parallel")$rows
  for (i in seq_along(pa_nom)) {
    expect_equal(pa_nom[[i]]$val1, pa_ord[[i]]$val1, tolerance = 1e-12)
    expect_equal(pa_nom[[i]]$val2, pa_ord[[i]]$val2, tolerance = 1e-12)
  }
  map_nom <- r_nom$table("map")$rows
  map_ord <- r_ord$table("map")$rows
  for (i in seq_along(map_nom)) {
    expect_equal(map_nom[[i]]$val, map_ord[[i]]$val, tolerance = 1e-12)
  }

  # Mixed scale + 4-level nominal + 2-level ordinal (including gapped integer codes) in PCA
  df_mix <- data.frame(
    bin_gap = ordered(ifelse(oa > 0, "5", "1"), levels = c("1", "5")),
    cont1   = oa + 0.3 * stats::rnorm(n),
    nom4    = df_nom4$ord1,
    bin2    = factor(ifelse(ob > 0, "Yes", "No"), levels = c("No", "Yes")),
    stringsAsFactors = FALSE
  )
  r_pca_mix <- jaspNg::jasp_test_run(
    jaspFactorNg::principalComponentAnalysis, df_mix,
    list(
      variables = c("bin_gap", "cont1", "nom4", "bin2"),
      baseDecompositionOn = "polychoricTetrachoricCorrelationMatrix",
      manualNumberOfComponents = 2L
    )
  )
  jaspNg::expect_valid_document(r_pca_mix$document)
  expect_equal(length(r_pca_mix$table("loadings")$rows), 4L)
})

test_that("Wave 6 P0: CFA unstandardized path diagram clears variance labels and avoids node label overlap", {
  df_ma <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)
  r_cfa <- jaspNg::jasp_test_run(
    jaspFactorNg::confirmatoryFactorAnalysis,
    df_ma,
    list(
      factors = list(
        list(name = "Factor1", title = "Visual",  indicators = list("x1", "x2", "x3")),
        list(name = "Factor2", title = "Textual", indicators = list("x4", "x5", "x6")),
        list(name = "Factor3", title = "Speed",   indicators = list("x7", "x8", "x9"))
      ),
      pathPlot = TRUE,
      pathPlotParameter = TRUE,
      pathPlotVariance = TRUE,
      pathPlotRotated = FALSE,
      pathPlotStandardized = FALSE
    )
  )
  jaspNg::expect_valid_document(r_cfa$document)
  jaspNg::expect_no_leaked_tokens(r_cfa$document)

  fcov_rows <- r_cfa$table("estimates/factor_covariances")$rows
  expected_covs <- stats::setNames(
    vapply(fcov_rows, function(r) as.numeric(r$est), numeric(1L)),
    vapply(fcov_rows, function(r) paste(r$lhs, "\u2194", r$rhs), character(1L))
  )

  spec <- r_cfa$plot("plots/path")$spec
  arc_vals <- numeric(0)
  arc_apex_ys <- numeric(0)
  lvar_tys <- numeric(0)
  has_sem_circle <- FALSE
  has_sem_rect <- FALSE
  has_offset_arc_txt <- FALSE

  for (ly in spec$layer) {
    mt <- if (is.list(ly$mark)) ly$mark$type else ly$mark
    vals <- ly$data$values
    if (identical(mt, "line") && is.data.frame(vals) && "pair" %in% names(vals)) {
      sub <- vals[vals$step == 1L, , drop = FALSE]
      for (i in seq_len(nrow(sub))) {
        arc_vals[as.character(sub$pair[i])] <- as.numeric(sub$cor[i])
      }
    }
    if (identical(mt, "text") && is.list(ly$mark) && identical(as.numeric(ly$mark$dy), -4)) {
      has_offset_arc_txt <- identical(ly$mark$baseline, "bottom")
      arc_apex_ys <- as.numeric(vals$y)
    }
    if (identical(mt, "text") && is.list(ly$mark) && identical(ly$mark$baseline, "bottom") && is.null(ly$mark$dy)) {
      lvar_tys <- as.numeric(vals$ty)
    }
    if (identical(mt, "point") && is.list(ly$mark) && identical(ly$mark$shape, "circle") && identical(as.numeric(ly$mark$size), 1800)) {
      has_sem_circle <- TRUE
    }
    if (identical(mt, "rect")) {
      has_sem_rect <- TRUE
    }
  }

  expect_true(has_sem_circle)
  expect_true(has_sem_rect)
  expect_true(has_offset_arc_txt)
  expect_equal(length(arc_vals), 3L)
  for (nm in names(expected_covs)) {
    expect_equal(unname(arc_vals[[nm]]), unname(expected_covs[[nm]]), tolerance = 1e-6)
  }
  expect_gt(max(arc_apex_ys) - max(lvar_tys), 1.0)
})

test_that("Wave 7 P1: EFA path loading/arc label offsets and LCA centered bars with Response Category legend", {
  df_ma <- utils::read.csv(testthat::test_path("fixtures/mental_ability.csv"), stringsAsFactors = FALSE)
  r_efa <- jaspNg::jasp_test_run(
    jaspFactorNg::exploratoryFactorAnalysis,
    df_ma,
    list(
      variables = paste0("x", 1:9),
      manualNumberOfFactors = 3L,
      factoringMethod = "minimumResidual",
      rotationMethod = "oblique",
      rotationMethodOblique = "promax",
      loadingsDisplayLimit = 0.3,
      pathDiagram = TRUE
    )
  )
  jaspNg::expect_valid_document(r_efa$document)
  jaspNg::expect_no_leaked_tokens(r_efa$document, check_ids = TRUE)
  sp_efa <- r_efa$plot("plots/path")$spec

  load_txt <- Filter(function(ly) {
    is.list(ly$mark) && identical(ly$mark$type, "text") && identical(ly$encoding$x$field, "lx")
  }, sp_efa$layer)
  expect_equal(length(load_txt), 1L)
  e_vals <- load_txt[[1L]]$data$values
  expect_true(all(as.numeric(e_vals$ly) > as.numeric(e_vals$ym) + 0.05))

  arc_txt <- Filter(function(ly) {
    is.list(ly$mark) && identical(ly$mark$type, "text") && identical(as.numeric(ly$mark$dx), -5)
  }, sp_efa$layer)
  expect_equal(length(arc_txt), 1L)
  x_dom <- as.numeric(arc_txt[[1L]]$encoding$x$scale$domain)
  expect_gte(min(as.numeric(arc_txt[[1L]]$data$values$x)) - x_dom[1L], 1.2)

  set.seed(501)
  n <- 120L
  cls <- sample(0:1, n, replace = TRUE)
  df_lca <- data.frame(
    item1 = factor(ifelse((cls == 1L) == (stats::runif(n) < 0.8), "Yes", "No"), levels = c("No", "Yes")),
    item2 = factor(ifelse((cls == 0L) == (stats::runif(n) < 0.8), "Yes", "No"), levels = c("No", "Yes")),
    item3 = factor(ifelse(cls == 0L, sample(c("Low", "Moderate", "Severe"), n, TRUE, c(0.7, 0.2, 0.1)),
                          sample(c("Low", "Moderate", "Severe"), n, TRUE, c(0.1, 0.2, 0.7))),
                   levels = c("Low", "Moderate", "Severe")),
    item4 = factor(ifelse(cls == 0L, sample(c("Mild", "Moderate", "Severe"), n, TRUE, c(0.1, 0.2, 0.7)),
                          sample(c("Mild", "Moderate", "Severe"), n, TRUE, c(0.7, 0.2, 0.1))),
                   levels = c("Mild", "Moderate", "Severe"))
  )
  r_lca <- jaspNg::jasp_test_run(
    jaspFactorNg::latentClassAnalysis,
    df_lca,
    list(
      indicators = c("item1", "item2", "item3", "item4"),
      numberOfClasses = 2L,
      numberOfRandomStarts = 2L,
      setSeed = TRUE, seed = 501L,
      itemResponseProbabilitiesPlot = TRUE,
      itemResponseProbabilitiesPlotLegend = FALSE
    )
  )
  jaspNg::expect_valid_document(r_lca$document)
  jaspNg::expect_no_leaked_tokens(r_lca$document, check_ids = TRUE)
  sp_lca <- r_lca$plot("plots/item_probs_2")$spec
  enc <- sp_lca$spec$encoding
  expect_null(enc$xOffset)
  expect_identical(enc$x$field, "bar_lo")
  expect_identical(enc$x2$field, "bar_hi")
  expect_identical(enc$y2$field, "y0")
  expect_false(is.null(enc$color$legend))
  expect_true(isTRUE(sp_lca$spec$mark$clip))
  expect_gte(as.numeric(sp_lca$spacing), 18)
  expect_identical(
    unlist(enc$color$sort),
    c("No", "Yes", "Low", "Mild", "Moderate", "Severe")
  )

  vals <- sp_lca$data$values
  for (i in seq_len(4L)) {
    ind <- paste0("item", i)
    sub <- vals[vals$indicator == ind & vals$class == "Class 1", , drop = FALSE]
    expect_gt(nrow(sub), 0L)
    center <- 0.5 * (min(as.numeric(sub$bar_lo)) + max(as.numeric(sub$bar_hi)))
    expect_equal(center, i - 1.0, tolerance = 1e-9)
  }
})
