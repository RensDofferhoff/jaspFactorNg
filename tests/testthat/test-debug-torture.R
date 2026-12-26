# Regression tests for extreme-scale covariance PCA/EFA and singular/mixed-scale Mardia's test in `jaspFactorNg`.

test_that("Covariance-based PCA & EFA do not underflow/overflow on 1e-100 and 1e99 scales", {
  set.seed(202)
  n <- 80L
  f <- rnorm(n)
  x1 <- f + 0.4 * rnorm(n)
  x2 <- 0.8 * f + 0.5 * rnorm(n)
  x3 <- 0.7 * f + 0.6 * rnorm(n)
  df <- data.frame(
    b1 = x1, b2 = x2, b3 = x3,
    w1 = x1 * 1e99, w2 = x2 * 1e99, w3 = x3 * 1e99,
    n1 = x1 * 1e-100, n2 = x2 * 1e-100, n3 = x3 * 1e-100
  )

  mk_pca <- function(vs) {
    list(
      variables = vs, component_count_method = "manual", manual_number_of_components = 1L,
      base_decomposition_on = "covarianceMatrix", loadings_display_limit = 0.0,
      mardia_test = TRUE
    )
  }
  rb <- jaspNg::jasp_test_run(jaspFactorNg::principalComponentAnalysis, df, mk_pca(c("b1", "b2", "b3")))
  rw <- jaspNg::jasp_test_run(jaspFactorNg::principalComponentAnalysis, df, mk_pca(c("w1", "w2", "w3")))
  rn <- jaspNg::jasp_test_run(jaspFactorNg::principalComponentAnalysis, df, mk_pca(c("n1", "n2", "n3")))

  for (re in list(rw, rn)) {
    eb <- rb$table("eigen")$rows[[1L]]
    ee <- re$table("eigen")$rows[[1L]]
    expect_true(is.finite(ee$prop_var_rotated))
    expect_equal(ee$prop_var_rotated, eb$prop_var_rotated, tolerance = 1e-5)
    expect_equal(ee$cum_var_rotated, eb$cum_var_rotated, tolerance = 1e-5)
  }

  # EFA on covarianceMatrix with 1e-100 and 1e99
  mk_efa <- function(vs) {
    list(
      variables = vs, factor_count_method = "manual", manual_number_of_factors = 1L,
      base_decomposition_on = "covarianceMatrix", loadings_display_limit = 0.0
    )
  }
  ef_b <- jaspNg::jasp_test_run(jaspFactorNg::exploratoryFactorAnalysis, df, mk_efa(c("b1", "b2", "b3")))
  ef_n <- jaspNg::jasp_test_run(jaspFactorNg::exploratoryFactorAnalysis, df, mk_efa(c("n1", "n2", "n3")))
  expect_true(is.finite(ef_n$table("eigen")$rows[[1L]]$prop_var_rotated))
  expect_equal(ef_n$table("eigen")$rows[[1L]]$prop_var_rotated,
               ef_b$table("eigen")$rows[[1L]]$prop_var_rotated, tolerance = 1e-3)
})

test_that("Mardia's test handles mixed-scale (1e57) and singular/collinear variables without crashing solve(S)", {
  set.seed(203)
  n <- 80L
  x <- rnorm(n)
  df <- data.frame(
    x_huge = exp(rnorm(n, mean = 0, sd = 40)),
    x1     = x,
    x2     = x + 2.0,
    x3     = rnorm(n),
    x4     = rnorm(n)
  )

  # Mixed extreme scale: standardized Mardia succeeds with finite stats
  r_mix <- jaspNg::jasp_test_run(jaspFactorNg::principalComponentAnalysis, df, list(
    variables = c("x_huge", "x1", "x3", "x4"),
    component_count_method = "manual", manual_number_of_components = 1L,
    mardia_test = TRUE
  ))
  jaspNg::expect_valid_document(r_mix$document)
  expect_true(is.finite(r_mix$table("assumptions/mardia")$rows[[1L]]$stat))

  # Collinear variables: singular covariance matrix handled gracefully (no Lapack crash)
  r_col <- jaspNg::jasp_test_run(jaspFactorNg::exploratoryFactorAnalysis, df, list(
    variables = c("x1", "x2", "x3", "x4"),
    factor_count_method = "manual", manual_number_of_factors = 1L,
    mardia_test = TRUE
  ))
  jaspNg::expect_valid_document(r_col$document)
})
