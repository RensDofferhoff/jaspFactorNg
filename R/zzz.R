#' Module descriptor for `jaspFactorNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name = "jaspFactorNg",
  version = "0.1.0",
  analyses = list(
    numberOfFactors            = numberOfFactors,
    principalComponentAnalysis = principalComponentAnalysis,
    exploratoryFactorAnalysis  = exploratoryFactorAnalysis,
    confirmatoryFactorAnalysis = confirmatoryFactorAnalysis,
    latentClassAnalysis        = latentClassAnalysis
  )
)
