# Exploratory Factor Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `exploratoryFactorAnalysis.qml` + `PcaEfa*Options.qml` with Classic numerical parity.

exploratoryFactorAnalysisOptions <- .pca_efa_options(
  manual_number_of_factors = jaspNg::opt_int(default = 1L, min = 1L),
  factor_count_method      = jaspNg::opt_enum(c("manual", "parallelAnalysis", "eigenAbove"), default = "manual"),
  factor_structure         = jaspNg::opt_bool(default = FALSE),
  factor_correlations      = jaspNg::opt_bool(default = FALSE),
  score_prefix_default     = "FA"
)

#' Exploratory Factor Analysis (`jaspFactorNg`).
#' @export
exploratoryFactorAnalysis <- jaspNg::jasp_analysis(
  "exploratoryFactorAnalysis",
  options = exploratoryFactorAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_pca_efa(data, opts, mode = "efa")
}
