# Principal Component Analysis (`jaspFactorNg`) — R NG SDK.
# Wired 1:1 to upstream `principalComponentAnalysis.qml` + `PcaEfa*Options.qml` with Classic numerical parity.

principalComponentAnalysisOptions <- .pca_efa_options(
  manual_number_of_components = jaspNg::opt_int(default = 1L, min = 1L),
  component_count_method      = jaspNg::opt_enum(c("manual", "parallelAnalysis", "eigenAbove"), default = "manual"),
  component_structure         = jaspNg::opt_bool(default = FALSE),
  component_correlations      = jaspNg::opt_bool(default = FALSE),
  score_prefix_default        = "PC"
)

#' Principal Component Analysis (`jaspFactorNg`).
#' @export
principalComponentAnalysis <- jaspNg::jasp_analysis(
  "principalComponentAnalysis",
  options = principalComponentAnalysisOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_pca_efa(data, opts, mode = "pca")
}
