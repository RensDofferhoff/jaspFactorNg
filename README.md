# jaspFactorNg

NEO JASP Factor Module (R NG SDK) — built on the NEO JASP R Next-Generation SDK ([`RensDofferhoff/jaspNg`](https://github.com/RensDofferhoff/jaspNg) + [`RensDofferhoff/jaspGraphsNg`](https://github.com/RensDofferhoff/jaspGraphsNg)).

Complete R Next-Generation port of jaspFactor (Number of Factors/Components, Principal Component Analysis, Exploratory Factor Analysis, Confirmatory Factor Analysis, and Latent Class Analysis) with automatic content-addressed step caching, statistical parity via psych/GPArotation/lavaan/semTools/poLCA/Rcsdp, and Vega-Lite v6 plots via jaspGraphsNg.

## Analyses Included
- `numberOfFactors`
- `principalComponentAnalysis`
- `exploratoryFactorAnalysis`
- `confirmatoryFactorAnalysis`
- `latentClassAnalysis`

## Installation & Testing

```r
remotes::install_github("RensDofferhoff/jaspNg")
remotes::install_github("RensDofferhoff/jaspGraphsNg")
remotes::install_github("RensDofferhoff/jaspFactorNg")

# Run full test suite (includes strict QML check & Classic parity oracle)
testthat::test_local(".")
```
