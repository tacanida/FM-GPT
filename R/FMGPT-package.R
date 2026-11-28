#' FMGPT: Bayesian fine mapping for phenome-wide TWAS
#'
#' The main function is [fmgpt()], which fits the FM-GPT model to one genomic
#' region, either with pre-computed GReX (`X_hat`) or jointly estimating the
#' cis-SNP weights from an eQTL reference panel. See `vignette("fmgpt")` for a
#' walk-through and `docs/derivations.md` in the source repository for the full
#' conditionals of the Gibbs sampler.
#'
#' @keywords internal
#' @useDynLib FMGPT, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
