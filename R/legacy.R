#' Deprecated interface to FM-GPT (version 0.1)
#'
#' `FMGPT()` is kept so that code written for version 0.1 (and the published
#' tutorial) still runs. It calls [fmgpt()] in plug-in mode. The group-level
#' indicator (`group`) and the eQTL-informed prior on \eqn{\pi_1} (`A`) were not
#' part of the published model and have been removed; these arguments are
#' ignored. `Sigma.fit` is ignored as well: the factor residual covariance is
#' always fixed at the identity (see [fmgpt()]), so fits that used the 0.1
#' default `Sigma.fit = TRUE` can differ.
#'
#' @param X GReX matrix (now `X_hat`).
#' @param Y Phenotype matrix.
#' @param A,group Ignored.
#' @param response_types Phenotype types.
#' @param epsilon Factor-dropping threshold, passed to [fmgpt()]. It is applied
#'   with the current default rule (standardized loadings, `min_loadings = 2`),
#'   so it must lie in (0, 1) and results can differ from version 0.1.
#' @param B Total number of iterations (now `n_iter`).
#' @param burnin,thin Burn-in and thinning.
#' @param k_fix Fixed number of factors (now `m_fixed`).
#' @param s2.fit Ignored; \eqn{s^2} is always estimated.
#' @param Sigma.fit Ignored; the factor residual covariance is fixed at the identity.
#' @param scale.eta Ignored; factor scores are no longer re-centred, phenotype
#'   intercepts are estimated instead.
#' @return An `fmgpt` object.
#' @rdname FMGPT-deprecated
#' @keywords internal
#' @export
FMGPT <- function(X, Y, A = NULL, group = NULL, response_types, epsilon, B, burnin,
                  thin = 1, k_fix = NULL, s2.fit = TRUE, Sigma.fit = TRUE,
                  scale.eta = FALSE) {
  .Deprecated("fmgpt", package = "FMGPT")
  if (!is.null(A) && any(A != 0)) warning("`A` is ignored (eQTL-informed prior removed).", call. = FALSE)
  if (!is.null(group) && length(unique(group)) != length(group)) {
    warning("`group` is ignored (group-level indicator removed).", call. = FALSE)
  }
  if (!missing(Sigma.fit)) {
    warning("`Sigma.fit` is ignored; the factor residual covariance is fixed at the identity.",
            call. = FALSE)
  }
  if (!isTRUE(s2.fit)) warning("`s2.fit = FALSE` is no longer supported; s2 is estimated.", call. = FALSE)
  fmgpt(Y = Y, response_types = response_types, X_hat = X, epsilon = epsilon,
        n_iter = B, burnin = burnin, thin = thin, m_fixed = k_fix)
}

#' @rdname FMGPT-deprecated
#' @param samps An `fmgpt` object.
#' @param kstar Ignored.
#' @export
twas_pip <- function(samps, kstar = NULL) {
  .Deprecated("pip", package = "FMGPT")
  pip(samps)
}
