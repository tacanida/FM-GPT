#' Predictions from an FM-GPT fit
#'
#' Predicts the latent factors, the linear predictors or the expected
#' phenotypes of new individuals from their GReX (plug-in mode) or genotypes
#' (joint mode), and covariates, averaging over the posterior draws.
#'
#' For draw \eqn{s} and an individual with standardized GReX \eqn{x} and
#' covariates \eqn{c} (both standardized with the training means and standard
#' deviations stored in `fit$scaling`):
#' * `type = "factor"`: \eqn{E[F \mid x] = B^\top x + \alpha^\top c}, for the
#'   factors aligned across draws by [align_factors()] (raw factors are not
#'   comparable between draws);
#' * `type = "link"`: the linear predictor at the expected factors,
#'   \eqn{\mu + \Lambda E[F \mid x]} (plus trait-level covariate effects);
#' * `type = "response"`: the expected phenotype, averaging also over the
#'   factor residual \eqn{\epsilon \sim N(0, I)} (and the count
#'   overdispersion term): in original units for continuous traits, the
#'   probability for binary traits (by Gauss-Hermite quadrature), and the
#'   expected count \eqn{r_k \exp(\theta_k + \|\lambda_k\|^2/2)} for counts.
#'
#' In joint mode the GReX of draw \eqn{s} are \eqn{Z\Gamma^{(s)}}, with the
#' columns of `newdata_Z` in the order of the training `Z_gwas` and
#' standardized like it. With `newdata_* = NULL`, the training data are used
#' when the fit was made with `keep_data = TRUE`.
#'
#' @param object An `fmgpt` object.
#' @param newdata_X_hat Plug-in mode: matrix of GReX of new individuals, one
#'   column per gene (matched by column name when there are names).
#' @param newdata_Z Joint mode: genotype matrix of new individuals with the
#'   columns of the training `Z_gwas`.
#' @param covariates Covariates of the new individuals, for fits with
#'   covariates. If `NULL`, the covariates are set to their training means.
#' @param type `"link"`, `"response"` or `"factor"`, see Details.
#' @param probs Quantiles of the credible intervals.
#' @param ndraws Maximum number of posterior draws to use (evenly spaced);
#'   `Inf` uses all.
#' @param ... Passed to [align_factors()] when `type = "factor"`.
#' @return A list with `mean`, `lower` and `upper`, each a matrix with one row
#'   per individual and one column per phenotype (or aligned factor), and
#'   `n_draws`, the number of draws used.
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 4, m = 1,
#'                       response_types = c("continuous", "binary", "count", "count"))
#' train <- 1:250                       # fit on 250 people, predict the other 50
#' fit <- fmgpt(sim$Y[train, ], sim$response_types, X_hat = sim$grex_gwas[train, ],
#'              n_iter = 300, burnin = 100)
#' pr <- predict(fit, newdata_X_hat = sim$grex_gwas[-train, ], type = "response")
#' head(pr$mean)
#' @export
predict.fmgpt <- function(object, newdata_X_hat = NULL, newdata_Z = NULL, covariates = NULL,
                          type = c("link", "response", "factor"), probs = c(0.025, 0.975),
                          ndraws = 1000, ...) {
  type <- match.arg(type)
  fit <- object
  if (is.null(fit$scaling)) {
    stop("This fit has no stored input scaling (made before FMGPT 0.5.0): refit to predict.",
         call. = FALSE)
  }
  dat <- fit[["data"]]
  X <- Zs <- NULL
  if (fit$mode == "plugin") {
    if (!is.null(newdata_Z)) stop("Plug-in fits predict from `newdata_X_hat`.", call. = FALSE)
    if (is.null(newdata_X_hat)) {
      if (is.null(dat)) stop("Pass `newdata_X_hat` (or fit with keep_data = TRUE).", call. = FALSE)
      X <- unclass(dat$X_hat)
    } else {
      X <- align_columns(as.matrix(newdata_X_hat), fit$gene_names, "newdata_X_hat")
      X <- sweep(sweep(X, 2, fit$scaling$X_hat$center), 2, fit$scaling$X_hat$scale, `/`)
    }
  } else {
    if (!is.null(newdata_X_hat)) stop("Joint-mode fits predict from genotypes, `newdata_Z`.", call. = FALSE)
    if (is.null(newdata_Z)) {
      if (is.null(dat)) stop("Pass `newdata_Z` (or fit with keep_data = TRUE).", call. = FALSE)
      Zs <- unclass(dat$Z_gwas)
    } else {
      Z <- as.matrix(newdata_Z)
      if (ncol(Z) != length(fit$snp_order)) stop("`newdata_Z` must have the SNP columns of `Z_gwas`.",
                                                 call. = FALSE)
      Z <- Z[, fit$snp_order, drop = FALSE]
      Zs <- sweep(sweep(Z, 2, fit$scaling$Z_gwas$center), 2, fit$scaling$Z_gwas$scale, `/`)
    }
  }
  n <- if (is.null(X)) nrow(Zs) else nrow(X)
  rn <- rownames(if (!is.null(newdata_X_hat)) newdata_X_hat else newdata_Z)
  C <- NULL
  has_cov <- !is.na(fit$covariate_level)
  if (has_cov) {
    if (!is.null(covariates)) {
      C <- align_columns(as.matrix(covariates), fit$covariate_names, "covariates")
      if (nrow(C) != n) stop("`covariates` must have one row per individual.", call. = FALSE)
      C <- sweep(sweep(C, 2, fit$scaling$covariates$center), 2, fit$scaling$covariates$scale, `/`)
    } else if (is.null(newdata_X_hat) && is.null(newdata_Z) && !is.null(dat)) {
      C <- unclass(dat$C)
    } else {
      C <- matrix(0, n, length(fit$covariate_names))
    }
  } else if (!is.null(covariates)) {
    stop("This fit has no covariates.", call. = FALSE)
  }
  d <- fit$draws
  S <- length(d$m)
  idx <- if (is.finite(ndraws) && ndraws < S) unique(round(seq(1, S, length.out = ndraws))) else seq_len(S)
  q <- length(fit$phenotype_names)
  types <- fit$response_types
  factor_cov <- has_cov && identical(fit$covariate_level, "factor")
  if (type == "factor") {
    af <- align_factors(fit, ...)
    Bd <- af$draws$B
    Ad <- af$draws$alpha
    K <- af$k
    out_names <- colnames(af$reference)
  } else {
    K <- q
    out_names <- fit$phenotype_names
  }
  if (type == "response" && any(types == "binary")) gh <- gauss_hermite(32)
  grex_of <- function(s) {
    if (!is.null(X)) return(X)
    Zs %*% gamma_matrix(d$gamma[s, ], sort_snp_gene(fit), length(fit$gene_names))
  }
  one_draw <- function(s, rows) {
    Xs <- grex_of(s)[rows, , drop = FALSE]
    if (type == "factor") {
      EF <- Xs %*% matrix(Bd[s, , ], ncol = K)
      if (factor_cov) EF <- EF + C[rows, , drop = FALSE] %*% matrix(Ad[s, , ], ncol = K)
      return(EF)
    }
    m <- d$m[s]
    B <- matrix(d$B[s, , seq_len(m)], ncol = m)
    L <- matrix(d$Lambda[s, , seq_len(m)], ncol = m)
    EF <- Xs %*% B
    if (factor_cov) EF <- EF + C[rows, , drop = FALSE] %*% matrix(d$alpha[s, , seq_len(m)], ncol = m)
    th <- tcrossprod(EF, L) + rep(d$mu[s, ], each = length(rows))
    if (has_cov && !factor_cov) th <- th + tcrossprod(C[rows, , drop = FALSE], matrix(d$alpha[s, , ], q))
    if (type == "link") return(th)
    v <- rowSums(L^2)
    out <- th
    for (k in seq_len(q)) {
      out[, k] <- switch(types[k],
        continuous = fit$y_center[k] + fit$y_scale[k] * th[, k],
        binary = {
          z <- outer(th[, k], sqrt(v[k]) * gh$x, `+`)
          drop(stats::plogis(z) %*% gh$w)
        },
        count = {
          uv <- if (!is.null(d$u_var)) d$u_var[s, k] else 0
          d$r[s, k] * exp(th[, k] + v[k] / 2 + uv / 2)
        })
    }
    out
  }
  # Rows in chunks, so the draws x rows x outputs array stays small.
  chunk <- max(1L, floor(2e7 / (length(idx) * K)))
  res <- list(mean = matrix(NA_real_, n, K), lower = matrix(NA_real_, n, K),
              upper = matrix(NA_real_, n, K))
  for (start in seq(1, n, by = chunk)) {
    rows <- start:min(n, start + chunk - 1L)
    A <- array(NA_real_, c(length(idx), length(rows), K))
    for (i in seq_along(idx)) A[i, , ] <- one_draw(idx[i], rows)
    res$mean[rows, ] <- apply(A, c(2, 3), mean)
    res$lower[rows, ] <- apply(A, c(2, 3), stats::quantile, probs[1], names = FALSE)
    res$upper[rows, ] <- apply(A, c(2, 3), stats::quantile, probs[2], names = FALSE)
  }
  res <- lapply(res, function(x) { dimnames(x) <- list(rn, out_names); x })
  res$n_draws <- length(idx)
  res
}

# Columns of `M` in the order of `names`, matched by column name when present.
align_columns <- function(M, names, what) {
  if (!is.null(colnames(M)) && !is.null(names) && all(names %in% colnames(M))) {
    return(M[, names, drop = FALSE])
  }
  if (ncol(M) != length(names)) {
    stop("`", what, "` must have ", length(names), " columns (", paste(names, collapse = ", "), ").",
         call. = FALSE)
  }
  M
}

# Gene of each SNP column in the sorted order used by the joint sampler.
sort_snp_gene <- function(fit) {
  sg <- fit$snp_gene_sorted
  if (is.null(sg)) stop("This joint-mode fit lacks its SNP-to-gene map; refit with FMGPT >= 0.5.0.",
                        call. = FALSE)
  sg
}

# Gauss-Hermite rule for E[f(Z)], Z ~ N(0, 1) (Golub-Welsch).
gauss_hermite <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1))
  J[cbind(seq_len(n - 1), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1))] <- off
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
