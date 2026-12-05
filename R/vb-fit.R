#' FM-GPT by variational Bayes (experimental)
#'
#' Fits the FM-GPT model of [fmgpt()] by coordinate-ascent variational
#' inference (CAVI) instead of Gibbs sampling. The loadings get the
#' multiplicative gamma process prior. The gene block uses the paired
#' spike-and-slab family of varbvs (Carbonetto and Stephens, 2012), extended to
#' FM-GPT's gene-level and gene-by-factor indicators. The inclusion
#' probabilities \eqn{\pi^{(\beta)}_1, \pi^{(\beta)}_2} are integrated over a grid,
#' each grid point weighted by its ELBO and the Beta priors of [fmgpt_priors()].
#'
#' **Phase 0 of the VB implementation.** Only continuous phenotypes, plug-in
#' GReX (`X_hat`), no covariates and a fixed number of factors are supported.
#' Variational posteriors of spike-and-slab models are overconfident when
#' predictors are correlated: with correlated GReX the PIP tends to go to one
#' of the correlated genes. Compare with [fmgpt()] before relying on the PIPs.
#'
#' @inheritParams fmgpt
#' @param m Number of factors (default \eqn{\lfloor 3\log q \rfloor}, at most `q`).
#' @param pi1_grid,pi2_grid Grid values of \eqn{\pi^{(\beta)}_1} and
#'   \eqn{\pi^{(\beta)}_2}, in (0, 1]. The defaults are 9 and 5 values evenly spaced
#'   on the logit scale. The grid is treated as evenly spaced on the logit
#'   scale when weighting.
#' @param two_pass If `TRUE` (default), every grid point is fitted twice: from
#'   the spectral start, then from the first-pass fit with the largest ELBO
#'   (the initialization scheme of varbvs).
#' @param tol,tol_elbo Convergence: between two sweeps, the largest change of
#'   any gene PIP and of any element of \eqn{E[B\Lambda^\top]} is below `tol`
#'   and the relative change of the ELBO is below `tol_elbo`. Quantities that
#'   depend on the rotation of the factors (`Lambda`, `B`, `pip_factor`) are
#'   not used: mean-field updates drift very slowly along the near-invariance of
#'   the factor model to rotations, with no effect on the ELBO or on
#'   \eqn{E[B\Lambda^\top]}.
#' @param max_iter Maximum number of CAVI sweeps per grid point and pass.
#' @param keep_fits If `TRUE`, keep the variational state of every grid point.
#' @return An object of class `fmgptvb`, with
#'   `pip` (gene PIPs, averaged over the grid: as in [pip()], the probability
#'   that the gene affects at least one factor, \eqn{I^{(\beta)}_j = 1} and some
#'   \eqn{U^{(\beta)}_{jl} = 1}), `pip_factor` (\eqn{p \times m}
#'   gene-by-factor inclusion probabilities), `BLambda` (\eqn{p \times q},
#'   \eqn{E[B\Lambda^\top]}, averaged over the grid), and, at the grid point with
#'   the largest weight, `B`, `Lambda`, `F_mat`, `mu`, `tau2`, `s2`, `a1`, `a2`.
#'   `grid` is a data frame with each grid point's ELBO, log weight, weight,
#'   number of sweeps and convergence flag. `elbo_decreases` counts sweeps in
#'   which the objective went down by more than round-off (it should be 0).
#' @references Carbonetto P, Stephens M (2012). Scalable variational inference
#'   for Bayesian variable selection in regression, and its accuracy in genetic
#'   association studies. Bayesian Analysis 7(1), 73-108.
#' @seealso [fmgpt()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 1)
#' fit$pip
#' @export
fmgptvb <- function(Y, response_types, X_hat = NULL,
                    Z_ref = NULL, X_ref = NULL, Z_gwas = NULL, snp_gene = NULL,
                    covariates = NULL, m = NULL, priors = fmgpt_priors(),
                    pi1_grid = NULL, pi2_grid = NULL, two_pass = TRUE,
                    tol = 1e-4, tol_elbo = 1e-7, max_iter = 2000L,
                    keep_fits = FALSE, verbose = FALSE) {
  call <- match.call()
  if (!inherits(priors, "fmgpt_priors")) stop("`priors` must come from fmgpt_priors().", call. = FALSE)
  dat <- prepare_data(Y, response_types, X_hat, Z_ref, X_ref, Z_gwas, snp_gene,
                      covariates, "factor", FALSE)
  if (length(dat$idx_bin) || length(dat$idx_count)) {
    stop("fmgptvb() supports only continuous phenotypes so far.", call. = FALSE)
  }
  if (dat$mode != "plugin") stop("fmgptvb() supports only plug-in GReX (`X_hat`) so far.", call. = FALSE)
  if (dat$has_cov) stop("fmgptvb() does not support covariates yet.", call. = FALSE)
  q <- dat$q
  if (is.null(m)) m <- max(1L, min(q, floor(3 * log(q))))
  m <- check_count(m, "m")
  if (m > q) stop("`m` must be at most the number of phenotypes.", call. = FALSE)
  pi1_grid <- vb_check_grid(pi1_grid %||% stats::plogis(seq(-4, 3, length.out = 9)), "pi1_grid")
  pi2_grid <- vb_check_grid(pi2_grid %||% stats::plogis(seq(-2, 3, length.out = 5)), "pi2_grid")
  ctrl <- list(tol = tol, tol_elbo = tol_elbo, max_iter = check_count(max_iter, "max_iter"))

  t0 <- proc.time()[["elapsed"]]
  vd <- vb_data(dat)
  grid <- expand.grid(pi1 = pi1_grid, pi2 = pi2_grid)
  G <- nrow(grid)
  start <- vb_init(vd, priors, m)
  fits <- vector("list", G)
  for (i in seq_len(G)) {
    fits[[i]] <- vb_fit_one(vb_set_pi(start, grid$pi1[i], grid$pi2[i]), vd, priors, ctrl)
    if (verbose) message(sprintf("pass 1, grid point %d/%d: ELBO %.3f (%d sweeps)", i, G,
                                 fits[[i]]$elbo, fits[[i]]$iter))
  }
  if (two_pass && G > 1L) {
    best <- fits[[which.max(vapply(fits, `[[`, 0, "elbo"))]]
    for (i in seq_len(G)) {
      fits[[i]] <- vb_fit_one(vb_set_pi(best, grid$pi1[i], grid$pi2[i]), vd, priors, ctrl)
      if (verbose) message(sprintf("pass 2, grid point %d/%d: ELBO %.3f (%d sweeps)", i, G,
                                   fits[[i]]$elbo, fits[[i]]$iter))
    }
  }
  grid$elbo <- vapply(fits, `[[`, 0, "elbo")
  grid$logw <- grid$elbo + vb_log_grid_prior(grid$pi1, priors$pi1_beta) +
    vb_log_grid_prior(grid$pi2, priors$pi2_beta)
  grid$w <- exp(grid$logw - max(grid$logw))
  grid$w <- grid$w / sum(grid$w)
  grid$iter <- vapply(fits, `[[`, 0L, "iter")
  grid$converged <- vapply(fits, `[[`, TRUE, "converged")

  fit <- vb_finish(fits, grid, dat, vd, call,
                   settings = list(m = m, priors = priors, two_pass = two_pass, tol = tol,
                                   tol_elbo = tol_elbo, max_iter = ctrl$max_iter,
                                   runtime = proc.time()[["elapsed"]] - t0))
  if (isTRUE(keep_fits)) fit$fits <- fits
  if (!all(grid$converged)) {
    warning(sum(!grid$converged), " grid point(s) did not converge in ", ctrl$max_iter,
            " sweeps.", call. = FALSE)
  }
  fit
}

vb_check_grid <- function(x, what) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x <= 0 | x > 1)) {
    stop("`", what, "` must be numbers in (0, 1].", call. = FALSE)
  }
  sort(unique(x))
}

# Log prior weight of a grid point that is evenly spaced on the logit scale:
# Beta density times the Jacobian pi (1 - pi). A grid value of 1 (fixed
# inclusion) gets weight 0 on the log scale.
vb_log_grid_prior <- function(pi, ab) {
  ifelse(pi >= 1, 0, stats::dbeta(pi, ab[1], ab[2], log = TRUE) + log(pi) + log1p(-pi))
}

# Data the CAVI updates use.
vb_data <- function(dat) {
  Y <- unclass(dat$Y)
  attributes(Y) <- list(dim = dim(dat$Y))
  X <- dat$X_hat
  attributes(X) <- list(dim = dim(dat$X_hat))
  list(Y = Y, X = X, XtX = dat$XtX, n = dat$n2, q = dat$q, p = dat$p,
       sumY = colSums(Y), sumY2 = colSums(Y^2))
}

# Spectral start, as in the Gibbs sampler's init_state(): F and Lambda from the
# leading singular vectors of the standardized phenotypes. Gene effects start
# at zero with inclusion probabilities at their grid values; no random numbers.
vb_init <- function(vd, pr, m) {
  n <- vd$n
  q <- vd$q
  p <- vd$p
  sv <- svd(vd$Y, nu = m, nv = m)
  EF <- sqrt(n) * sv$u[, seq_len(m), drop = FALSE]
  Lam <- sv$v[, seq_len(m), drop = FALSE] %*% diag(sv$d[seq_len(m)] / sqrt(n), m)
  th_V <- array(0, c(m + 1L, m + 1L, q))
  for (k in seq_len(q)) th_V[, , k] <- diag(0.01, m + 1L)
  s2 <- pr$s2_rate / pr$s2_shape * 2
  list(m = m, EF = EF, VF = diag(0.01, m),
       th_m = cbind(0, Lam), th_V = th_V,
       psi_a = rep(pr$a_sigma + n / 2, q), psi_b = rep((pr$a_sigma + n / 2) * 0.5, q),
       phi_a = (pr$nu + 1) / 2, phi_b = matrix((pr$nu + 1) / 2, q, m),
       vt_a = rep(1, m), vt_b = rep(1, m), a1 = 2, a2 = 3,
       gene = list(omega = rep(0.5, p), u = matrix(0.5, p, m), mb = matrix(0, p, m),
                   vb = matrix(s2, p, m), s2 = s2),
       update_s2 = TRUE, pi1 = NA_real_, pi2 = NA_real_)
}

vb_set_pi <- function(vs, pi1, pi2) {
  vs$pi1 <- pi1
  vs$pi2 <- pi2
  vs$elbo <- vs$elbo_trace <- vs$iter <- vs$converged <- NULL
  vs
}

# CAVI to convergence at one grid point. Counts sweeps where the objective
# decreased by more than round-off (each update maximizes the objective in its
# block, so this should never happen).
vb_fit_one <- function(vs, vd, pr, ctrl) {
  trace <- numeric(ctrl$max_iter)
  prev <- -Inf
  decreases <- 0L
  converged <- FALSE
  for (it in seq_len(ctrl$max_iter)) {
    old <- vb_invariants(vs)
    vs <- vb_sweep(vs, vd, pr)
    e <- as.numeric(vb_elbo(vs, vd, pr))
    trace[it] <- e
    if (e < prev - 1e-8 * max(1, abs(prev))) decreases <- decreases + 1L
    change <- max(abs(vb_invariants(vs) - old))
    if (it > 1L && abs(e - prev) <= ctrl$tol_elbo * abs(e) && change < ctrl$tol) {
      converged <- TRUE
      prev <- e
      break
    }
    prev <- e
  }
  vs$elbo <- prev
  vs$elbo_trace <- trace[seq_len(it)]
  vs$iter <- it
  vs$converged <- converged
  vs$elbo_decreases <- decreases
  vs
}

# Quantities that do not depend on the rotation of the factors: gene PIPs and
# E[B Lambda']. The factor model is nearly invariant to rotations of F (its
# prior is isotropic; only the MGP prior on Lambda prefers one rotation), and
# mean-field CAVI drifts very slowly along that direction while these
# quantities and the ELBO stay put. Convergence is judged on them.
vb_invariants <- function(vs) c(vb_gene_pip(vs$gene), vb_EB(vs$gene) %*% t(vb_Lambda(vs)))

# Collect the grid fits into an fmgptvb object.
vb_finish <- function(fits, grid, dat, vd, call, settings) {
  gnames <- dat$gene_names %||% paste0("gene", seq_len(dat$p))
  pnames <- dat$phen_names %||% paste0("y", seq_len(dat$q))
  w <- grid$w
  avg <- function(f) Reduce(`+`, Map(function(x, wi) wi * f(x), fits, w))
  pip <- avg(function(x) vb_gene_pip(x$gene))
  pip_factor <- avg(function(x) vb_alpha(x$gene))
  BLambda <- avg(function(x) vb_EB(x$gene) %*% t(vb_Lambda(x)))
  best <- fits[[which.max(w)]]
  names(pip) <- gnames
  dimnames(pip_factor) <- list(gnames, NULL)
  dimnames(BLambda) <- list(gnames, pnames)
  B <- vb_EB(best$gene)
  Lambda <- vb_Lambda(best)
  dimnames(B) <- list(gnames, NULL)
  dimnames(Lambda) <- list(pnames, NULL)
  structure(list(
    pip = pip, pip_factor = pip_factor, BLambda = BLambda,
    B = B, Lambda = Lambda, F_mat = best$EF,
    mu = stats::setNames(best$th_m[, 1], pnames),
    tau2 = stats::setNames(best$psi_b / (best$psi_a - 1), pnames),
    s2 = best$gene$s2, a1 = best$a1, a2 = best$a2,
    grid = grid, elbo_decreases = sum(vapply(fits, `[[`, 0L, "elbo_decreases")),
    call = call, settings = settings, response_types = dat$response_types,
    mode = dat$mode, y_center = dat$y_center, y_scale = dat$y_scale,
    gene_names = gnames, phenotype_names = pnames,
    grex_cor = grex_correlation(dat$X_hat, gnames)
  ), class = "fmgptvb")
}

#' @export
print.fmgptvb <- function(x, digits = 3, ...) {
  cat("FM-GPT variational fit (fmgptvb, experimental)\n")
  cat(sprintf("  %d phenotypes, %d genes, %d factors, %d grid points (%.1f s)\n",
              length(x$phenotype_names), length(x$gene_names), x$settings$m, nrow(x$grid),
              x$settings$runtime))
  top <- x$grid[which.max(x$grid$w), ]
  cat(sprintf("  largest grid weight %.2f at pi1 = %.3f, pi2 = %.3f\n", top$w, top$pi1, top$pi2))
  if (x$elbo_decreases > 0) cat("  WARNING: the ELBO decreased in", x$elbo_decreases, "sweeps\n")
  cat("Gene PIPs:\n")
  print(round(x$pip, digits))
  invisible(x)
}
