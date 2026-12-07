#' Convergence diagnostics across chains
#'
#' Compares the chains of a multi-chain fit (`n_chains > 1` in [fmgpt()]).
#'
#' **Genes.** For each gene: the PIP in each chain, the pooled PIP, the range
#' of the chain PIPs, a Monte Carlo standard error of the pooled PIP (batch
#' means within each chain) and `unstable`, which is `TRUE` when the chains'
#' PIPs fall on both sides of the pooled Bayesian FDR threshold at level
#' `alpha`. Those genes are the ones whose selection depends on the chain:
#' run longer ([fmgpt_extend()]) or add chains before reporting them.
#'
#' **Parameters.** The rank-normalized split \eqn{\hat R} and the bulk
#' effective sample size of Vehtari et al. (2021), for quantities that do not
#' depend on the labelling or rotation of the factors: every entry of
#' \eqn{B\Lambda^\top} (gene \eqn{\to} phenotype effects), the communalities,
#' `mu`, `tau2` (continuous phenotypes), `r` (count phenotypes), `s2`,
#' `pi1_beta`, `pi2_beta`, the number of factors `m` and, for spike-and-slab
#' fits, the number of nonzero loadings `n_loadings` (and the common mean
#' `rho_mu` with `rho_prior = "hierarchical"`, the number of active factors
#' `n_active` with `column_prior = "cusp"`). Individual loadings
#' and gene effects are never diagnosed: the factors can switch labels and
#' rotate between chains, so their \eqn{\hat R} would be meaningless. Values
#' of \eqn{\hat R} above 1.01 (Vehtari et al.'s recommendation) or bulk ESS
#' below 100 per chain suggest running longer. Quantities that are constant
#' over the draws (e.g. an effect of a gene that is never selected) give `NA`.
#'
#' With a single chain, the two halves of the chain play the role of chains.
#'
#' @param fit An `fmgpt` object, preferably fitted with `n_chains > 1`.
#' @param alpha BFDR level for the `unstable` flag.
#' @return An object of class `fmgpt_convergence`: `genes` (data frame, one row
#'   per gene, sorted by pooled PIP), `parameters` (data frame with
#'   `parameter`, `rhat`, `ess_bulk`), `threshold` (pooled BFDR threshold),
#'   `alpha`, `n_chains` and `n_draws` (per chain).
#' @references Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C (2021).
#'   Rank-normalization, folding, and localization: an improved \eqn{\hat R}
#'   for assessing convergence of MCMC. Bayesian Analysis 16(2), 667-718.
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100, n_chains = 2)
#' convergence(fit)
#' @export
convergence <- function(fit, alpha = 0.1) {
  stopifnot(inherits(fit, "fmgpt"))
  vb_refuse(fit, "convergence()")
  ch <- chain_labels(fit)
  genes <- gene_convergence(fit, alpha, ch)
  par <- convergence_draws(fit)
  rh <- apply(par, 2, function(x) rhat_rank(split_by_chain(x, ch)))
  es <- apply(par, 2, function(x) ess_bulk(split_by_chain(x, ch)))
  params <- data.frame(parameter = colnames(par), rhat = unname(rh), ess_bulk = unname(es),
                       stringsAsFactors = FALSE)
  structure(list(genes = genes$table, parameters = params, threshold = genes$threshold,
                 alpha = alpha, n_chains = n_chains_of(fit), n_draws = as.vector(table(ch))),
            class = "fmgpt_convergence")
}

#' @export
print.fmgpt_convergence <- function(x, n = 8, ...) {
  if (x$n_chains == 1L) {
    cat("FM-GPT convergence: 1 chain (its two halves are compared as chains),",
        x$n_draws[1] * 2, "draws\n")
  } else {
    cat(sprintf("FM-GPT convergence: %d chains, %d draws each\n", x$n_chains, x$n_draws[1]))
  }
  p <- x$parameters[!is.na(x$parameters$rhat), ]
  p <- p[order(-p$rhat), ]
  cat(sprintf("\nRank-normalized split R-hat: %d of %d quantities above 1.01 (max %.3f)\n",
              sum(p$rhat > 1.01), nrow(p), if (nrow(p)) max(p$rhat) else NA))
  if (nrow(p)) {
    top <- utils::head(p, n)
    top$rhat <- sprintf("%.3f", top$rhat)
    top$ess_bulk <- sprintf("%.0f", top$ess_bulk)
    print(top, row.names = FALSE)
  }
  g <- x$genes
  cat(sprintf("\nGene PIPs (pooled BFDR %.2f threshold on PIP = %.3f):\n", x$alpha, x$threshold))
  shown <- g[, c("gene", grep("^pip", names(g), value = TRUE), "range", "mcse", "unstable")]
  print(utils::head(shown, max(n, sum(g$unstable))), row.names = FALSE, digits = 3)
  if (any(g$unstable)) {
    cat("Unstable (chains on both sides of the threshold):",
        paste(g$gene[g$unstable], collapse = ", "), "\n")
  } else {
    cat("No gene's selection depends on the chain.\n")
  }
  invisible(x)
}

# Chain label of each draw; a single chain is split into its two halves.
chain_labels <- function(fit) {
  ch <- chain_of(fit)
  if (n_chains_of(fit) > 1L) return(factor(ch, labels = paste0("chain", seq_len(max(ch)))))
  S <- length(ch)
  factor(ifelse(seq_len(S) <= S / 2, "half1", "half2"), levels = c("half1", "half2"))
}

# Indicator matrix Z[s, j] = 1 when gene j has a nonzero effect on some factor
# at draw s (the event whose frequency is the PIP).
# Gene inclusion per draw (S x p logical): B_jl != 0 for some factor l that
# carries signal (factors = "active", the definition of pip()), or for any
# factor (factors = "all"). Variational fits always use "all", to agree with
# their exact PIPs.
inclusion_draws <- function(fit, factors = c("active", "all")) {
  factors <- match.arg(factors)
  B <- fit$draws$B
  nz <- !is.na(B) & B != 0
  if (factors == "active" && !inherits(fit, "fmgptvb")) nz <- nz & active_mask(fit)
  Z <- apply(nz, c(1, 2), any)
  Z <- matrix(Z, dim(B)[1], dim(B)[2])
  colnames(Z) <- fit$gene_names
  Z
}

# Factor columns of each draw that carry signal (S x m_max logical, FALSE for
# columns that do not exist): those the adaptation step would keep. Under the
# MGP prior, at least min(min_loadings, q) loadings with |lambda*_kl| >=
# epsilon (standardized loadings; raw loadings with truncation = "raw").
# Spike-and-slab: at least that many nonzero loadings. CUSP: the active
# columns (draws$active). The adaptation keeps a spare column whose loadings
# are near zero; a gene that acts only on it affects no phenotype.
active_factor_draws <- function(fit) {
  dr <- fit$draws
  set <- fit$settings
  q <- dim(dr$Lambda)[2]
  k <- min(set$min_loadings %||% 2L, q)
  if (is_cusp_fit(fit) && !is.null(dr$active)) return(!is.na(dr$active) & dr$active)
  if (is_spike_slab_fit(fit)) {
    big <- !is.na(dr$Lambda) & dr$Lambda != 0
  } else {
    L <- if (identical(set$truncation %||% "standardized", "raw")) dr$Lambda else dr$Lambda_std
    if (is.null(L)) {
      warning("This fit stores no standardized loadings: inclusion is counted on all factors. ",
              "Refit with the current version for PIPs on active factors.", call. = FALSE)
      return(apply(!is.na(dr$Lambda), c(1, 3), any))
    }
    big <- !is.na(L) & abs(L) >= (set$epsilon %||% 0.1)
  }
  apply(big, c(1, 3), sum) >= k
}

# active_factor_draws() expanded to the S x p x m_max shape of draws$B.
active_mask <- function(fit) {
  a <- active_factor_draws(fit)
  aperm(array(a, c(dim(a), dim(fit$draws$B)[2])), c(1, 3, 2))
}

gene_convergence <- function(fit, alpha, ch = chain_labels(fit)) {
  Z <- inclusion_draws(fit)
  pooled <- colMeans(Z)
  per <- vapply(levels(ch), function(c) colMeans(Z[ch == c, , drop = FALSE]), numeric(ncol(Z)))
  per <- matrix(per, ncol(Z), dimnames = list(colnames(Z), paste0("pip_", levels(ch))))
  thr <- bfdr(pooled, alpha)
  mc <- apply(Z, 2, function(z) mcse_mean(split_by_chain(z, ch)))
  tab <- data.frame(gene = colnames(Z), pip = pooled, per, range = apply(per, 1, function(x) diff(range(x))),
                    mcse = mc, unstable = apply(per, 1, min) < thr & apply(per, 1, max) >= thr,
                    row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
  tab <- tab[order(-tab$pip), ]
  rownames(tab) <- NULL
  list(table = tab, threshold = thr)
}

# Draws (S x K) of the rotation-invariant quantities diagnosed by convergence().
convergence_draws <- function(fit) {
  d <- fit$draws
  types <- fit$response_types
  pn <- fit$phenotype_names
  gte <- gte_array(fit)
  S <- dim(gte)[1]
  M <- matrix(gte, S)
  colnames(M) <- paste0("BL[", rep(fit$gene_names, times = length(pn)), ",",
                        rep(pn, each = length(fit$gene_names)), "]")
  add <- function(M, x, nm) {
    x <- matrix(x, S)
    colnames(x) <- nm
    cbind(M, x)
  }
  M <- add(M, d$communality, paste0("communality[", pn, "]"))
  M <- add(M, d$mu, paste0("mu[", pn, "]"))
  ic <- which(types == "continuous")
  if (length(ic)) M <- add(M, d$tau2[, ic], paste0("tau2[", pn[ic], "]"))
  ik <- which(types == "count")
  if (length(ik)) M <- add(M, d$r[, ik], paste0("r[", pn[ik], "]"))
  for (nm in c("s2", "pi1_beta", "pi2_beta", "m")) M <- add(M, as.numeric(d[[nm]]), nm)
  if (is_spike_slab_fit(fit)) {
    La <- active_lambda_draws(fit)
    M <- add(M, rowSums(matrix(!is.na(La) & La != 0, S)), "n_loadings")
    if (!is.null(d$n_active)) M <- add(M, as.numeric(d$n_active), "n_active")
    if (!is.null(d$rho_mu)) M <- add(M, d$rho_mu, "rho_mu")
  }
  M
}

# S x p x q draws of B Lambda'.
gte_array <- function(fit) {
  L <- fit$draws$Lambda
  B <- fit$draws$B
  S <- dim(L)[1]
  p <- dim(B)[2]
  q <- dim(L)[2]
  out <- array(NA_real_, c(S, p, q))
  for (s in seq_len(S)) {
    m <- fit$draws$m[s]
    out[s, , ] <- matrix(B[s, , seq_len(m)], p, m) %*% t(matrix(L[s, , seq_len(m)], q, m))
  }
  out
}

# Draws x chains matrix (chains truncated to the shortest).
split_by_chain <- function(x, ch) {
  xs <- split(x, ch)
  n <- min(lengths(xs))
  vapply(xs, function(v) v[seq_len(n)], numeric(n))
}

# ---------------------------------------------------------------------------
# Rank-normalized split R-hat and bulk ESS (Vehtari et al., 2021), for a
# draws x chains matrix. Implemented directly to avoid a dependency; the test
# suite checks them against the posterior package.
# ---------------------------------------------------------------------------

split_chains <- function(x) {
  x <- as.matrix(x)
  n <- nrow(x)
  if (n < 2L) return(x)
  half <- n / 2
  cbind(x[seq_len(floor(half)), , drop = FALSE], x[seq.int(ceiling(half + 1), n), , drop = FALSE])
}

z_scale <- function(x) {
  r <- rank(x, ties.method = "average")
  z <- stats::qnorm((r - 3 / 8) / (length(r) - 2 * 3 / 8 + 1))
  matrix(z, nrow(as.matrix(x)))
}

degenerate <- function(x) !all(is.finite(x)) || diff(range(x)) <= 1e-12 * max(1, abs(x))

rhat_basic <- function(x) {
  x <- as.matrix(x)
  if (degenerate(x) || nrow(x) < 2L) return(NA_real_)
  n <- nrow(x)
  b <- n * stats::var(colMeans(x))
  w <- mean(apply(x, 2, stats::var))
  if (!(w > 0)) return(NA_real_)
  sqrt((b / w + n - 1) / n)
}

rhat_rank <- function(x) {
  x <- as.matrix(x)
  if (degenerate(x)) return(NA_real_)
  bulk <- rhat_basic(z_scale(split_chains(x)))
  tail <- rhat_basic(z_scale(split_chains(abs(x - stats::median(x)))))
  max(bulk, tail, na.rm = TRUE)
}

ess_bulk <- function(x) {
  x <- as.matrix(x)
  if (degenerate(x)) return(NA_real_)
  ess_basic(z_scale(split_chains(x)))
}

autocovariance <- function(x) {
  n <- length(x)
  m <- stats::nextn(2 * n)
  yc <- c(x - mean(x), rep(0, m - n))
  f <- stats::fft(yc)
  Re(stats::fft(Conj(f) * f, inverse = TRUE))[seq_len(n)] / (m * n)
}

# ESS with Geyer's initial monotone sequence, as in Stan and posterior.
ess_basic <- function(x) {
  x <- as.matrix(x)
  n_ch <- ncol(x)
  n <- nrow(x)
  if (n < 3L || degenerate(x)) return(NA_real_)
  acov <- vapply(seq_len(n_ch), function(i) autocovariance(x[, i]), numeric(n))
  acov <- matrix(acov, n)
  mean_var <- mean(acov[1, ]) * n / (n - 1)
  var_plus <- mean_var * (n - 1) / n
  if (n_ch > 1) var_plus <- var_plus + stats::var(colMeans(x))
  rho <- numeric(n)
  t <- 0
  rho_even <- 1
  rho[1] <- rho_even
  rho_odd <- 1 - (mean_var - mean(acov[2, ])) / var_plus
  rho[2] <- rho_odd
  while (t < n - 5 && !is.nan(rho_even + rho_odd) && rho_even + rho_odd > 0) {
    t <- t + 2
    rho_even <- 1 - (mean_var - mean(acov[t + 1, ])) / var_plus
    rho_odd <- 1 - (mean_var - mean(acov[t + 2, ])) / var_plus
    if (rho_even + rho_odd >= 0) {
      rho[t + 1] <- rho_even
      rho[t + 2] <- rho_odd
    }
  }
  max_t <- t
  if (rho_even > 0) rho[max_t + 1] <- rho_even
  t <- 0
  while (t <= max_t - 4) {
    t <- t + 2
    if (rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]) {
      rho[t + 1] <- (rho[t - 1] + rho[t]) / 2
      rho[t + 2] <- rho[t + 1]
    }
  }
  ess <- n_ch * n
  tau <- -1 + 2 * sum(rho[seq_len(max_t)]) + rho[max_t + 1]
  tau <- max(tau, 1 / log10(ess))
  ess / tau
}

# Monte Carlo SE of the mean of a draws x chains matrix by batch means within
# chains (batch size about sqrt(n)); chains are pooled with equal weight.
mcse_mean <- function(x) {
  x <- as.matrix(x)
  n <- nrow(x)
  b <- max(1L, floor(sqrt(n)))
  a <- n %/% b
  v <- apply(x, 2, function(z) {
    if (a < 2L) return(stats::var(z) / n)
    bm <- colMeans(matrix(z[seq_len(a * b)], b))
    b * stats::var(bm) / n
  })
  sqrt(sum(v)) / ncol(x)
}
