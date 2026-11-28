# Equation (1): cis-SNP weights gamma_j and genetically regulated expression.

standardize_cols <- function(M, what) {
  M <- as.matrix(M)
  storage.mode(M) <- "double"
  if (anyNA(M)) stop("`", what, "` contains missing values.", call. = FALSE)
  s <- apply(M, 2, stats::sd)
  if (any(!is.finite(s) | s == 0)) {
    stop("`", what, "` has constant columns: ", paste(which(!is.finite(s) | s == 0), collapse = ", "),
         call. = FALSE)
  }
  scale(M, center = TRUE, scale = s)
}

# Validate and precompute everything the joint (or reference-only) gamma
# updates need. SNP columns are reordered so each gene's cis-SNPs are contiguous.
prepare_grex <- function(Z_ref, X_ref, snp_gene, Z_gwas = NULL) {
  X_ref <- as.matrix(X_ref)
  p <- ncol(X_ref)
  Z_ref <- as.matrix(Z_ref)
  if (length(snp_gene) != ncol(Z_ref)) {
    stop("`snp_gene` must have one entry per column of `Z_ref`.", call. = FALSE)
  }
  if (is.character(snp_gene) || is.factor(snp_gene)) {
    if (is.null(colnames(X_ref))) {
      stop("`snp_gene` is character but `X_ref` has no column names.", call. = FALSE)
    }
    snp_gene <- match(as.character(snp_gene), colnames(X_ref))
  }
  if (anyNA(snp_gene) || any(snp_gene < 1 | snp_gene > p) || any(snp_gene != round(snp_gene))) {
    stop("`snp_gene` must map every SNP column to a gene (column of `X_ref`).", call. = FALSE)
  }
  if (length(unique(snp_gene)) != p) {
    stop("Every gene (column of `X_ref`) needs at least one cis-SNP in `snp_gene`.", call. = FALSE)
  }
  if (nrow(Z_ref) != nrow(X_ref)) stop("`Z_ref` and `X_ref` must have the same rows.", call. = FALSE)
  ord <- order(snp_gene)
  snp_gene <- as.integer(snp_gene[ord])
  Zr <- standardize_cols(Z_ref[, ord, drop = FALSE], "Z_ref")
  Xr <- standardize_cols(X_ref, "X_ref")
  ZRtZR <- crossprod(Zr)
  ZRtx <- vapply(seq_along(snp_gene), function(d) sum(Zr[, d] * Xr[, snp_gene[d]]), 0)
  rl <- rle(snp_gene)
  gend <- cumsum(rl$lengths) - 1L
  gstart <- c(0L, utils::head(gend, -1) + 1L)
  out <- list(Z_ref = Zr, X_ref = Xr, snp_gene = snp_gene, snp_order = ord,
              ZRtZR = ZRtZR, ZRtx = ZRtx, xtx = colSums(Xr^2), n1 = nrow(Zr),
              gstart = as.integer(gstart), gend = as.integer(gend), p = p,
              G = length(snp_gene), gene_names = colnames(X_ref),
              snp_names = colnames(Z_ref)[ord])
  if (!is.null(Z_gwas)) {
    Z_gwas <- as.matrix(Z_gwas)
    if (ncol(Z_gwas) != ncol(Z_ref)) stop("`Z_gwas` and `Z_ref` must have the same SNP columns.", call. = FALSE)
    out$Z_gwas <- standardize_cols(Z_gwas[, ord, drop = FALSE], "Z_gwas")
    out$ZGtZG <- crossprod(out$Z_gwas)
  }
  out
}

# Dense G x p weight matrix Gamma with Gamma[d, gene(d)] = gamma_d.
gamma_matrix <- function(gamma, snp_gene, p) {
  Gm <- matrix(0, length(gamma), p)
  Gm[cbind(seq_along(gamma), snp_gene)] <- gamma
  Gm
}

init_grex_state <- function(gx, pr) {
  gamma <- numeric(gx$G)
  sigma2 <- numeric(gx$p)
  for (j in seq_len(gx$p)) {
    S <- (gx$gstart[j] + 1L):(gx$gend[j] + 1L)
    RR <- gx$ZRtZR[S, S, drop = FALSE]
    g <- solve(RR + diag(gx$n1 / 10, length(S)), gx$ZRtx[S])
    gamma[S] <- g
    rss <- gx$xtx[j] - 2 * sum(g * gx$ZRtx[S]) + drop(t(g) %*% RR %*% g)
    sigma2[j] <- max(rss / gx$n1, 0.05)
  }
  list(gamma = gamma, I_gamma = rep(1, gx$G), sigma2 = sigma2,
       upsilon2 = rep(pr$upsilon2_rate / pr$upsilon2_shape, gx$p),
       pi_gamma = rep(0.5, gx$p))
}

# One sweep of the gamma block. `G` is F (minus factor-level covariate effects);
# pass B = 0 for the reference-only (two-stage) posterior.
sweep_gamma <- function(gs, gx, pr, B, W, ZGtG, ZGtZG, refresh = TRUE) {
  res <- update_gamma_block_cpp(gx$ZRtZR, gx$ZRtx, gx$xtx, ZGtZG, ZGtG, B, W,
                                gx$gstart, gx$gend, gs$gamma, gs$I_gamma,
                                gs$sigma2, gs$upsilon2, gs$pi_gamma, gx$n1,
                                pr$upsilon2_shape, pr$upsilon2_rate,
                                pr$sigma2_shape, pr$sigma2_rate,
                                pr$pi_gamma[1], pr$pi_gamma[2], refresh)
  gs$gamma <- as.numeric(res$gamma)
  gs$I_gamma <- as.numeric(res$I_gamma)
  gs$sigma2 <- as.numeric(res$sigma2)
  gs$upsilon2 <- as.numeric(res$upsilon2)
  gs$pi_gamma <- as.numeric(res$pi_gamma)
  gs
}

# Joint-mode step inside fmgpt(): update gamma given the GWAS factor model,
# then refresh Gamma and the GReX sufficient statistic S_xx = X_hat' X_hat.
update_grex_joint <- function(st, dat, pr) {
  G <- st$F_mat
  if (dat$has_cov && dat$cov_level == "factor") G <- G - dat$C %*% st$alpha
  ZGtG <- crossprod(dat$Z_gwas, G)
  st$grex <- sweep_gamma(st$grex, dat$gx, pr, st$B, diag(ncol(st$B)), ZGtG, dat$ZGtZG)
  st$Gamma <- gamma_matrix(st$grex$gamma, dat$gx$snp_gene, dat$p)
  st$S_xx <- crossprod(st$Gamma, dat$ZGtZG %*% st$Gamma)
  st
}

#' Estimate cis-SNP weights from an eQTL reference panel (two-stage GReX)
#'
#' Fits Equation (1) of FM-GPT on its own:
#' \eqn{x_j = Z^R_j \gamma_j + \varepsilon_j}, \eqn{\varepsilon_j \sim N(0, \sigma_j^2 I_{n_1})},
#' with the spike-and-slab prior
#' \eqn{\gamma_d \sim I^{(\gamma)}_d N(0, \upsilon_j^2 \sigma_j^2) + (1 - I^{(\gamma)}_d)\delta_0},
#' \eqn{I^{(\gamma)}_d \sim Ber(\pi^{(\gamma)}_j)}. The posterior-mean weights can be
#' used to impute GReX in a GWAS sample and passed to [fmgpt()] as `X_hat`
#' (the "two-stage" analysis). For the joint model, in which the phenotypes also
#' inform \eqn{\gamma}, call [fmgpt()] with `Z_ref`, `X_ref`, `Z_gwas` and `snp_gene`.
#'
#' Genotypes and expression are standardized internally, so the weights are on
#' the standardized scale.
#'
#' @param Z_ref \eqn{n_1 \times G} reference-panel genotype matrix. Column `d`
#'   is a cis-SNP of gene `snp_gene[d]`; a SNP that is cis to several genes
#'   should appear once per gene.
#' @param X_ref \eqn{n_1 \times p} reference-panel expression matrix (one column
#'   per gene), ideally already adjusted for expression covariates.
#' @param snp_gene Length-`G` vector giving, for each column of `Z_ref`, the gene
#'   it belongs to (integer index or column name of `X_ref`).
#' @param Z_gwas Optional \eqn{n_2 \times G} GWAS genotype matrix with the same
#'   columns as `Z_ref`; if supplied, imputed GReX are returned.
#' @param n_iter,burnin,thin Number of iterations, burn-in and thinning.
#' @param priors Hyperparameters from [fmgpt_priors()].
#'
#' @return A list with `gamma` (posterior mean weights, in the original column
#'   order of `Z_ref`), `pip_snp` (posterior inclusion probability of each
#'   cis-SNP), `sigma2` (posterior mean residual variance per gene), and
#'   `X_hat` (\eqn{n_2 \times p} imputed GReX, if `Z_gwas` was given).
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 200, n_regions = 1, genes_per_region = 3,
#'                       snps_per_gene = 5, q = 4)
#' w <- fit_grex_weights(sim$Z_ref, sim$X_ref, sim$snp_gene, sim$Z_gwas,
#'                       n_iter = 300, burnin = 100)
#' cor(w$X_hat, sim$grex_gwas)
#' @export
fit_grex_weights <- function(Z_ref, X_ref, snp_gene, Z_gwas = NULL, n_iter = 2000,
                             burnin = floor(n_iter / 2), thin = 1,
                             priors = fmgpt_priors()) {
  check_iterations(n_iter, burnin, thin)
  gx <- prepare_grex(Z_ref, X_ref, snp_gene, Z_gwas)
  gs <- init_grex_state(gx, priors)
  B0 <- matrix(0, gx$p, 1)
  W0 <- matrix(1, 1, 1)
  Z0 <- matrix(0, gx$G, 1)
  ZZ0 <- matrix(0, gx$G, gx$G)
  keep <- seq(burnin + 1, n_iter, by = thin)
  g_sum <- I_sum <- numeric(gx$G)
  s_sum <- numeric(gx$p)
  for (t in seq_len(n_iter)) {
    gs <- sweep_gamma(gs, gx, priors, B0, W0, Z0, ZZ0)
    if (t %in% keep) {
      g_sum <- g_sum + gs$gamma
      I_sum <- I_sum + gs$I_gamma
      s_sum <- s_sum + gs$sigma2
    }
  }
  S <- length(keep)
  gamma <- pip <- numeric(gx$G)
  gamma[gx$snp_order] <- g_sum / S
  pip[gx$snp_order] <- I_sum / S
  out <- list(gamma = gamma, pip_snp = pip, sigma2 = s_sum / S)
  if (!is.null(Z_gwas)) {
    Gm <- gamma_matrix(g_sum / S, gx$snp_gene, gx$p)
    out$X_hat <- gx$Z_gwas %*% Gm
    colnames(out$X_hat) <- gx$gene_names
  }
  out
}
