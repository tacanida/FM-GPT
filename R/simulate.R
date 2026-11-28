#' Simulate data from the FM-GPT generative model
#'
#' Generates an eQTL reference panel and a GWAS sample with genotypes, gene
#' expression, genetically regulated expression (GReX), latent factors and
#' mixed-type phenotypes, following the design of the FM-GPT simulations
#' (Canida et al., 2026, S1 Methods) with explicitly controlled heritabilities.
#'
#' Genotypes are generated region by region (regions are independent) by
#' thresholding a latent multivariate normal with correlation `rho_within`
#' between cis-SNPs of the same gene and `rho_between` between cis-SNPs of
#' different genes in the same region. Expression is
#' \eqn{x_j = Z_j \gamma_j + \varepsilon_j} with \eqn{Var(Z_j\gamma_j) = h^2_{expr}}
#' and \eqn{Var(\varepsilon_j) = 1 - h^2_{expr}}. Factors are
#' \eqn{F = \hat X B + C\alpha + E}, \eqn{E \sim N(0, I)}, with each factor's
#' GReX-explained variance fraction equal to `h2_factor`.
#'
#' @param n1,n2 Reference-panel and GWAS sample sizes.
#' @param n_regions,genes_per_region,snps_per_gene Region layout.
#' @param rho_within,rho_between Latent genotype correlations.
#' @param maf Minor allele frequency.
#' @param h2_expr Expression heritability explained by cis-SNPs.
#' @param prop_causal_snps Proportion of each gene's cis-SNPs with nonzero weight.
#' @param q Number of phenotypes.
#' @param response_types Phenotype types (length `q`); default all continuous.
#' @param m True number of latent factors.
#' @param n_causal_per_region Number of causal genes per region.
#' @param prob_factor Probability that a causal gene affects a given factor
#'   (each causal gene affects at least one).
#' @param h2_factor Fraction of each factor's variance explained by GReX.
#' @param prevalence Approximate prevalence of binary phenotypes (sets \eqn{\mu_k}).
#' @param count_mean,r Mean and negative binomial dispersion of count phenotypes.
#' @param tau2 Residual variance of continuous phenotypes.
#' @param loading_density Proportion of phenotypes loading on each factor.
#' @param n_covariates Number of standard normal covariates.
#' @param covariate_effect Standard deviation of covariate effects.
#' @param covariate_level Whether covariates act on the factors (`"factor"`) or
#'   directly on the phenotypes (`"trait"`).
#'
#' @return A list with `Y`, `response_types`, `Z_ref`, `Z_gwas` (genotypes coded
#'   0/1/2), `X_ref`, `snp_gene`, `gene_region`, `snp_region`, `gamma`,
#'   `grex_gwas` (true GReX), `B`, `causal`, `Lambda`, `F_mat`, `mu`,
#'   `covariates`, `alpha`.
#' @examples
#' sim <- simulate_fmgpt(n1 = 100, n2 = 200, n_regions = 1, genes_per_region = 3,
#'                       snps_per_gene = 4, q = 5)
#' str(sim$Y)
#' @export
simulate_fmgpt <- function(n1 = 250, n2 = 2000, n_regions = 2, genes_per_region = 10,
                           snps_per_gene = 10, rho_within = 0.66, rho_between = 0.33,
                           maf = 0.24, h2_expr = 0.2, prop_causal_snps = 1, q = 10,
                           response_types = rep("continuous", q), m = 2,
                           n_causal_per_region = 1, prob_factor = 0.7,
                           h2_factor = 0.1, prevalence = 0.2, count_mean = 5,
                           r = 10, tau2 = 1, loading_density = 0.5,
                           n_covariates = 0, covariate_effect = 0.3,
                           covariate_level = c("factor", "trait")) {
  covariate_level <- match.arg(covariate_level)
  stopifnot(length(response_types) == q, h2_expr > 0, h2_expr < 1,
            h2_factor >= 0, h2_factor < 1, n_causal_per_region <= genes_per_region)
  p <- n_regions * genes_per_region
  G_r <- genes_per_region * snps_per_gene
  gene_of_snp_r <- rep(seq_len(genes_per_region), each = snps_per_gene)
  R <- matrix(rho_between, G_r, G_r)
  R[outer(gene_of_snp_r, gene_of_snp_r, `==`)] <- rho_within
  diag(R) <- 1
  cR <- chol(R)
  cut0 <- stats::qnorm((1 - maf)^2)
  cut2 <- stats::qnorm((1 - maf)^2 + 2 * maf * (1 - maf))
  n <- n1 + n2
  geno <- lapply(seq_len(n_regions), function(rg) {
    L <- matrix(stats::rnorm(n * G_r), n, G_r) %*% cR
    (L > cut0) + (L > cut2)
  })
  Z <- do.call(cbind, geno)
  storage.mode(Z) <- "double"
  snp_gene <- rep(seq_len(p), each = snps_per_gene)
  snp_region <- rep(seq_len(n_regions), each = G_r)
  gene_region <- rep(seq_len(n_regions), each = genes_per_region)

  gamma <- numeric(ncol(Z))
  grex <- matrix(0, n, p)
  for (j in seq_len(p)) {
    S <- which(snp_gene == j)
    g <- stats::rnorm(length(S)) * (stats::runif(length(S)) < prop_causal_snps)
    if (all(g == 0)) g[sample.int(length(S), 1)] <- stats::rnorm(1)
    v <- stats::var(drop(Z[, S, drop = FALSE] %*% g))
    if (v == 0) v <- 1
    g <- g * sqrt(h2_expr / v)
    gamma[S] <- g
    grex[, j] <- drop(Z[, S, drop = FALSE] %*% g)
  }
  X_all <- grex + matrix(stats::rnorm(n * p, 0, sqrt(1 - h2_expr)), n, p)
  ref <- seq_len(n1)
  gw <- n1 + seq_len(n2)
  grex_gwas <- grex[gw, , drop = FALSE]

  causal <- rep(FALSE, p)
  B <- matrix(0, p, m)
  for (rg in seq_len(n_regions)) {
    js <- which(gene_region == rg)
    cj <- js[sample.int(length(js), n_causal_per_region)]
    causal[cj] <- TRUE
    for (j in cj) {
      on <- stats::runif(m) < prob_factor
      if (!any(on)) on[sample.int(m, 1)] <- TRUE
      B[j, on] <- stats::rnorm(sum(on))
    }
  }
  XB <- scale(grex_gwas, scale = FALSE) %*% B
  for (l in seq_len(m)) {
    v <- stats::var(XB[, l])
    if (v > 0 && h2_factor > 0) {
      s <- sqrt(h2_factor / (1 - h2_factor) / v)
      B[, l] <- B[, l] * s
      XB[, l] <- XB[, l] * s
    }
  }
  F_mat <- XB + matrix(stats::rnorm(n2 * m), n2, m)
  C <- NULL
  alpha <- NULL
  if (n_covariates > 0) {
    C <- matrix(stats::rnorm(n2 * n_covariates), n2, n_covariates,
                dimnames = list(NULL, paste0("cov", seq_len(n_covariates))))
    if (covariate_level == "factor") {
      alpha <- matrix(stats::rnorm(n_covariates * m, 0, covariate_effect), n_covariates, m)
      F_mat <- F_mat + C %*% alpha
    } else {
      alpha <- matrix(stats::rnorm(q * n_covariates, 0, covariate_effect), q, n_covariates)
    }
  }

  Lambda <- matrix(0, q, m)
  n_on <- max(1, round(loading_density * q))
  for (l in seq_len(m)) {
    idx <- sample.int(q, n_on)
    Lambda[idx, l] <- sample(c(-1, 1), n_on, TRUE) * stats::runif(n_on, 0.5, 1.5)
  }
  mu <- numeric(q)
  mu[response_types == "binary"] <- stats::qlogis(prevalence)
  mu[response_types == "count"] <- log(count_mean / r)
  theta <- tcrossprod(F_mat, Lambda) + rep(mu, each = n2)
  if (!is.null(C) && covariate_level == "trait") theta <- theta + tcrossprod(C, alpha)
  Y <- matrix(0, n2, q)
  for (k in seq_len(q)) {
    Y[, k] <- switch(response_types[k],
      continuous = theta[, k] + stats::rnorm(n2, 0, sqrt(tau2)),
      binary = stats::rbinom(n2, 1, stats::plogis(theta[, k])),
      count = stats::rnbinom(n2, size = r, prob = 1 - pmin(stats::plogis(theta[, k]), 1 - 1e-8)),
      stop("unknown response type: ", response_types[k]))
  }
  colnames(Y) <- paste0("y", seq_len(q))
  gnames <- paste0("gene", seq_len(p))
  colnames(X_all) <- colnames(grex_gwas) <- gnames
  rownames(B) <- gnames
  list(Y = Y, response_types = response_types,
       Z_ref = Z[ref, , drop = FALSE], Z_gwas = Z[gw, , drop = FALSE],
       X_ref = X_all[ref, , drop = FALSE], snp_gene = snp_gene,
       gene_region = gene_region, snp_region = snp_region, gamma = gamma,
       grex_gwas = grex_gwas, B = B, causal = causal, Lambda = Lambda,
       F_mat = F_mat, mu = mu, covariates = C, alpha = alpha)
}
