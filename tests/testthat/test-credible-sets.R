# A fake fit whose draws give chosen inclusion patterns: Z is S x p (0/1).
fake_fit <- function(Z, grex_cor = diag(ncol(Z)), q = 2) {
  S <- nrow(Z)
  p <- ncol(Z)
  B <- array(NA_real_, c(S, p, 2))
  B[, , 1] <- Z * 0.5
  L <- array(NA_real_, c(S, q, 2))
  L[, , 1] <- 1
  gn <- paste0("g", seq_len(p))
  dimnames(grex_cor) <- list(gn, gn)
  structure(list(draws = list(B = B, Lambda = L, Lambda_std = L * 0.5, m = rep(1L, S)),
                 gene_names = gn,
                 phenotype_names = paste0("y", seq_len(q)), grex_cor = grex_cor),
            class = "fmgpt")
}

test_that("two substituting genes form one set of coverage 1", {
  S <- 200
  Z <- cbind(rep(0:1, S / 2), rep(1:0, S / 2), rbinom(S, 1, 0.05))
  R <- matrix(c(1, 0.9, 0, 0.9, 1, 0, 0, 0, 1), 3)
  fit <- fake_fit(Z, R)
  expect_equal(unname(pip(fit)[1:2]), c(0.5, 0.5))
  cs <- credible_sets(fit)
  expect_s3_class(cs, "fmgpt_credible_sets")
  expect_equal(nrow(cs$sets), 1)
  expect_setequal(cs$members$CS1, c("g1", "g2"))
  expect_equal(cs$sets$coverage, 1)
  expect_equal(cs$sets$size, 2)
  expect_equal(cs$sets$purity_min, 0.9)
  expect_equal(dim(cs$effects), c(1, 2))
  # with a purity requirement above their correlation they cannot be grouped
  expect_equal(nrow(credible_sets(fit, min_purity = 0.95)$sets), 0)
  co <- coinclusion(fit)
  expect_equal(diag(co$joint), pip(fit))
  expect_equal(co$phi[1, 2], -1)
  expect_equal(co$joint[1, 2], 0)
  expect_output(print(cs), "CS1")
})

test_that("credible sets are disjoint, reach coverage and respect purity", {
  set.seed(4)
  S <- 400
  p <- 8
  R <- 0.2 + 0.8 * diag(p)
  R[1:3, 1:3] <- 0.85; R[5:6, 5:6] <- 0.7; diag(R) <- 1
  k <- sample(1:3, S, TRUE, prob = c(0.4, 0.35, 0.25))     # one of genes 1-3 causal
  Z <- matrix(0, S, p)
  Z[cbind(seq_len(S), k)] <- 1
  Z[, 4] <- rbinom(S, 1, 0.97)                              # a clear singleton
  Z[, 5] <- rbinom(S, 1, 0.5); Z[, 6] <- ifelse(Z[, 5] == 1, rbinom(S, 1, 0.1), rbinom(S, 1, 0.92))
  Z[, 7:8] <- rbinom(2 * S, 1, 0.1)
  fit <- fake_fit(Z, R)
  for (cov in c(0.8, 0.9, 0.95)) {
    cs <- credible_sets(fit, coverage = cov)
    expect_true(all(cs$sets$coverage >= cov))
    expect_true(all(cs$sets$purity_min >= 0.5))
    all_genes <- unlist(cs$members)
    expect_false(anyDuplicated(all_genes) > 0)
    for (m in cs$members) {
      idx <- match(m, fit$gene_names)
      expect_equal(cs$sets$coverage[match(m[1], cs$sets$top_gene)], mean(apply(Z[, idx, drop = FALSE], 1, max)))
    }
  }
  cs <- credible_sets(fit, coverage = 0.95)
  expect_true(list(c("g4")) %in% unname(cs$members))
  expect_true(any(vapply(cs$members, function(m) setequal(m, c("g1", "g2", "g3")), TRUE)))
  # list of regions: sets never cross regions
  cl <- credible_sets(list(r1 = fit, r2 = fit))
  expect_equal(nrow(cl$sets), 2 * nrow(cs$sets))
  expect_equal(cl$sets$region, rep(c("r1", "r2"), each = nrow(cs$sets)))
  expect_error(credible_sets(fit, coverage = 1.2), "coverage")
  nogc <- fit
  nogc$grex_cor <- NULL
  expect_error(credible_sets(nogc), "grex_cor")
  expect_equal(credible_sets(nogc, grex_cor = R)$sets, cs$sets)
})

test_that("real fits store the GReX correlation; summary and plot_pip show sets", {
  set.seed(12)
  sim <- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 4, m = 1, rho_between = 0.7, h2_factor = 0.3)
  fit <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                                n_iter = 80, burnin = 30, n_chains = 2))
  expect_equal(fit$grex_cor, cor(sim$grex_gwas), ignore_attr = TRUE)
  co <- coinclusion(fit)
  expect_equal(diag(co$joint), pip(fit))
  sm <- summary(fit, coverage = 0.5)
  expect_s3_class(sm$credible_sets, "fmgpt_credible_sets")
  expect_true("credible_set" %in% names(sm$genes))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  pp <- plot_pip(fit, sets = TRUE, coverage = 0.5)
  cs <- credible_sets(fit, coverage = 0.5)
  for (nm in names(cs$members)) expect_true(all(pp$credible_set[pp$gene %in% cs$members[[nm]]] == nm))
  jf <- suppressWarnings(fmgpt(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                               Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene, n_iter = 30, burnin = 10))
  expect_equal(jf$grex_cor, suppressWarnings(cor(jf$X_hat)), ignore_attr = TRUE)
})
