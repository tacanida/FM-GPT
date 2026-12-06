small_sim <- function(...) {
  simulate_fmgpt(n1 = 60, n2 = 120, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                 q = 5, response_types = c("continuous", "continuous", "binary", "binary", "count"),
                 m = 1, ...)
}

test_that("input validation gives informative errors", {
  set.seed(1)
  sim <- small_sim()
  expect_error(fmgpt(sim$Y, sim$response_types[-1], X_hat = sim$grex_gwas, n_iter = 10, burnin = 5),
               "length ncol")
  expect_error(fmgpt(sim$Y, replace(sim$response_types, 1, "multinomial"), X_hat = sim$grex_gwas,
                     n_iter = 10, burnin = 5), "Unsupported")
  Yb <- sim$Y; Yb[1, 3] <- 2
  expect_error(fmgpt(Yb, sim$response_types, X_hat = sim$grex_gwas, n_iter = 10, burnin = 5), "0/1")
  Yc <- sim$Y; Yc[1, 5] <- 1.5
  expect_error(fmgpt(Yc, sim$response_types, X_hat = sim$grex_gwas, n_iter = 10, burnin = 5), "integers")
  expect_error(fmgpt(sim$Y, sim$response_types, n_iter = 10, burnin = 5), "Supply")
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, Z_ref = sim$Z_ref,
                     n_iter = 10, burnin = 5), "not both")
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 10, burnin = 10), "burnin")
  expect_error(fmgpt_priors(nu = -1), "positive")
})

test_that("plug-in fit returns well-formed draws and summaries", {
  set.seed(2)
  sim <- small_sim(n_covariates = 2)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
               n_iter = 60, burnin = 20, thin = 2)
  expect_s3_class(fit, "fmgpt")
  S <- length(seq(21, 60, by = 2))
  expect_equal(dim(fit$draws$Lambda), c(S, 5, 5))
  expect_equal(dim(fit$draws$B), c(S, 4, 5))
  expect_true(all(fit$draws$m >= 1 & fit$draws$m <= 5))
  p <- pip(fit)
  expect_named(p, colnames(sim$grex_gwas))
  expect_true(all(p >= 0 & p <= 1))
  expect_equal(dim(pip(fit, by_factor = TRUE)), c(4, 5))
  lo <- fmgpt_loadings(fit, m = 1)
  expect_equal(dim(lo$Lambda), c(5, 1))
  expect_s3_class(summary(fit), "summary.fmgpt")
  expect_output(print(fit), "FM-GPT fit")
  expect_true(all(is.na(fit$draws$tau2[, 3:5])))
  expect_true(all(!is.na(fit$draws$r[, 5])))
  expect_equal(dim(fit$draws$alpha), c(S, 2, 5))
})

test_that("results are reproducible with set.seed", {
  sim <- (function() { set.seed(3); small_sim() })()
  set.seed(10); f1 <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 40, burnin = 10)
  set.seed(10); f2 <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 40, burnin = 10)
  expect_identical(f1$draws$B, f2$draws$B)
  expect_identical(f1$draws$Lambda, f2$draws$Lambda)
})

test_that("joint mode, trait covariates and overdispersion run", {
  set.seed(4)
  sim <- small_sim(n_covariates = 1)
  fit <- fmgpt(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref, Z_gwas = sim$Z_gwas,
               snp_gene = sim$snp_gene, covariates = sim$covariates, covariate_level = "trait",
               count_overdispersion = TRUE, m_fixed = 2, n_iter = 40, burnin = 10)
  expect_equal(fit$mode, "joint")
  expect_length(fit$gamma, ncol(sim$Z_ref))
  expect_equal(dim(fit$X_hat), dim(sim$grex_gwas))
  expect_true(all(fit$draws$m == 2))
  expect_equal(dim(fit$draws$alpha)[2:3], c(5, 1))
  expect_true(all(!is.na(fit$draws$u_var[, 5])))
  expect_null(fit$draws$Omega)
})

test_that("snp_gene can be given as gene names and SNP order is restored", {
  set.seed(5)
  sim <- small_sim()
  perm <- sample(ncol(sim$Z_ref))
  w1 <- fit_grex_weights(sim$Z_ref, sim$X_ref, sim$snp_gene, sim$Z_gwas, n_iter = 200, burnin = 100)
  set.seed(5)
  w2 <- fit_grex_weights(sim$Z_ref[, perm], sim$X_ref, colnames(sim$X_ref)[sim$snp_gene[perm]],
                         sim$Z_gwas[, perm], n_iter = 200, burnin = 100)
  expect_length(w2$gamma, ncol(sim$Z_ref))
  expect_gt(cor(w1$gamma[perm], w2$gamma), 0.9)
  expect_gt(min(diag(cor(w1$X_hat, sim$grex_gwas))), 0.3)
  expect_error(fit_grex_weights(sim$Z_ref, sim$X_ref, sim$snp_gene[-1]), "one entry")
})

test_that("bfdr thresholds and legacy wrapper", {
  expect_equal(bfdr(c(0.99, 0.95, 0.6, 0.2), 0.1), 0.95)
  # the boundary claim is selected even when 1 - (1 - p) rounds above p
  expect_identical(1 - (1 - 0.05) > 0.05, TRUE)
  expect_equal(bfdr(c(rep(1, 19), 0.05), 0.1), 0.05)
  expect_true(all(bfdr_select(c(rep(1, 19), 0.05), 0.1)))
  expect_gt(bfdr(c(0.3, 0.2), 0.1), 1)
  set.seed(6)
  sim <- small_sim()
  expect_warning(fit <- FMGPT(sim$grex_gwas, sim$Y, A = 0, group = 1:4,
                              response_types = sim$response_types, epsilon = 0.1, B = 30,
                              burnin = 10), "deprecated")
  expect_s3_class(fit, "fmgpt")
  expect_warning(suppressWarnings(FMGPT(sim$grex_gwas, sim$Y, response_types = sim$response_types,
                                        epsilon = 0.1, B = 30, burnin = 10, Sigma.fit = TRUE),
                                  classes = "deprecatedWarning"), "Sigma.fit` is ignored")
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, Omega = "full"),
               "unused argument")
  expect_warning(twas_pip(fit), "deprecated")
})

test_that("gene_trait_effects is invariant to factor sign and order", {
  set.seed(7)
  sim <- small_sim()
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m_fixed = 2, n_iter = 40, burnin = 10)
  e1 <- gene_trait_effects(fit)
  flipped <- fit
  flipped$draws$Lambda[, , 1:2] <- -fit$draws$Lambda[, , 2:1]
  flipped$draws$B[, , 1:2] <- -fit$draws$B[, , 2:1]
  e2 <- gene_trait_effects(flipped)
  expect_equal(e1$mean, e2$mean)
  expect_equal(dim(e1$mean), c(4, 5))
  expect_true(all(e1$lower <= e1$upper))
})

test_that("bundled example dataset is consistent with its truth", {
  ex <- readRDS(system.file("extdata", "fmgpt_example.rds", package = "FMGPT"))
  expect_equal(dim(ex$data$Y), c(1000, 6))
  expect_equal(names(which(ex$truth$causal)), c("gene2", "gene5"))
  expect_equal(ex$truth$gene_trait, ex$truth$B %*% t(ex$truth$Lambda))
  expect_length(ex$truth$gamma, ncol(ex$data$Z_ref))
})

test_that("pg_sampler is validated, stored and both samplers run on counts", {
  sim <- (function() {
    set.seed(11)
    simulate_fmgpt(n1 = 60, n2 = 150, n_regions = 1, genes_per_region = 3, snps_per_gene = 4,
                   q = 5, m = 1, response_types = c("continuous", "binary", "count", "count", "continuous"))
  })()
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, pg_sampler = "exact"))
  for (smp in c("series", "hybrid")) {
    set.seed(1)
    fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 60, burnin = 20,
                 pg_sampler = smp)
    expect_identical(fit$settings$pg_sampler, smp)
    expect_true(all(is.finite(fit$draws$r[, 3:4])) && all(fit$draws$r[, 3:4] > 0))
    expect_true(all(is.finite(fit$draws$mu)))
  }
})

test_that("gene_update is validated, stored, kept by fmgpt_extend and stores RB PIPs", {
  sim <- (function() {
    set.seed(12)
    simulate_fmgpt(n1 = 60, n2 = 150, n_regions = 1, genes_per_region = 4, snps_per_gene = 4,
                   q = 5, m = 1)
  })()
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, gene_update = "exact"))
  set.seed(1)
  fit0 <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 40, burnin = 10)
  expect_identical(fit0$settings$gene_update, "collapsed")
  set.seed(1)
  fitc <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 40, burnin = 10,
                gene_update = "conditional")
  expect_identical(fitc$settings$gene_update, "conditional")
  expect_null(fitc$draws$pip_rb)
  extc <- fmgpt_extend(fitc, 5, Y = sim$Y, X_hat = sim$grex_gwas)
  expect_null(extc$draws$pip_rb)
  # fits made before gene_update existed continue with the conditional update
  old <- fitc
  old$settings$gene_update <- NULL
  set.seed(3); a <- fmgpt_extend(old, 5, Y = sim$Y, X_hat = sim$grex_gwas)
  set.seed(3); b <- fmgpt_extend(fitc, 5, Y = sim$Y, X_hat = sim$grex_gwas)
  expect_identical(a$draws$B, b$draws$B)
  set.seed(1)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 40, burnin = 10)
  expect_identical(fit$settings$gene_update, "collapsed")
  expect_equal(dim(fit$draws$pip_rb), c(30L, 4L))
  expect_identical(colnames(fit$draws$pip_rb), fit$gene_names)
  expect_true(all(fit$draws$pip_rb >= 0 & fit$draws$pip_rb <= 1))
  ext <- fmgpt_extend(fit, 20, Y = sim$Y, X_hat = sim$grex_gwas)
  expect_equal(nrow(ext$draws$pip_rb), 50L)
  expect_true(all(is.finite(ext$draws$pip_rb)))
  # extend(30 -> 50) continues the collapsed chain exactly
  set.seed(1)
  full <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 60, burnin = 10)
  expect_equal(ext$draws$pip_rb, full$draws$pip_rb)
})
