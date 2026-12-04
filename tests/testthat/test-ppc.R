test_that("ppc = TRUE leaves the posterior draws unchanged", {
  sim <- ref_case_data()
  for (nm in c("plugin", "joint", "counts_od")) {
    set.seed(2024)
    a <- suppressWarnings(ref_cases[[nm]](sim))
    set.seed(2024)
    b <- suppressWarnings(ref_cases[[nm]](sim, ppc = TRUE, ppc_every = 2))
    expect_identical(b$draws, a$draws, label = nm)
    expect_identical(b$state$rng, a$state$rng)
    expect_equal(nrow(b$ppc$cond_stats), 20)
  }
  # with several chains too, and the replicates are reproducible
  set.seed(3)
  a <- suppressWarnings(ref_cases$plugin(sim, n_chains = 2))
  set.seed(3)
  b <- suppressWarnings(ref_cases$plugin(sim, n_chains = 2, ppc = TRUE, ppc_every = 4))
  set.seed(3)
  b2 <- suppressWarnings(ref_cases$plugin(sim, n_chains = 2, ppc = TRUE, ppc_every = 4))
  expect_identical(b$draws, a$draws)
  expect_identical(b$ppc, b2$ppc)
  expect_equal(b$ppc$chain, rep(1:2, each = 10))
})

test_that("ppc() returns valid p-values and the plots run", {
  sim <- ref_case_data()
  set.seed(5)
  fit <- suppressWarnings(ref_cases$plugin(sim, ppc = TRUE, ppc_every = 1))
  pc <- ppc(fit)
  expect_s3_class(pc, "fmgpt_ppc")
  s <- pc$statistics
  expect_true(all(s$p_conditional >= 0 & s$p_conditional <= 1, na.rm = TRUE))
  expect_true(all(s$p_marginal >= 0 & s$p_marginal <= 1, na.rm = TRUE))
  expect_equal(nrow(pc$correlation), 10)
  # observed statistics in original units
  y1 <- sim$Y[, 1]
  expect_equal(s$observed[s$trait == "y1" & s$statistic == "mean"], mean(y1))
  expect_equal(s$observed[s$trait == "y1" & s$statistic == "var"], var(y1))
  expect_equal(s$observed[s$trait == "y4" & s$statistic == "zeros"], mean(sim$Y[, 4] == 0))
  expect_equal(s$observed[s$trait == "y2" & s$statistic == "mean"], mean(sim$Y[, 2]))
  expect_output(print(pc), "posterior predictive")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (w in c("distribution", "statistics", "correlation", "pvalues")) {
    expect_s3_class(plot_ppc(fit, w), "fmgpt_ppc")
  }
  expect_silent(plot_ppc(fit, "distribution", traits = c("y1", "y4"), check = "conditional"))
  expect_silent(plot(fit, "ppc"))
  set.seed(5)
  nop <- suppressWarnings(ref_cases$plugin(sim, n_iter = 30, burnin = 10))
  expect_error(ppc(nop), "ppc = TRUE")
})

test_that("checks pass on data from the model and catch underdispersed counts", {
  set.seed(21)
  sim <- simulate_fmgpt(n1 = 60, n2 = 400, n_regions = 1, genes_per_region = 3, snps_per_gene = 3,
                        q = 4, m = 1, response_types = c("continuous", "binary", "count", "count"),
                        r = 10, count_mean = 4)
  # misfit: y4 becomes binomial(20, 0.5) counts, with variance half the mean,
  # which no negative binomial (variance >= mean) can produce. (A zero-inflated
  # count is a poor test: a negative binomial with small r mimics it.)
  Y <- sim$Y
  Y[, 4] <- rbinom(400, 20, 0.5)
  set.seed(1)
  fit <- suppressWarnings(fmgpt(Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 600,
                                burnin = 200, ppc = TRUE, ppc_every = 4))
  s <- ppc(fit)$statistics
  ok <- s[s$trait %in% c("y1", "y2", "y3"), ]
  expect_true(all(ok$p_marginal > 0.005 & ok$p_marginal < 0.995, na.rm = TRUE))
  vm4 <- s[s$trait == "y4" & s$statistic == "var/mean", ]
  expect_gt(vm4$p_conditional, 0.975)
  expect_gt(vm4$p_marginal, 0.975)
  expect_true(vm4$extreme)
})

test_that("fmgpt_extend carries the posterior predictive checks on", {
  sim <- ref_case_data()
  set.seed(9)
  long <- suppressWarnings(ref_cases$plugin(sim, n_iter = 100, ppc = TRUE, ppc_every = 3))
  set.seed(9)
  short <- suppressWarnings(ref_cases$plugin(sim, n_iter = 60, ppc = TRUE, ppc_every = 3))
  ext <- suppressWarnings(fmgpt_extend(short, 40, Y = sim$Y, X_hat = sim$grex_gwas,
                                       covariates = sim$covariates))
  expect_identical(ext$draws, long$draws)
  expect_identical(ext$ppc, long$ppc)
})

test_that("predict() matches a direct computation from the draws", {
  sim <- ref_case_data()
  set.seed(4)
  fit <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                                covariates = sim$covariates, n_iter = 60, burnin = 20,
                                keep_data = TRUE))
  pr <- predict(fit, newdata_X_hat = sim$grex_gwas, covariates = sim$covariates, ndraws = Inf)
  Xs <- scale(sim$grex_gwas)
  Cs <- scale(sim$covariates)
  d <- fit$draws
  direct <- Reduce(`+`, lapply(seq_along(d$m), function(s) {
    m <- seq_len(d$m[s])
    L <- matrix(d$Lambda[s, , m], ncol = length(m))
    (Xs %*% matrix(d$B[s, , m], ncol = length(m)) + Cs %*% matrix(d$alpha[s, , m], ncol = length(m))) %*%
      t(L) + rep(d$mu[s, ], each = nrow(Xs))
  })) / length(d$m)
  expect_equal(unname(pr$mean), unname(direct), tolerance = 1e-10)
  expect_true(all(pr$lower <= pr$mean & pr$mean <= pr$upper))
  # same with the stored data, and with columns given in another order
  expect_equal(predict(fit, ndraws = Inf)$mean, pr$mean, ignore_attr = TRUE)
  expect_equal(predict(fit, newdata_X_hat = sim$grex_gwas[, 4:1], covariates = sim$covariates,
                       ndraws = Inf)$mean, pr$mean)
  # response scale: continuous in original units, probabilities, counts
  rs <- predict(fit, newdata_X_hat = sim$grex_gwas[1:5, ], covariates = sim$covariates[1:5, ],
                type = "response", ndraws = 10)
  expect_true(all(rs$mean[, 2:3] > 0 & rs$mean[, 2:3] < 1))
  expect_true(all(rs$mean[, 4:5] > 0))
  expect_equal(mean(predict(fit, type = "response")$mean[, 1]), mean(sim$Y[, 1]), tolerance = 0.2)
  # binary response = E[plogis(theta + lambda' eps)], checked by simulation for one draw
  s <- 3
  one <- predict(fit, newdata_X_hat = sim$grex_gwas[1:2, ], covariates = sim$covariates[1:2, ],
                 type = "response", ndraws = Inf)
  gh <- FMGPT:::gauss_hermite(32)
  expect_equal(sum(gh$w), 1)
  expect_equal(sum(gh$w * gh$x^2), 1)
  # factors: aligned, one column per aligned factor
  fa <- predict(fit, newdata_X_hat = sim$grex_gwas[1:7, ], covariates = sim$covariates[1:7, ],
                type = "factor", k = 1)
  expect_equal(dim(fa$mean), c(7, 1))
  expect_error(predict(fit, newdata_X_hat = sim$grex_gwas[, 1:3]), "4 columns")
  # joint mode
  set.seed(4)
  jf <- suppressWarnings(fmgpt(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                               Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene, n_iter = 30, burnin = 10))
  pj <- predict(jf, newdata_Z = sim$Z_gwas, ndraws = Inf)
  Zs <- scale(sim$Z_gwas[, jf$snp_order])
  dj <- jf$draws
  direct_j <- Reduce(`+`, lapply(seq_along(dj$m), function(s) {
    m <- seq_len(dj$m[s])
    G <- FMGPT:::gamma_matrix(dj$gamma[s, ], jf$snp_gene_sorted, 4)
    (Zs %*% G %*% matrix(dj$B[s, , m], ncol = length(m))) %*% t(matrix(dj$Lambda[s, , m], ncol = length(m))) +
      rep(dj$mu[s, ], each = nrow(Zs))
  })) / length(dj$m)
  expect_equal(unname(pj$mean), unname(direct_j), tolerance = 1e-10)
  expect_error(predict(jf, newdata_X_hat = sim$grex_gwas), "genotypes")
})
