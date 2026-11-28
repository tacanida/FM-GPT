plot_fit <- function(covariate_level = "factor", seed = 11) {
  set.seed(seed)
  sim <- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 5, response_types = c("continuous", "continuous", "binary", "binary", "count"),
                        m = 2, n_covariates = 2, covariate_level = covariate_level)
  fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
        covariate_level = covariate_level, n_iter = 200, burnin = 100)
}

random_rotation <- function(m) qr.Q(qr(matrix(rnorm(m * m), m)))

test_that("align_factors is invariant to rotating every draw", {
  fit <- plot_fit()
  rot <- fit
  set.seed(3)
  for (s in seq_along(fit$draws$m)) {
    ms <- seq_len(fit$draws$m[s])
    Q <- random_rotation(length(ms))
    rot$draws$Lambda[s, , ms] <- matrix(fit$draws$Lambda[s, , ms], ncol = length(ms)) %*% Q
    rot$draws$B[s, , ms] <- matrix(fit$draws$B[s, , ms], ncol = length(ms)) %*% Q
    rot$draws$alpha[s, , ms] <- matrix(fit$draws$alpha[s, , ms], ncol = length(ms)) %*% Q
  }
  a1 <- align_factors(fit, k = 2)
  a2 <- align_factors(rot, k = 2)
  expect_s3_class(a1, "fmgpt_factors")
  expect_equal(a1$Lambda$mean, a2$Lambda$mean, tolerance = 1e-8)
  expect_equal(a1$B$mean, a2$B$mean, tolerance = 1e-8)
  expect_equal(a1$alpha$upper, a2$alpha$upper, tolerance = 1e-8)
  expect_equal(dim(a1$draws$Lambda), c(length(fit$draws$m), 5, 2))
  expect_equal(dimnames(a1$B$mean), list(fit$gene_names, c("F1", "F2")))
  expect_true(all(colSums(a1$reference) > 0))
  expect_true(all(a1$share > 0 & a1$share <= 1))
  # With k = full rank of every draw, aligned B Lambda' reproduces B Lambda' exactly
  if (all(fit$draws$m == max(fit$draws$m))) {
    ak <- align_factors(fit, k = max(fit$draws$m))
    s <- 1
    expect_equal(ak$draws$B[s, , ] %*% t(ak$draws$Lambda[s, , ]),
                 fit$draws$B[s, , ] %*% t(fit$draws$Lambda[s, , ]), tolerance = 1e-8)
  }
})

test_that("covariate_trait_effects matches a direct computation", {
  fit <- plot_fit()
  ce <- covariate_trait_effects(fit)
  expect_equal(dim(ce$mean), c(2, 5))
  expect_equal(rownames(ce$mean), fit$covariate_names)
  all_draws <- sapply(seq_along(fit$draws$m), function(i) {
    mi <- seq_len(fit$draws$m[i])
    (matrix(fit$draws$alpha[i, , mi], 2) %*% t(matrix(fit$draws$Lambda[i, , mi], 5)))[2, 3]
  })
  expect_equal(ce$mean[2, 3], mean(all_draws))
  expect_true(all(ce$lower <= ce$mean & ce$mean <= ce$upper))

  fit_t <- plot_fit("trait")
  ct <- covariate_trait_effects(fit_t)
  expect_equal(ct$mean, t(apply(fit_t$draws$alpha, c(2, 3), mean)), ignore_attr = TRUE)
  expect_error(align_factors(fit_t)$alpha$mean, NA)
  expect_null(align_factors(fit_t)$alpha)
})

test_that("plotting functions run and return their data", {
  fit <- plot_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  tr <- plot_trace(fit, effects = c("gene1:y1", "gene2:y3"))
  expect_true(all(c("m", "s2", "effect:gene1:y1", "running_pip") %in% names(tr)))
  expect_equal(tr[["effect:gene1:y1"]], {
    sapply(seq_along(fit$draws$m), function(s) {
      ms <- seq_len(fit$draws$m[s])
      sum(fit$draws$B[s, "gene1", ms] * fit$draws$Lambda[s, "y1", ms])
    })
  })
  run <- plot_running_pip(fit, genes = 1:2)
  expect_equal(run[nrow(run), ], pip(fit))
  pp <- plot_pip(fit)
  expect_equal(pp$pip, unname(pip(fit)))
  pf <- plot_factors(fit)
  expect_equal(sum(pf$m), length(fit$draws$m))
  expect_equal(sum(pf$variance), 1)
  pe <- plot_effects(fit, genes = c("gene2", "gene4"), traits = 1:3)
  expect_equal(dim(pe$mean), c(2, 3))
  expect_equal(dim(plot_effects(fit, "covariate")$mean), c(2, 5))
  af <- plot_loadings(fit, k = 2)
  expect_equal(af$k, 2L)
  pa <- plot_paths(fit, genes = fit$gene_names, aligned = af, hide_nonsignificant = FALSE,
                   covariates = TRUE)
  expect_named(pa, c("gene_factor", "factor_trait", "covariate_factor"))
  expect_equal(nrow(pa$gene_factor), 4 * 2)
  pb <- plot_paths(fit, genes = fit$gene_names, aligned = af)
  expect_true(all(!pb$gene_factor$drawn | pb$gene_factor$significant))
  expect_silent(plot(fit, "factors"))
  expect_error(plot_paths(fit, genes = "nope"), "Unknown genes")
  expect_error(plot_trace(fit, which = "bogus"), "Unknown")
  expect_error(plot_effects(fit, traits = "nope"), "Unknown phenotypes")
})
