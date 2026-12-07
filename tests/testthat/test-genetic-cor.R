# Regional h2 through GReX and genetic correlations (genetic_cor()).

gc_fit <- function() {
  set.seed(21)
  sim <- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 5, m = 2, n_causal_per_region = 2, h2_factor = 0.2,
                        response_types = c("continuous", "continuous", "binary", "continuous", "binary"))
  set.seed(1)
  suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 120, burnin = 40))
}

test_that("genetic_cor matches a hand computation of one draw", {
  fit <- gc_fit()
  gc <- genetic_cor(fit)
  s <- 7
  m <- fit$draws$m[s]
  L <- matrix(fit$draws$Lambda[s, , seq_len(m)], 5)
  B <- matrix(fit$draws$B[s, , seq_len(m)], 4)
  beta <- B %*% t(L)
  G <- t(beta) %*% fit$grex_cor %*% beta
  Tt <- G + L %*% t(L)
  v <- (1 - fit$draws$communality[s, ]) * fit$draws$latent_sd[s, ]^2
  V <- diag(Tt) + v
  expect_equal(unname(gc$draws$h2[s, ]), unname(diag(G) / V))
  expect_equal(unname(gc$draws$G[s, , ]), unname(G))
  R <- G / sqrt(outer(diag(G), diag(G)))
  ok <- outer(diag(G), diag(G)) > 0
  expect_equal(unname(gc$draws$rg[s, , ][ok]), pmin(pmax(R[ok], -1), 1))
  lc <- Tt / sqrt(outer(V, V)); diag(lc) <- 1
  expect_equal(unname(gc$draws$latent_cor[s, , ]), unname(lc))
  expect_equal(dim(gc$h2_gene), c(4L, 5L))
  expect_equal(gc$h2$mean, unname(colMeans(gc$draws$h2)))
})

test_that("genetic_cor is invariant to rotations of the factors", {
  fit <- gc_fit()
  rot <- fit
  for (s in seq_along(fit$draws$m)) {
    m <- fit$draws$m[s]
    R <- qr.Q(qr(matrix(rnorm(m * m), m)))
    ms <- seq_len(m)
    rot$draws$Lambda[s, , ms] <- matrix(fit$draws$Lambda[s, , ms], 5) %*% R
    rot$draws$B[s, , ms] <- matrix(fit$draws$B[s, , ms], 4) %*% R
  }
  a <- genetic_cor(fit)
  b <- genetic_cor(rot)
  expect_equal(a$draws$G, b$draws$G, tolerance = 1e-10)
  expect_equal(a$draws$latent_cor, b$draws$latent_cor, tolerance = 1e-10)
  expect_equal(a$h2$mean, b$h2$mean, tolerance = 1e-10)
})

test_that("a list of regions adds genetic covariances and pairs draws", {
  fit <- gc_fit()
  one <- genetic_cor(fit)
  two <- genetic_cor(list(a = fit, b = fit))
  expect_equal(two$n_regions, 2L)
  expect_identical(two$region_names, c("a", "b"))
  expect_equal(two$draws$G, 2 * one$draws$G)
  expect_equal(two$draws$h2, 2 * one$draws$h2)
  expect_equal(two$draws$rg, one$draws$rg)
  expect_null(two$h2_gene)
  # unequal numbers of draws: thinned to the smaller
  short <- fit
  short$draws <- FMGPT:::subset_draws(fit$draws, 1:30)
  expect_equal(dim(genetic_cor(list(fit, short))$draws$h2), c(30L, 5L))
  other <- fit
  other$phenotype_names <- rev(fit$phenotype_names)
  expect_error(genetic_cor(list(fit, other)), "same phenotypes")
  old <- fit
  old$draws$latent_sd <- NULL
  expect_error(genetic_cor(old), "latent SD")
})

test_that("genetic_cor prints and plots", {
  fit <- gc_fit()
  gc <- genetic_cor(fit)
  expect_output(print(gc), "Genetic correlation")
  expect_type(gc$h2$negligible, "logical")
  expect_equal(gc$h2$negligible, gc$h2$mean < 0.05 * max(gc$h2$mean))
  expect_true(all(genetic_cor(fit, h2_rel_min = 1)$h2$negligible == (gc$h2$mean < max(gc$h2$mean))))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot_genetic_cor(fit), "fmgpt_genetic_cor")
  expect_s3_class(plot(gc, traits = 1:3, which = c("rg", "h2")), "fmgpt_genetic_cor")
  expect_error(plot_genetic_cor(gc, traits = "nope"), "Unknown")
})
