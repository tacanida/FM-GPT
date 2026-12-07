# pip(factors = "active"): inclusion counted only on factors that carry signal.

ap_sim <- function() {
  set.seed(31)
  simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 5, snps_per_gene = 3,
                 q = 6, m = 2, n_causal_per_region = 2, h2_factor = 0.2,
                 response_types = c("continuous", "continuous", "binary", "continuous", "binary",
                                    "continuous"))
}
ap_fit <- function(sim, ...) {
  set.seed(2)
  suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 150,
                         burnin = 50, ...))
}

test_that("active factors follow the adaptation rule and restrict inclusion", {
  sim <- ap_sim()
  fit <- ap_fit(sim)
  act <- FMGPT:::active_factor_draws(fit)
  dr <- fit$draws
  for (s in c(1, 40, 100)) {
    m <- dr$m[s]
    L <- matrix(dr$Lambda_std[s, , seq_len(m)], 6)
    expect_identical(act[s, seq_len(m)], unname(colSums(abs(L) >= 0.1) >= 2))
    expect_false(any(act[s, -seq_len(m)]))
    B <- matrix(dr$B[s, , seq_len(m)], 5)
    expect_identical(unname(FMGPT:::inclusion_draws(fit, "active")[s, ]),
                     unname(rowSums(B[, act[s, seq_len(m)], drop = FALSE] != 0) > 0))
  }
  pa <- pip(fit, factors = "active")
  expect_named(pa, fit$gene_names)
  expect_true(all(pa <= pip(fit) + 1e-12))
  expect_identical(pip(fit), pip(fit, factors = "all"))
  bf <- pip(fit, by_factor = TRUE, factors = "active")
  expect_true(all(bf <= pip(fit, by_factor = TRUE) + 1e-12, na.rm = TRUE))
  expect_equal(pip(list(a = fit, b = fit), factors = "active"), c(setNames(pa, paste0("a.", names(pa))),
                                                                   setNames(pa, paste0("b.", names(pa)))))
  # with raw truncation the raw loadings decide
  raw <- fit
  raw$settings$truncation <- "raw"
  L <- raw$draws$Lambda
  expect_identical(FMGPT:::active_factor_draws(raw),
                   apply(!is.na(L) & abs(L) >= 0.1, c(1, 3), sum) >= 2)
})

test_that("active factors under spike-and-slab and CUSP", {
  sim <- ap_sim()
  ss <- ap_fit(sim, loading_prior = "spike_slab", column_prior = "mgp")
  L <- ss$draws$Lambda
  expect_identical(FMGPT:::active_factor_draws(ss), apply(!is.na(L) & L != 0, c(1, 3), sum) >= 2)
  cu <- ap_fit(sim, loading_prior = "spike_slab", column_prior = "cusp")
  expect_identical(FMGPT:::active_factor_draws(cu), !is.na(cu$draws$active) & cu$draws$active)
  expect_true(all(pip(cu, factors = "active") <= pip(cu) + 1e-12))
})
