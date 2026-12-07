chain_fit <- function(sim, n_chains = 3, cores = 1, seed = 8, ...) {
  set.seed(seed)
  suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                         covariates = sim$covariates, n_iter = 50, burnin = 20,
                         n_chains = n_chains, cores = cores, ...))
}

test_that("n_chains = 1 is unchanged and leaves no chain bookkeeping", {
  sim <- ref_case_data()
  set.seed(2024)
  a <- suppressWarnings(ref_cases$plugin(sim, n_chains = 1))
  ref <- readRDS(test_path("ref-draws-collapsed.rds"))$plugin
  skip_on_cran()
  for (el in names(ref)) expect_identical(a$draws[[el]], ref[[el]], label = el)
  expect_null(a$draws$chain)
  expect_false(inherits(a$state, "fmgpt_states"))
})

test_that("chains are stacked, reproducible, independent of cores, and restore the RNG", {
  sim <- ref_case_data()
  f1 <- chain_fit(sim, cores = 1)
  expect_equal(f1$settings$n_chains, 3L)
  S <- length(seq(21, 50))
  expect_equal(f1$draws$chain, rep(1:3, each = S))
  expect_equal(dim(f1$draws$B), c(3 * S, 4, 5))
  expect_s3_class(f1$state, "fmgpt_states")
  expect_length(f1$state, 3)
  # chains differ from each other
  expect_false(identical(f1$draws$B[1:S, , ], f1$draws$B[S + 1:S, , ]))
  f1b <- chain_fit(sim, cores = 1)
  expect_identical(f1$draws, f1b$draws)
  skip_on_os("windows")
  skip_on_cran()
  f2 <- chain_fit(sim, cores = 2)
  expect_identical(f1$draws, f2$draws)
  # the session's generator kind is restored, its stream advanced by one draw
  set.seed(8); kind <- RNGkind(); sample.int(.Machine$integer.max, 1); after <- runif(1)
  f3 <- chain_fit(sim, cores = 2)
  expect_identical(RNGkind(), kind)
  set.seed(8); invisible(chain_fit(sim, cores = 1)); expect_identical(runif(1), after)
})

test_that("pooled summaries are draw-weighted means of the chains", {
  sim <- ref_case_data()
  fit <- chain_fit(sim)
  ch <- fit$draws$chain
  per <- sapply(1:3, function(c) {
    sub <- fit
    sub$draws <- FMGPT:::subset_draws(fit$draws, which(ch == c))
    sub$draws$chain <- NULL
    pip(sub)
  })
  expect_equal(pip(fit), rowMeans(per))
  cv <- convergence(fit)
  expect_s3_class(cv, "fmgpt_convergence")
  expect_equal(unname(as.matrix(cv$genes[match(fit$gene_names, cv$genes$gene),
                                          paste0("pip_chain", 1:3)])), unname(per))
  expect_equal(cv$threshold, bfdr(pip(fit), 0.1))
  thr <- cv$threshold
  expect_equal(cv$genes$unstable, unname(apply(per[match(cv$genes$gene, fit$gene_names), ], 1,
                                        function(x) min(x) < thr && max(x) >= thr)))
  # split R-hat is at least sqrt((n - 1) / n) for halves of n = 15 draws
  expect_true(all(cv$parameters$rhat >= sqrt(14 / 15) - 1e-8 | is.na(cv$parameters$rhat)))
  expect_true(all(c("BL[gene1,y1]", "communality[y1]", "mu[y4]", "tau2[y1]", "r[y4]", "s2", "m")
                  %in% cv$parameters$parameter))
  expect_false(any(grepl("^Lambda|^B\\[", cv$parameters$parameter)))
  expect_output(print(cv), "R-hat")
  sm <- summary(fit)
  expect_equal(sm$n_chains, 3L)
  expect_true(all(c("chain_range", "unstable") %in% names(sm$genes)))
  expect_output(print(sm), "Unstable genes")
  expect_output(print(fit), "3 chains")
  expect_warning(pip(fit, by_factor = TRUE), "not comparable")
  expect_warning(fmgpt_loadings(fit, m = 1), "not comparable")
  # a list of fits is still read as regions, also with multi-chain elements
  expect_length(pip(list(fit, fit)), 8)
  # single-chain convergence compares halves
  set.seed(3)
  one <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 50,
                                burnin = 10))
  c1 <- convergence(one)
  expect_true(all(c("pip_half1", "pip_half2") %in% names(c1$genes)))
  expect_equal(c1$n_chains, 1L)
})

test_that("rank-normalized R-hat and bulk ESS match the posterior package", {
  set.seed(1)
  x <- matrix(cumsum(rnorm(603)) / 10 + rnorm(603), 201, 3) + rep(c(0, 0.3, -0.2), each = 201)
  y <- matrix(arima.sim(list(ar = 0.8), 800), 200, 4)
  if (requireNamespace("posterior", quietly = TRUE)) {
    expect_equal(FMGPT:::rhat_rank(x), posterior::rhat(x), tolerance = 1e-12)
    expect_equal(FMGPT:::ess_bulk(x), posterior::ess_bulk(x), tolerance = 1e-10)
    expect_equal(FMGPT:::rhat_rank(y), posterior::rhat(y), tolerance = 1e-12)
    expect_equal(FMGPT:::ess_bulk(y), posterior::ess_bulk(y), tolerance = 1e-10)
  }
  # stored reference values (posterior 1.7.1), for systems without posterior
  expect_equal(FMGPT:::rhat_rank(x), 1.1121727824, tolerance = 1e-8)
  expect_equal(FMGPT:::ess_bulk(x), 19.84858285, tolerance = 1e-8)
  expect_true(is.na(FMGPT:::rhat_rank(matrix(1, 10, 2))))
  expect_equal(FMGPT:::rhat_basic(matrix(c(1:10, 1:10), 10)), sqrt(0.9))
})

test_that("multi-chain fits extend every chain and plots draw one line per chain", {
  sim <- ref_case_data()
  long <- (function() { set.seed(8)
    suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                           covariates = sim$covariates, n_iter = 70, burnin = 20, n_chains = 2)) })()
  short <- chain_fit(sim, n_chains = 2)
  ext <- suppressWarnings(fmgpt_extend(short, 20, Y = sim$Y, X_hat = sim$grex_gwas,
                                       covariates = sim$covariates))
  expect_identical(ext$draws, long$draws)
  expect_s3_class(ext$state, "fmgpt_states")
  cur <- suppressWarnings(fmgpt_extend(short, 20, Y = sim$Y, X_hat = sim$grex_gwas,
                                       covariates = sim$covariates, rng = "current"))
  expect_equal(cur$draws$chain, rep(1:2, each = 50))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  run <- plot_running_pip(ext, genes = 1:2)
  expect_equal(dim(run), c(50, 4, 2))
  expect_equal(rowMeans(run[50, , ]), pip(ext))
  tr <- plot_trace(ext, which = c("m", "s2", "effects"))
  expect_length(tr$s2, 100)
})
