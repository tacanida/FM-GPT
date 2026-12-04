test_that("extending a run reproduces a single longer run exactly", {
  sim <- ref_case_data()
  for (nm in names(ref_cases)) {
    f <- ref_cases[[nm]]
    thin <- if (nm == "thinned") 3 else 1
    set.seed(77)
    long <- suppressWarnings(f(sim, n_iter = 100, burnin = 20, thin = thin))
    set.seed(77)
    short <- suppressWarnings(f(sim, n_iter = 60, burnin = 20, thin = thin))
    joint <- nm == "joint"
    args <- list(short, 40, Y = sim$Y)
    if (joint) {
      args <- c(args, list(Z_ref = sim$Z_ref, X_ref = sim$X_ref, Z_gwas = sim$Z_gwas,
                           snp_gene = sim$snp_gene))
    } else {
      args$X_hat <- sim$grex_gwas
    }
    if (nm %in% c("plugin", "joint")) args$covariates <- sim$covariates
    set.seed(1)   # must not matter with rng = "continue"
    ext <- suppressWarnings(do.call(fmgpt_extend, args))
    expect_identical(names(ext$draws), names(long$draws), label = nm)
    for (el in names(long$draws)) {
      expect_identical(ext$draws[[el]], long$draws[[el]], label = paste0(nm, "$", el))
    }
    expect_identical(ext$state$rng, long$state$rng)
    expect_equal(ext$settings$n_iter, 100)
    if (joint) {
      expect_equal(ext$gamma, long$gamma)
      expect_equal(ext$X_hat, long$X_hat)
    }
  }
})

test_that("thinning schedule continues; discard_old and keep_data work", {
  sim <- ref_case_data()
  set.seed(5)
  long <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                                 n_iter = 101, burnin = 10, thin = 4))
  set.seed(5)
  short <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                                  n_iter = 57, burnin = 10, thin = 4, keep_data = TRUE))
  expect_false(is.null(short[["data"]]))
  ext <- suppressWarnings(fmgpt_extend(short, 44))      # data taken from the fit
  expect_identical(ext$draws$B, long$draws$B)
  expect_identical(ext$draws$m, long$draws$m)
  d <- suppressWarnings(fmgpt_extend(short, 44, discard_old = TRUE))
  n_short <- length(short$draws$m)
  expect_identical(d$draws$B, long$draws$B[-seq_len(n_short), , , drop = FALSE])
  expect_equal(d$settings$burnin, 57)
  # a different thin on the extension
  t2 <- suppressWarnings(fmgpt_extend(short, 20, thin = 10))
  expect_equal(length(t2$draws$m), n_short + 2)
})

test_that("extend checks its data and rng arguments", {
  sim <- ref_case_data()
  set.seed(6)
  fit <- suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
                                n_iter = 30, burnin = 10))
  expect_error(fmgpt_extend(fit, 10), "Pass the data")
  Y2 <- sim$Y
  Y2[1, 1] <- Y2[1, 1] + 1
  expect_error(fmgpt_extend(fit, 10, Y = Y2, X_hat = sim$grex_gwas), "differ")
  expect_error(fmgpt_extend(fit, 10, Y = sim$Y, X_hat = unname(sim$grex_gwas[, 4:1])), "differ")
  expect_error(fmgpt_extend(fit, 10, Y = sim$Y, X_hat = sim$grex_gwas[, 4:1]), "genes")
  expect_error(fmgpt_extend(fit, 10, Y = sim$Y, X_hat = sim$grex_gwas,
                            covariates = sim$covariates), "no covariates")
  expect_error(fmgpt_extend(fit, 10, Y = sim$Y, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                            Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene), "plugin mode")
  expect_error(fmgpt_extend(fit, 0, Y = sim$Y, X_hat = sim$grex_gwas), "positive")
  old <- fit
  old$state$rng <- NULL
  expect_error(fmgpt_extend(old, 10, Y = sim$Y, X_hat = sim$grex_gwas), "rng = \"current\"")
  set.seed(9)
  a <- suppressWarnings(fmgpt_extend(old, 10, Y = sim$Y, X_hat = sim$grex_gwas, rng = "current"))
  set.seed(9)
  b <- suppressWarnings(fmgpt_extend(fit, 10, Y = sim$Y, X_hat = sim$grex_gwas, rng = "current"))
  expect_identical(a$draws$B, b$draws$B)
  expect_equal(length(a$draws$m), 30)
})
