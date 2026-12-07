# Genetic variance and correlation of the factors (factor_genetic()) and the
# `reference` argument of align_factors().

fg_fit <- function(...) {
  set.seed(21)
  sim <- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 6, m = 2, n_causal_per_region = 2, h2_factor = 0.2,
                        response_types = c("continuous", "continuous", "binary", "continuous",
                                           "binary", "continuous"))
  set.seed(1)
  suppressWarnings(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 120,
                         burnin = 40, ...))
}

test_that("factor_genetic matches a hand computation of one draw", {
  fit <- fg_fit()
  fg <- factor_genetic(fit, factors = "all")
  ref <- align_factors(fit)$reference
  expect_equal(fg$reference, ref)
  al <- align_factors(fit, rotation = "varimax_match")       # the default of factor_genetic
  expect_identical(fg$rotation, "varimax_match")
  s <- 9
  B <- matrix(al$draws$B[s, , ], 4)                          # aligned gene effects
  K <- t(B) %*% fit$grex_cor %*% B
  tot <- diag(K) + al$draws$resid_var[s, ]
  expect_equal(unname(fg$draws$K[s, , ]), unname(K))
  expect_equal(unname(fg$draws$h2[s, ]), unname(diag(K) / tot))
  expect_equal(unname(fg$draws$C[s, , ]), unname(K / sqrt(tcrossprod(tot))))
  if (fg$k > 1) expect_equal(unname(fg$draws$rg[s, 1, 2]), K[1, 2] / sqrt(K[1, 1] * K[2, 2]))
  expect_equal(unname(fg$draws$genes[s, , ]),
               unname(sweep(B^2 * diag(fit$grex_cor), 2, tot, `/`)))
  expect_equal(fg$h2$mean, unname(colMeans(fg$draws$h2)))
})

test_that("the genetic axes add up to the regional h2 of genetic_cor", {
  fit <- fg_fit()
  fg <- factor_genetic(fit, factors = "all")
  gc <- genetic_cor(fit)
  expect_equal(unname(rowSums(fg$draws$eigen)), unname(rowSums(gc$draws$h2)), tolerance = 1e-8)
  e <- fg$draws$eigen
  ne <- rowSums(e)^2 / rowSums(e^2)
  expect_equal(fg$draws$n_eff, ifelse(rowSums(e) > 0, ne, NA_real_), tolerance = 1e-10)
  expect_equal(dim(fg$axes$profile)[1], 6L)
  # by default gene effects on factors without signal are left out of K and G
  act <- factor_genetic(fit)
  masked <- fit
  off <- !FMGPT:::active_factor_draws(fit)
  for (s in which(rowSums(off) > 0)) masked$draws$B[s, , off[s, ] & !is.na(fit$draws$B[s, 1, ])] <- 0
  man <- factor_genetic(masked, factors = "all")
  expect_equal(act$draws$K, man$draws$K, tolerance = 1e-10)
  expect_equal(act$draws$eigen, man$draws$eigen, tolerance = 0.05) # V keeps every factor
})

test_that("factor_genetic is invariant to rotations of the draws", {
  fit <- fg_fit()
  rot <- fit
  for (s in seq_along(fit$draws$m)) {
    m <- fit$draws$m[s]
    R <- qr.Q(qr(matrix(rnorm(m * m), m)))
    ms <- seq_len(m)
    rot$draws$Lambda[s, , ms] <- matrix(fit$draws$Lambda[s, , ms], 6) %*% R
    rot$draws$B[s, , ms] <- matrix(fit$draws$B[s, , ms], 4) %*% R
  }
  a <- factor_genetic(fit, factors = "all", rotation = "varimax")
  b <- factor_genetic(rot, factors = "all", rotation = "varimax")
  expect_equal(a$draws$eigen, b$draws$eigen, tolerance = 1e-8)
  expect_equal(a$draws$h2, b$draws$h2, tolerance = 1e-8)
  expect_equal(a$draws$K, b$draws$K, tolerance = 1e-8)
  # per-draw varimax and matching: also invariant, rotations orthonormal
  va <- factor_genetic(fit, factors = "all")
  vb <- factor_genetic(rot, factors = "all")
  expect_equal(va$draws$h2, vb$draws$h2, tolerance = 1e-6)
  expect_identical(va$rotation, "varimax_match")
  al <- align_factors(fit, rotation = "varimax_match")
  full <- fit$draws$m >= al$k
  expect_equal(al$draws$resid_var[full, ], matrix(1, sum(full), al$k), tolerance = 1e-10)
  expect_output(print(va), "per-draw varimax")
})

test_that("align_factors with its own reference reproduces the default alignment", {
  fit <- fg_fit()
  a <- align_factors(fit)
  b <- align_factors(fit, reference = a$reference)
  expect_equal(b$draws$Lambda, a$draws$Lambda)
  expect_equal(b$draws$B, a$draws$B)
  expect_equal(b$reference, a$reference)
  expect_true(all(a$draws$resid_var >= 0 & a$draws$resid_var <= 1 + 1e-10))
  ref <- a$reference
  rownames(ref) <- rev(rownames(ref))
  expect_error(align_factors(fit, reference = ref), "order of the fit")
  expect_error(align_factors(fit, reference = ref[-1, ]), "one row per phenotype")
})

test_that("a list of regions shares one reference and adds the genetic covariances", {
  fit <- fg_fit()
  one <- factor_genetic(fit, factors = "all")
  two <- factor_genetic(list(a = fit, b = fit), factors = "all")
  expect_equal(two$n_regions, 2L)
  expect_equal(two$reference, one$reference, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(two$draws$K, 2 * one$draws$K, tolerance = 1e-8)
  expect_equal(two$draws$rg, one$draws$rg, tolerance = 1e-8)
  expect_equal(two$draws$h2, 2 * one$draws$h2, tolerance = 1e-8)
  expect_equal(rownames(two$genes$mean), c(paste0("a:", fit$gene_names), paste0("b:", fit$gene_names)))
  expect_equal(unname(two$captured), rep(one$captured, 2))
  short <- fit
  short$draws <- FMGPT:::subset_draws(fit$draws, 1:30)
  expect_equal(dim(factor_genetic(list(fit, short))$draws$h2)[1], 30L)
  other <- fit
  other$phenotype_names <- rev(fit$phenotype_names)
  expect_error(factor_genetic(list(fit, other)), "same phenotypes")
  # a reference given by the user is used as is
  ref <- one$reference
  expect_equal(factor_genetic(list(fit, fit), reference = ref)$reference, ref)
  # different regions: each on the scale of its own factor variance, then added,
  # so the regional factor h2 add up to the pooled one
  other <- fg_fit(n_chains = 1L, m_fixed = 2L)
  pooled <- factor_genetic(list(a = fit, b = other), reference = ref, factors = "all")
  fa <- factor_genetic(fit, reference = ref, factors = "all")
  fb <- factor_genetic(other, reference = ref, factors = "all")
  expect_equal(pooled$draws$K, fa$draws$K + fb$draws$K, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(pooled$draws$C, fa$draws$C + fb$draws$C, tolerance = 1e-10, ignore_attr = TRUE)
  # (a factor the 2-factor fit has no column for has no h2 in it: counts as 0)
  na0 <- function(x) ifelse(is.na(x), 0, x)
  expect_equal(pooled$draws$h2, na0(fa$draws$h2) + na0(fb$draws$h2), tolerance = 1e-10,
               ignore_attr = TRUE)
})

test_that("factor_genetic works on spike-and-slab and variational fits, prints and plots", {
  fit <- fg_fit()
  fg <- factor_genetic(fit)
  expect_output(print(fg), "Genetic axes")
  expect_equal(fg$h2$negligible, fg$h2$mean < 0.05 * max(fg$h2$mean))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot_factor_genetic(fit), "fmgpt_factor_genetic")
  expect_s3_class(plot(fg, which = c("genes", "axes")), "fmgpt_factor_genetic")
  ss <- fg_fit(loading_prior = "spike_slab")
  fs <- factor_genetic(ss)
  expect_identical(fs$rotation, "match")
  expect_true(all(fs$draws$h2 >= 0 | is.na(fs$draws$h2)))
  set.seed(3)
  sim <- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 6, m = 2, n_causal_per_region = 2, h2_factor = 0.2)
  vb <- suppressWarnings(fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 100))
  fv <- factor_genetic(vb)
  expect_equal(nrow(fv$draws$h2), 100L)
})
