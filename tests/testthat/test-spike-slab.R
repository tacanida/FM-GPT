# Spike-and-slab loadings (loading_prior = "spike_slab"): kernel, adaptation,
# outputs and the default being unchanged. The Geweke test is in test-geweke.R.

ss_fit_data <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      set.seed(11)
      cache <<- simulate_fmgpt(n1 = 60, n2 = 200, n_regions = 1, genes_per_region = 4,
                               snps_per_gene = 3, q = 5,
                               response_types = c("continuous", "continuous", "binary", "binary", "count"),
                               m = 2, n_covariates = 2)
    }
    cache
  }
})

ss_fit <- function(seed = 11, n_iter = 200, burnin = 100, ...) {
  sim <- ss_fit_data()
  set.seed(seed)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
               n_iter = n_iter, burnin = burnin, loading_prior = "spike_slab", column_prior = "mgp", ...)
  list(fit = fit, sim = sim)
}

# R reference of update_Lambda_ss_cpp(): same random-number sequence.
ref_Lambda_ss <- function(E, psi, F, phi, eta, rho, Z, Lt) {
  q <- ncol(E); m <- ncol(F)
  for (k in seq_len(q)) {
    P <- crossprod(F, F * psi[, k])
    h <- drop(crossprod(F, psi[, k] * E[, k]))
    v <- 1 / (phi[k, ] * eta)
    lam <- Z[k, ] * Lt[k, ]
    for (l in seq_len(m)) {
      a <- P[l, l]
      b <- h[l] - sum(P[, l] * lam) + a * lam[l]
      lo <- qlogis(rho[l]) - 0.5 * log1p(a * v[l]) + 0.5 * b^2 * v[l] / (1 + a * v[l])
      z <- as.numeric(stats::runif(1) < plogis(lo))
      Z[k, l] <- z
      if (z == 1) {
        prec <- a + 1 / v[l]
        Lt[k, l] <- b / prec + stats::rnorm(1) / sqrt(prec)
        lam[l] <- Lt[k, l]
      } else {
        Lt[k, l] <- sqrt(v[l]) * stats::rnorm(1)
        lam[l] <- 0
      }
    }
    S <- which(Z[k, ] == 1)
    if (length(S)) {
      PS <- P[S, S, drop = FALSE] + diag(1 / v[S], length(S))
      Lt[k, S] <- ref_rmvn_canonical(PS, h[S])
    }
  }
  list(Lambda = Z * Lt, Lambdatilde = Lt, Z = Z)
}

test_that("spike-and-slab loading kernel matches the R reference", {
  set.seed(4)
  n <- 30; q <- 5; m <- 3
  F <- matrix(rnorm(n * m), n, m)
  L0 <- matrix(rnorm(q * m) * rbinom(q * m, 1, 0.5), q, m)
  E <- F %*% t(L0) + matrix(rnorm(n * q), n, q)
  psi <- matrix(rexp(n * q), n, q)
  phi <- matrix(rgamma(q * m, 2, 1), q, m)
  eta <- cumprod(c(1.5, 2, 2))
  rho <- c(0.3, 0.6, 0.1)
  Z <- matrix(rbinom(q * m, 1, 0.5), q, m)
  Lt <- matrix(rnorm(q * m), q, m)
  set.seed(21)
  cpp <- FMGPT:::update_Lambda_ss_cpp(E, psi, F, phi, eta, rho, Z, Lt, rep(FALSE, q))
  set.seed(21)
  ref <- ref_Lambda_ss(E, psi, F, phi, eta, rho, Z, Lt)
  expect_equal(cpp$Z, ref$Z)
  expect_equal(cpp$Lambdatilde, ref$Lambdatilde, tolerance = 1e-8)
  expect_equal(cpp$Lambda, ref$Lambda, tolerance = 1e-8)
  expect_true(all(cpp$Lambda[cpp$Z == 0] == 0))
  # shared precision path (continuous traits) gives the same draws
  psi_s <- matrix(rep(c(2, 1, 0.5, 3, 1.5), each = n), n, q)
  set.seed(22)
  a <- FMGPT:::update_Lambda_ss_cpp(E, psi_s, F, phi, eta, rho, Z, Lt, rep(TRUE, q))
  set.seed(22)
  b <- FMGPT:::update_Lambda_ss_cpp(E, psi_s, F, phi, eta, rho, Z, Lt, rep(FALSE, q))
  expect_equal(a, b, tolerance = 1e-8)
})

test_that("inclusion log odds equal the integrated likelihood ratio", {
  # one element: P(z = 1) / P(z = 0) = rho / (1 - rho) *
  #   int exp(b x - a x^2 / 2) N(x; 0, v) dx  (the e'psi e term cancels)
  for (ab in list(c(3, 2, 0.5), c(40, -6, 0.02), c(0.5, 0.1, 4))) {
    a <- ab[1]; b <- ab[2]; v <- ab[3]
    num <- integrate(function(x) exp(b * x - a * x^2 / 2) * dnorm(x, 0, sqrt(v)),
                     -Inf, Inf, rel.tol = 1e-10)$value
    lo <- -0.5 * log1p(a * v) + 0.5 * b^2 * v / (1 + a * v)
    expect_equal(lo, log(num), tolerance = 1e-7)
  }
  # and the kernel's z frequencies follow them (one trait, one factor)
  set.seed(5)
  n <- 20
  F <- matrix(rnorm(n), n, 1)
  E <- matrix(0.15 * F + rnorm(n), n, 1)
  a <- sum(F^2); b <- sum(F * E); v <- 0.3
  p1 <- plogis(qlogis(0.4) - 0.5 * log1p(a * v) + 0.5 * b^2 * v / (1 + a * v))
  z <- replicate(4000, FMGPT:::update_Lambda_ss_cpp(E, matrix(1, n, 1), F, matrix(1, 1, 1),
                                                    1 / v, 0.4, matrix(0, 1, 1),
                                                    matrix(0, 1, 1), TRUE)$Z[1, 1])
  expect_lt(abs(mean(z) - p1), 4 * sqrt(p1 * (1 - p1) / 4000))
})

ss_state <- function(seed = 3, m = 3) {
  set.seed(seed)
  n2 <- 200
  types <- c("continuous", "continuous", "binary", "binary", "count", "count")
  Y <- cbind(rnorm(n2), rnorm(n2), rbinom(n2, 1, 0.4), rbinom(n2, 1, 0.3),
             rnbinom(n2, size = 5, mu = 4), rnbinom(n2, size = 5, mu = 40))
  dat <- FMGPT:::prepare_data(Y, types, matrix(rnorm(n2 * 3), n2, 3), NULL, NULL, NULL,
                              NULL, NULL, "factor", FALSE)
  pr <- fmgpt_priors()
  st <- FMGPT:::init_state(dat, pr, m, loading_prior = "spike_slab")
  st$F_mat <- matrix(rnorm(n2 * m), n2, m)
  st$Lambdatilde <- matrix(rnorm(6 * m), 6, m)
  st$Z_Lambda <- matrix(1, 6, m)
  st$Lambda <- st$Z_Lambda * st$Lambdatilde
  st$rho <- c(0.5, 0.4, 0.3)[seq_len(m)]
  list(dat = dat, st = st, pr = pr)
}

test_that("spike-and-slab initialization uses no extra random numbers", {
  s1 <- ss_state()
  set.seed(1); a <- FMGPT:::init_state(s1$dat, s1$pr, 3, loading_prior = "spike_slab")
  ra <- .Random.seed
  set.seed(1); b <- FMGPT:::init_state(s1$dat, s1$pr, 3)
  expect_identical(ra, .Random.seed)
  for (nm in setdiff(names(b), c("Lambda", "F_mat"))) expect_identical(a[[nm]], b[[nm]], label = nm)
  # the varimax rotation of the spectral start: same fit F Lambda', F'F unchanged
  expect_equal(tcrossprod(a$F_mat, a$Lambdatilde), tcrossprod(b$F_mat, b$Lambda))
  expect_equal(crossprod(a$F_mat), crossprod(b$F_mat))
  expect_equal(a$Lambda, a$Z_Lambda * a$Lambdatilde)
  expect_true(all(a$rho >= 0.05 & a$rho <= 0.95))
  expect_true(FMGPT:::is_spike_slab(a))
  expect_false(FMGPT:::is_spike_slab(b))
})

test_that("adaptation drops columns with fewer than min_loadings indicators on", {
  s <- ss_state()
  st <- s$st
  st$Z_Lambda[, 2] <- c(0, 0, 1, 0, 0, 0)   # one trait: dropped with min_loadings = 2
  st$Z_Lambda[, 3] <- c(1, 1, 0, 0, 0, 0)   # two traits: kept with 2, dropped with 3
  st$Lambda <- st$Z_Lambda * st$Lambdatilde
  out2 <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, min_loadings = 2)
  expect_equal(ncol(out2$Lambda), 2)
  expect_equal(out2$Lambda, st$Lambda[, c(1, 3)])
  expect_equal(out2$Lambdatilde, st$Lambdatilde[, c(1, 3)])
  expect_equal(out2$Z_Lambda, st$Z_Lambda[, c(1, 3)])
  expect_equal(out2$rho, st$rho[c(1, 3)])
  expect_equal(out2$F_mat, st$F_mat[, c(1, 3)])
  out3 <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, min_loadings = 3)
  expect_equal(out3$Lambda, st$Lambda[, 1, drop = FALSE])
  expect_equal(out3$rho, st$rho[1])
  # the size of a loading does not matter, only its indicator: tiny included
  # loadings still count, so nothing is redundant and a column is added
  st$Z_Lambda[] <- 1
  st$Lambdatilde[, 3] <- 1e-6
  st$Lambda <- st$Z_Lambda * st$Lambdatilde
  set.seed(1)
  add <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, min_loadings = 2)
  expect_equal(ncol(add$Lambda), 4)
  expect_equal(add$Lambda[, 4], rep(0, 6))
  expect_equal(add$Z_Lambda[, 4], rep(0, 6))
  expect_true(all(add$Lambdatilde[, 4] != 0))
  expect_length(add$rho, 4)
  expect_true(add$rho[4] > 0 && add$rho[4] < 1)
  expect_equal(add$Lambda[, 1:3], st$Lambda)
  # at m_max nothing is added
  expect_equal(ncol(FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 3)$Lambda), 3)
  # add_init = "prior": the new slab values are the prior draw, loadings still 0
  set.seed(1)
  pri <- FMGPT:::add_factor(st, s$dat, s$pr, "prior")
  expect_equal(pri$Lambda[, 4], rep(0, 6))
  expect_true(all(pri$Lambdatilde[, 4] != 0))
})

test_that("a spike-and-slab fit stores exact zeros, rho and n_loadings", {
  skip_on_cran()
  f <- ss_fit()$fit
  d <- f$draws
  expect_equal(f$settings$loading_prior, "spike_slab")
  expect_true(any(d$Lambda == 0, na.rm = TRUE))
  expect_equal(dim(d$rho), c(length(d$m), dim(d$Lambda)[3]))
  for (s in seq_along(d$m)) {
    ms <- seq_len(d$m[s])
    expect_true(all(d$rho[s, ms] > 0 & d$rho[s, ms] < 1))
    if (length(ms) < dim(d$Lambda)[3]) expect_true(all(is.na(d$rho[s, -ms])))
  }
  expect_true("n_loadings" %in% convergence(f)$parameters$parameter)
  # gene x trait PIP is P(some gene -> factor -> trait path is on)
  pip <- gene_trait_effects(f)$pip
  B <- d$B; L <- d$Lambda
  man <- matrix(0, dim(B)[2], dim(L)[2])
  for (s in seq_along(d$m)) {
    ms <- seq_len(d$m[s])
    man <- man + ((matrix(B[s, , ms] != 0, dim(B)[2]) %*% t(matrix(L[s, , ms] != 0, dim(L)[2]))) > 0)
  }
  expect_equal(unname(pip), man / length(d$m))
  tc <- trait_claims(f, family = "all")
  expect_true(all(tc$pip >= 0 & tc$pip <= 1))
  sm <- summary(f)
  expect_equal(sm$loading_prior, "spike_slab")
  expect_true(is.list(sm$spike_slab))
  expect_output(print(sm), "Spike-and-slab")
  expect_output(print(f), "spike")
  # MGP fits have no PIP column and NA in trait_claims
  sim <- ss_fit_data()
  set.seed(1)
  g <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 60, burnin = 20)
  expect_null(gene_trait_effects(g)$pip)
  expect_true(all(is.na(trait_claims(g, family = "all")$pip)))
  expect_error(plot_trace(g, "rho"), "spike-and-slab")
})

test_that("match alignment is invariant to permuting and flipping each draw's factors", {
  skip_on_cran()
  f <- ss_fit()$fit
  perm <- f
  set.seed(3)
  for (s in seq_along(f$draws$m)) {
    ms <- seq_len(f$draws$m[s])
    o <- if (length(ms) > 1) sample(ms) else ms
    sg <- sample(c(-1, 1), length(ms), TRUE)
    for (el in c("Lambda", "B", "alpha")) {
      x <- matrix(f$draws[[el]][s, , ms], ncol = length(ms))
      perm$draws[[el]][s, , ms] <- sweep(x[, o, drop = FALSE], 2, sg, `*`)
    }
    perm$draws$rho[s, ms] <- f$draws$rho[s, o]
  }
  a1 <- align_factors(f, k = 2)
  a2 <- align_factors(perm, k = 2)
  expect_equal(a1$rotation, "match")
  expect_equal(a1$Lambda$mean, a2$Lambda$mean, tolerance = 1e-8)
  expect_equal(a1$B$mean, a2$B$mean, tolerance = 1e-8)
  expect_equal(a1$inclusion$Lambda, a2$inclusion$Lambda)
  expect_equal(a1$inclusion$B, a2$inclusion$B)
  expect_true(all(a1$inclusion$Lambda >= 0 & a1$inclusion$Lambda <= 1))
  # match alignment only permutes and flips: every aligned draw's columns are
  # columns of the original draw up to sign, so exact zeros stay zeros
  s <- length(f$draws$m)
  orig <- matrix(f$draws$Lambda[s, , seq_len(f$draws$m[s])], dim(f$draws$Lambda)[2])
  for (j in seq_len(2)) {
    col <- a1$draws$Lambda[s, , j]
    if (any(col != 0)) {
      expect_true(any(apply(orig, 2, function(o) isTRUE(all.equal(abs(o), unname(abs(col)))))))
    }
  }
  expect_output(print(a1), "nclusion")
})

test_that("exact recovery: a fixed loading matrix shuffled across draws is realigned", {
  f <- structure(list(draws = list(), gene_names = paste0("g", 1:3),
                      phenotype_names = paste0("y", 1:4),
                      settings = list(loading_prior = "spike_slab")), class = "fmgpt")
  L0 <- cbind(c(1.2, 0.8, 0, 0), c(0, 0, -0.9, 1.1))
  B0 <- cbind(c(0.5, 0, 0.2), c(0, -0.4, 0))
  S <- 20
  f$draws$m <- rep(2L, S)
  f$draws$Lambda <- array(NA_real_, c(S, 4, 2))
  f$draws$B <- array(NA_real_, c(S, 3, 2))
  f$draws$rho <- matrix(0.5, S, 2)
  set.seed(9)
  for (s in seq_len(S)) {
    o <- sample(2); sg <- sample(c(-1, 1), 2, TRUE)
    f$draws$Lambda[s, , ] <- sweep(L0[, o], 2, sg, `*`)
    f$draws$B[s, , ] <- sweep(B0[, o], 2, sg, `*`)
  }
  a <- align_factors(f, k = 2, rotation = "match")
  # recovered up to one global permutation and sign
  M <- abs(crossprod(a$Lambda$mean, L0))
  o <- apply(M, 1, which.max)
  sg <- sign(diag(crossprod(a$Lambda$mean, L0[, o])))
  expect_equal(unname(a$Lambda$mean), unname(sweep(L0[, o], 2, sg, `*`)), tolerance = 1e-12)
  expect_equal(unname(a$B$mean), unname(sweep(B0[, o], 2, sg, `*`)), tolerance = 1e-12)
  expect_equal(unname(a$inclusion$Lambda), unname((L0[, o] != 0) * 1))
})

test_that("spike-and-slab fits extend exactly and run with chains", {
  skip_on_cran()
  sim <- ss_fit_data()
  run <- function(n_iter, ...) {
    set.seed(5)
    fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = n_iter, burnin = 20,
          loading_prior = "spike_slab", column_prior = "mgp", ...)
  }
  long <- run(100)
  short <- run(60)
  ext <- fmgpt_extend(short, 40, Y = sim$Y, X_hat = sim$grex_gwas)
  expect_identical(names(ext$draws), names(long$draws))
  for (el in names(long$draws)) expect_identical(ext$draws[[el]], long$draws[[el]], label = el)
  ch <- run(60, n_chains = 2)
  expect_equal(nrow(ch$draws$rho), 2 * 40)
  expect_equal(ch$settings$loading_prior, "spike_slab")
  pdf(NULL)
  tr <- plot_trace(ch, c("rho", "n_loadings"))
  dev.off()
  expect_true("n_loadings" %in% names(tr) && "rho:1" %in% names(tr))
})

test_that("default and explicit MGP fits are unchanged by the spike-and-slab code", {
  sim <- ref_case_data()
  a <- run_ref_cases(sim)
  b <- run_ref_cases(sim, loading_prior = "mgp")
  expect_identical(a, b)
  for (nm in names(a)) expect_null(a[[nm]]$rho)
})

test_that("spike-and-slab arguments are validated", {
  sim <- ss_fit_data()
  expect_error(fmgpt_priors(rho_beta = c(1, 0)), "rho_beta")
  expect_error(fmgpt_priors(rho_beta = 1), "rho_beta")
  expect_error(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 10, burnin = 5,
                     loading_prior = "horseshoe"), "should be one of")
  expect_warning(fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 10, burnin = 5,
                       loading_prior = "spike_slab", epsilon = 0.2), "epsilon")
})

# ---- hierarchical rho (rho_prior = "hierarchical") ----

test_that("slice update of mu targets its conditional given rho", {
  rho <- c(0.15, 0.4, 0.22, 0.6)
  kappa <- 8
  ab <- c(2, 3)
  # grid-normalized target density of mu
  g <- seq(1e-4, 1 - 1e-4, length.out = 20001)
  ld <- dbeta(g, ab[1], ab[2], log = TRUE) +
    vapply(g, function(m) sum(dbeta(rho, kappa * m, kappa * (1 - m), log = TRUE)), 0)
  w <- exp(ld - max(ld)); w <- w / sum(w)
  cdf <- cumsum(w)
  q_true <- approx(cdf, g, c(0.1, 0.25, 0.5, 0.75, 0.9))$y
  m_true <- sum(g * w)
  # the log density used by the sampler equals the target on the logit scale
  x <- qlogis(c(0.1, 0.3, 0.7))
  ref <- vapply(plogis(x), function(m) dbeta(m, ab[1], ab[2], log = TRUE) +
                  sum(dbeta(rho, kappa * m, kappa * (1 - m), log = TRUE)), 0) +
    log(plogis(x) * (1 - plogis(x)))
  got <- vapply(x, FMGPT:::rho_mu_logdens, 0, rho = rho, kappa = kappa, ab = ab)
  expect_equal(got - got[1], ref - ref[1], tolerance = 1e-10)
  # a long slice-sampling chain matches the grid quantiles
  set.seed(8)
  n <- 20000
  mu <- numeric(n)
  cur <- 0.5
  for (i in seq_len(n)) mu[i] <- cur <- FMGPT:::update_rho_mu(cur, rho, kappa, ab)
  se <- sd(mu) / sqrt(coda::effectiveSize(mu))
  expect_lt(abs(mean(mu) - m_true), 4 * se)
  expect_equal(unname(quantile(mu, c(0.1, 0.25, 0.5, 0.75, 0.9))), q_true, tolerance = 0.02)
})

test_that("hierarchical rho: state, adaptation and draws", {
  s <- ss_state()
  st <- FMGPT:::init_state(s$dat, s$pr, 3, loading_prior = "spike_slab", rho_prior = "hierarchical")
  expect_true(FMGPT:::is_rho_hierarchical(st))
  expect_equal(st$rho_mu, mean(st$rho))
  pr <- fmgpt_priors(rho_kappa = 5)
  set.seed(3)
  up <- FMGPT:::update_rho(st, s$dat, pr)
  expect_true(up$rho_mu > 0 && up$rho_mu < 1)
  expect_length(up$rho, 3)
  # an added factor draws rho from Beta(kappa mu, kappa (1 - mu)); mu is kept
  set.seed(4)
  add <- FMGPT:::add_factor(up, s$dat, pr, "zero")
  expect_length(add$rho, 4)
  expect_equal(add$rho_mu, up$rho_mu)
  drop <- FMGPT:::drop_factors(add, s$dat, c(1, 3))
  expect_equal(drop$rho, add$rho[c(1, 3)])
  expect_equal(drop$rho_mu, add$rho_mu)
  # per-factor rho has no mu
  expect_null(FMGPT:::init_state(s$dat, s$pr, 3, loading_prior = "spike_slab")$rho_mu)
  # kappa defaults to the number of phenotypes
  expect_equal(FMGPT:::rho_kappa(fmgpt_priors(), s$dat), s$dat$q)
})

test_that("hierarchical rho fits store mu, extend exactly and summarise", {
  skip_on_cran()
  sim <- ss_fit_data()
  run <- function(n_iter, ...) {
    set.seed(6)
    fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = n_iter, burnin = 20,
          loading_prior = "spike_slab", rho_prior = "hierarchical", column_prior = "mgp", ...)
  }
  long <- run(100)
  expect_length(long$draws$rho_mu, 80)
  expect_true(all(long$draws$rho_mu > 0 & long$draws$rho_mu < 1))
  expect_equal(long$settings$rho_prior, "hierarchical")
  short <- run(60)
  ext <- fmgpt_extend(short, 40, Y = sim$Y, X_hat = sim$grex_gwas)
  for (el in names(long$draws)) expect_identical(ext$draws[[el]], long$draws[[el]], label = el)
  expect_output(print(summary(long)), "Hierarchical rho")
  expect_output(print(long), "hierarchical rho")
  expect_true("rho_mu" %in% convergence(long)$parameters$parameter)
  pdf(NULL)
  tr <- plot_trace(long, "rho_mu")
  dev.off()
  expect_true("rho_mu" %in% names(tr))
  ch <- run(40, n_chains = 2)
  expect_length(ch$draws$rho_mu, 40)
  # per-factor fits have no mu to trace
  set.seed(6)
  pf <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 30, burnin = 10,
              loading_prior = "spike_slab")
  expect_null(pf$draws$rho_mu)
  expect_error(plot_trace(pf, "rho_mu"), "hierarchical")
})

test_that("rho_prior = \"per_factor\" is the default and hierarchical options are validated", {
  sim <- ss_fit_data()
  fit <- function(...) {
    set.seed(9)
    fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 30, burnin = 10, ...)
  }
  expect_identical(fit(loading_prior = "spike_slab")$draws,
                   fit(loading_prior = "spike_slab", rho_prior = "per_factor")$draws)
  expect_warning(g <- fit(rho_prior = "hierarchical"), "only used")
  expect_identical(g$draws, fit()$draws)
  expect_error(fmgpt_priors(rho_kappa = 0), "rho_kappa")
  expect_error(fmgpt_priors(rho_kappa = c(1, 2)), "rho_kappa")
  expect_error(fmgpt_priors(rho_mu_beta = c(1, -1)), "rho_mu_beta")
  expect_error(fit(loading_prior = "spike_slab", rho_prior = "pooled"), "should be one of")
})

# ---- column-level inclusion (column_prior = "cusp") ----

cusp_state <- function(H = 4) {
  s <- ss_state(m = 3)
  pr <- fmgpt_priors(cusp_alpha = 3)
  st <- FMGPT:::init_state(s$dat, pr, H, loading_prior = "spike_slab", column_prior = "cusp")
  list(dat = s$dat, st = st, pr = pr)
}

test_that("CUSP start: last column is the inactive spare, no local scales, no random numbers", {
  s <- cusp_state(4)
  st <- s$st
  expect_true(FMGPT:::is_cusp(st))
  expect_equal(st$cusp_c, rep(4, 4))
  expect_equal(st$cusp_c > 1:4, c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(st$Lambda[, 4], rep(0, 6))
  expect_equal(st$theta[4], s$pr$cusp_theta_inf)
  expect_equal(st$cusp_v, c(rep(1 / 4, 3), 1))
  expect_true(all(st$phi == 1))
  set.seed(1); a <- FMGPT:::init_state(s$dat, s$pr, 4, loading_prior = "spike_slab", column_prior = "cusp")
  ra <- .Random.seed
  set.seed(1); b <- FMGPT:::init_state(s$dat, s$pr, 4, loading_prior = "spike_slab")
  expect_identical(ra, .Random.seed)
})

test_that("column indicator probabilities match a brute-force integration over theta", {
  s <- cusp_state(4)
  st <- s$st
  pr <- s$pr
  l <- 2
  st$Z_Lambda[, l] <- c(1, 1, 0, 1, 0, 0)
  st$Lambdatilde[, l] <- c(0.6, -0.3, 2, 0.25, -1, 0.1)
  st$cusp_v <- c(0.3, 0.5, 0.4, 1)
  lt <- st$Lambdatilde[st$Z_Lambda[, l] == 1, l]
  a <- pr$cusp_theta[1]; b <- pr$cusp_theta[2]; tinf <- pr$cusp_theta_inf
  slab <- integrate(function(th) vapply(th, function(t) prod(dnorm(lt, 0, sqrt(t))), 0) *
                      exp(a * log(b) - lgamma(a) - (a + 1) * log(th) - b / th), 0, Inf)$value
  spike <- prod(dnorm(lt, 0, sqrt(tinf)))
  w <- FMGPT:::stick_weights(st$cusp_v)
  expect_equal(sum(w), 1)
  p <- w * ifelse(seq_len(4) <= l, spike, slab)
  p <- p / sum(p)
  # the closed-form marginals agree with the integrals (up to the common factor)
  n <- length(lt); ss <- sum(lt^2)
  expect_equal(FMGPT:::cusp_log_slab(n, ss, a, b) - FMGPT:::cusp_log_spike(n, ss, tinf),
               log(slab) - log(spike), tolerance = 1e-6)
  # draws of c_l from update_cusp() follow p
  set.seed(4)
  draws <- replicate(6000, FMGPT:::update_cusp(st, s$dat, pr)$cusp_c[l])
  freq <- tabulate(draws, 4) / 6000
  expect_true(all(abs(freq - p) < 4 * sqrt(p * (1 - p) / 6000) + 1e-3),
              info = paste(round(freq, 3), round(p, 3)))
})

test_that("CUSP adaptation drops inactive columns but keeps one spare, or adds one", {
  s <- cusp_state(5)
  st <- s$st
  st$Z_Lambda[, 1:4] <- 1
  st$Lambda <- st$Z_Lambda * st$Lambdatilde
  # columns 2 and 4 inactive, 5 inactive (spare): keep 1, 3 and the last inactive (5)
  st$cusp_c <- c(5, 1, 5, 2, 5)
  st$theta <- c(1.1, 0.05, 0.9, 0.05, 0.05)
  st$cusp_v <- c(0.2, 0.3, 0.4, 0.5, 1)
  out <- FMGPT:::adapt_cusp(st, s$dat, s$pr, 8)
  expect_equal(ncol(out$Lambda), 3)
  expect_equal(out$Lambda, st$Lambda[, c(1, 3, 5)])
  expect_equal(out$theta, st$theta[c(1, 3, 5)])
  expect_equal(out$rho, st$rho[c(1, 3, 5)])
  expect_equal(out$F_mat, st$F_mat[, c(1, 3, 5)])
  expect_equal(out$cusp_c > 1:3, c(TRUE, TRUE, FALSE))
  expect_equal(out$cusp_v, c(0.2, 0.3, 1))
  # every column but the spare active: a column is added, inactive, after it
  st2 <- out
  set.seed(2)
  add <- FMGPT:::adapt_cusp(st2, s$dat, s$pr, 8)
  expect_equal(ncol(add$Lambda), 4)
  expect_equal(add$cusp_c > 1:4, c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(add$theta[4], s$pr$cusp_theta_inf)
  expect_equal(add$Lambda[, 4], rep(0, 6))
  expect_equal(length(add$cusp_v), 4)
  expect_equal(add$cusp_v[4], 1)
  expect_true(all(add$phi == 1))
  # at m_max nothing is added
  expect_equal(ncol(FMGPT:::adapt_cusp(st2, s$dat, s$pr, 3)$Lambda), 3)
  # adapt_factors() dispatches to the CUSP rule whatever min_loadings is
  expect_equal(FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 8, min_loadings = 6)$cusp_c > 1:3,
               c(TRUE, TRUE, FALSE))
})

test_that("CUSP fits store column states and count active columns only", {
  skip_on_cran()
  sim <- ss_fit_data()
  run <- function(n_iter, ...) {
    set.seed(12)
    fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = n_iter, burnin = 20,
          loading_prior = "spike_slab", column_prior = "cusp", ...)
  }
  long <- run(120)
  d <- long$draws
  expect_equal(long$settings$column_prior, "cusp")
  expect_equal(dim(d$active), dim(d$theta))
  expect_equal(d$n_active, rowSums(d$active, na.rm = TRUE))
  for (s in seq_along(d$m)) {
    ms <- seq_len(d$m[s])
    expect_false(d$active[s, d$m[s]])      # the last column is always inactive
    expect_true(all(d$theta[s, ms][!d$active[s, ms]] == 0.05))
  }
  expect_true(all(is.na(d$a1)))
  # gene x trait PIP counts active paths only
  B <- d$B; L <- d$Lambda
  man <- matrix(0, dim(B)[2], dim(L)[2])
  for (s in seq_along(d$m)) {
    ms <- seq_len(d$m[s])
    on <- d$active[s, ms]
    man <- man + ((matrix(B[s, , ms] != 0, dim(B)[2]) %*%
                     t(matrix(L[s, , ms] != 0, dim(L)[2]) * rep(on, each = dim(L)[2]))) > 0)
  }
  expect_equal(unname(gene_trait_effects(long)$pip), man / length(d$m))
  expect_output(print(summary(long)), "active factors")
  expect_output(print(long), "CUSP")
  expect_true("n_active" %in% convergence(long)$parameters$parameter)
  pdf(NULL)
  tr <- plot_trace(long, c("n_active", "m"))
  dev.off()
  expect_true("n_active" %in% names(tr))
  af <- align_factors(long, k = 1)
  expect_true(all(af$inclusion$Lambda >= 0 & af$inclusion$Lambda <= 1))
  # extend reproduces a longer run; chains run
  short <- run(70)
  ext <- fmgpt_extend(short, 50, Y = sim$Y, X_hat = sim$grex_gwas)
  for (el in names(long$draws)) expect_identical(ext$draws[[el]], long$draws[[el]], label = el)
  ch <- run(50, n_chains = 2, priors = fmgpt_priors(cusp_alpha = 2), rho_prior = "hierarchical")
  expect_length(ch$draws$n_active, 60)
  expect_length(ch$draws$rho_mu, 60)
})

test_that("column_prior = \"cusp\" is the spike-and-slab default and CUSP options are validated", {
  sim <- ss_fit_data()
  fit <- function(...) {
    set.seed(9)
    fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 30, burnin = 10, ...)
  }
  d <- fit(loading_prior = "spike_slab")
  expect_identical(d$draws, fit(loading_prior = "spike_slab", column_prior = "cusp")$draws)
  expect_equal(d$settings$column_prior, "cusp")
  expect_false(is.null(d$draws$n_active))
  expect_warning(g <- fit(column_prior = "cusp"), "only used")
  expect_identical(g$draws, fit()$draws)
  expect_warning(fit(loading_prior = "spike_slab", column_prior = "cusp", min_loadings = 3),
                 "not used with column_prior")
  expect_error(fmgpt_priors(cusp_alpha = 0), "cusp_alpha")
  expect_error(fmgpt_priors(cusp_theta = c(2, 0)), "cusp_theta")
  expect_error(fmgpt_priors(cusp_theta_inf = -1), "cusp_theta_inf")
})

test_that("common rho: one inclusion probability shared by all factors", {
  s <- ss_state()
  st <- FMGPT:::init_state(s$dat, s$pr, 3, loading_prior = "spike_slab", rho_prior = "common")
  expect_true(FMGPT:::is_rho_common(st))
  expect_length(unique(st$rho), 1)
  expect_equal(st$rho[1], min(max(mean(st$Z_Lambda), 0.05), 0.95))
  set.seed(3)
  up <- FMGPT:::update_rho(st, s$dat, s$pr)
  set.seed(3)
  n <- sum(st$Z_Lambda)
  expect_equal(up$rho, rep(rbeta(1, 1 + n, 1 + 6 * 3 - n), 3))
  set.seed(4)
  add <- FMGPT:::add_factor(up, s$dat, s$pr, "zero")
  expect_equal(add$rho, rep(up$rho[1], 4))
  skip_on_cran()
  sim <- ss_fit_data()
  set.seed(6)
  f <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 80, burnin = 20,
             loading_prior = "spike_slab", rho_prior = "common")
  r <- f$draws$rho
  for (s in seq_along(f$draws$m)) expect_length(unique(r[s, seq_len(f$draws$m[s])]), 1)
  expect_output(print(f), "common rho")
})

# ---- traits-affected rule (summary(traits_rule)) ----

traits_column <- function(tc, genes, sel, pip_rule) {
  vapply(genes, function(g) {
    x <- tc[tc$gene == g & sel, , drop = FALSE]
    if (!nrow(x)) return(if (g %in% tc$gene) "(none)" else "")
    if (pip_rule) paste(x$trait[order(-x$pip)], collapse = ", ")
    else paste0(x$trait[order(x$lfsr)], x$direction[order(x$lfsr)], collapse = ", ")
  }, "", USE.NAMES = FALSE)
}

test_that("trait_claims() adds the PIP rule and summary() switches with traits_rule", {
  skip_on_cran()
  f <- ss_fit(n_iter = 300, burnin = 100)$fit
  tc <- trait_claims(f, family = "all")
  expect_false(anyNA(tc$pip_selected))
  thr <- bfdr(tc$pip, 0.1)
  expect_equal(attr(tc, "pip_threshold"), thr)
  expect_identical(tc$pip_selected, tc$pip >= thr & tc$pip >= 0.5)
  expect_identical(trait_claims(f, family = "all", max_lfsr = 1)$pip_selected, tc$pip >= thr)
  sm <- summary(f)
  expect_equal(sm$traits_rule, "lfsr")
  tcs <- sm$trait_claims
  expect_identical(sm$genes$traits, traits_column(tcs, sm$genes$gene, tcs$selected, FALSE))
  sp <- summary(f, traits_rule = "pip")
  expect_identical(sp$genes$traits, traits_column(tcs, sp$genes$gene, tcs$pip_selected, TRUE))
  expect_identical(sp$trait_claims, tcs)
  expect_output(print(sp), "inclusion probabilities")
  expect_output(print(sm), "latent SD per SD")
  expect_error(summary(f, traits_rule = "both"), "should be one of")
})

test_that("traits_rule = \"pip\" errors informatively for MGP fits", {
  sim <- ss_fit_data()
  set.seed(2)
  f <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 60, burnin = 20)
  expect_error(summary(f, traits_rule = "pip"), "spike_slab")
  tc <- trait_claims(f, family = "all")
  expect_true(all(is.na(tc$pip_selected)))
  expect_true(is.na(attr(tc, "pip_threshold")))
  expect_identical(summary(f)$genes, summary(f, traits_rule = "lfsr")$genes)
})
