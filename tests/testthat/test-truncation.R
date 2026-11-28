# Adaptive truncation: standardized loadings, the min_loadings rule, the
# per-row local shrinkage nu_discrete and the quasi-separation warning.

trunc_setup <- function(seed = 3, n2 = 400, m = 3) {
  set.seed(seed)
  types <- c("continuous", "continuous", "binary", "binary", "count", "count")
  Y <- cbind(rnorm(n2), rnorm(n2), rbinom(n2, 1, 0.4), rbinom(n2, 1, 0.3),
             rnbinom(n2, size = 5, mu = 4), rnbinom(n2, size = 5, mu = 40))
  dat <- FMGPT:::prepare_data(Y, types, matrix(rnorm(n2 * 3), n2, 3), NULL, NULL, NULL,
                              NULL, NULL, "factor", "identity", FALSE)
  pr <- fmgpt_priors()
  st <- FMGPT:::init_state(dat, pr, m)
  st$F_mat <- matrix(rnorm(n2 * m), n2, m)
  st$Lambda <- matrix(rnorm(6 * m), 6, m)
  st$tau2[1:2] <- c(0.3, 0.6)
  st$r[5:6] <- c(5, 5)
  list(dat = dat, st = st, pr = pr)
}

test_that("latent residual variances follow the latent-response formulation", {
  s <- trunc_setup()
  v <- FMGPT:::latent_residual_var(s$st, s$dat)
  expect_equal(v[1:2], c(0.3, 0.6))
  expect_equal(v[3:4], rep(pi^2 / 3, 2))
  ybar <- colMeans(s$dat$Y[, 5:6])
  expect_equal(v[5:6], trigamma(1 / (1 / ybar + 1 / 5)))
  # large counts: tends to trigamma(r), the log-gamma mixing variance
  s$dat$Y[, 6] <- s$dat$Y[, 6] * 1e4
  expect_equal(FMGPT:::latent_residual_var(s$st, s$dat)[6], trigamma(5), tolerance = 1e-3)
})

test_that("standardized loadings are invariant to factor and continuous-trait scale", {
  s <- trunc_setup()
  L0 <- FMGPT:::standardized_loadings(s$st, s$dat)
  expect_true(all(abs(L0) < 1))
  # (Lambda, F) -> (Lambda D, F D^-1) leaves the likelihood and lambda* unchanged
  D <- c(0.2, 3, 7)
  st2 <- s$st
  st2$Lambda <- sweep(st2$Lambda, 2, D, `*`)
  st2$F_mat <- sweep(st2$F_mat, 2, D, `/`)
  expect_equal(FMGPT:::standardized_loadings(st2, s$dat), L0)
  # measuring a continuous trait in other units (y -> c y) leaves lambda* unchanged
  st3 <- s$st
  st3$Lambda[1, ] <- 10 * st3$Lambda[1, ]
  st3$mu[1] <- 10 * st3$mu[1]
  st3$tau2[1] <- 100 * st3$tau2[1]
  expect_equal(FMGPT:::standardized_loadings(st3, s$dat), L0)
})

test_that("squared standardized loadings are shares of latent variance", {
  s <- trunc_setup()
  F0 <- qr.Q(qr(cbind(1, s$st$F_mat)))[, -1] * sqrt(s$dat$n2)  # centred, uncorrelated
  s$st$F_mat <- F0
  s$st$mu[] <- 0
  L <- FMGPT:::standardized_loadings(s$st, s$dat)
  v <- FMGPT:::latent_residual_var(s$st, s$dat)
  V <- colSums(t(s$st$Lambda^2) * apply(F0, 2, function(f) mean((f - mean(f))^2))) + v
  expect_equal(rowSums(L^2), 1 - v / V)
  # an exploding binary loading has lambda* -> +-1, so epsilon alone cannot drop it
  s$st$Lambda[3, 1] <- 500
  expect_gt(abs(FMGPT:::standardized_loadings(s$st, s$dat)[3, 1]), 0.99)
})

test_that("min_loadings drops a factor that loads on a single trait", {
  s <- trunc_setup()
  st <- s$st
  st$Lambda[] <- 0.8
  st$Lambda[, 2] <- c(0, 0, 25, 0, 0, 0)  # single-trait binary factor
  st$Lambda[, 3] <- 1e-4
  out1 <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, "standardized", 1)
  expect_equal(ncol(out1$Lambda), 2)
  expect_equal(out1$Lambda, st$Lambda[, 1:2])
  out2 <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, "standardized", 2)
  expect_equal(out2$Lambda, st$Lambda[, 1, drop = FALSE])
  expect_equal(out2$F_mat, st$F_mat[, 1, drop = FALSE])
  # the raw rule of Bhattacharya and Dunson is the special case "raw", 1
  out3 <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6, "raw", 1)
  expect_equal(out3$Lambda, st$Lambda[, 1:2])
  # with nothing redundant a column is added, up to m_max
  st$Lambda[, 2:3] <- 0.8
  expect_equal(ncol(FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 6)$Lambda), 4)
  expect_equal(ncol(FMGPT:::adapt_factors(st, s$dat, s$pr, 0.1, 3)$Lambda), 3)
})

test_that("standardized and raw rules differ in the scale they read epsilon on", {
  s <- trunc_setup()
  st <- s$st
  st$Lambda[] <- 0
  st$Lambda[, 1] <- 1
  st$Lambda[3:4, 2] <- 0.4  # logit-scale 0.4 on two binary traits: lambda* ~ 0.2
  st$Lambda[1:2, 3] <- 0.4  # 0.4 on two continuous traits: lambda* ~ 0.3-0.4
  ls <- FMGPT:::standardized_loadings(st, s$dat)
  expect_lt(max(abs(ls[3:4, 2])), 0.25)
  expect_gt(min(abs(ls[1:2, 3])), 0.25)
  out_s <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.25, 6, "standardized", 1)
  expect_equal(out_s$Lambda, st$Lambda[, c(1, 3)])
  out_r <- FMGPT:::adapt_factors(st, s$dat, s$pr, 0.25, 6, "raw", 1)
  expect_equal(ncol(out_r$Lambda), 4)  # nothing redundant on the raw scale: adds one
})

test_that("truncation arguments are validated", {
  s <- trunc_setup(n2 = 60)
  Y <- s$dat$Y
  X <- matrix(rnorm(60 * 3), 60, 3)
  types <- s$dat$response_types
  expect_error(fmgpt(Y, types, X_hat = X, epsilon = 1.2, n_iter = 10, burnin = 5), "below 1")
  expect_error(fmgpt(Y, types, X_hat = X, min_loadings = 0, n_iter = 10, burnin = 5), "positive integer")
  expect_error(fmgpt(Y, types, X_hat = X, epsilon = -1, n_iter = 10, burnin = 5), "positive")
  expect_error(fmgpt(Y, types, X_hat = X, truncation = "foo", n_iter = 10, burnin = 5))
  expect_error(fmgpt_priors(nu_discrete = 0), "nu_discrete")
  fit <- fmgpt(Y, types, X_hat = X, epsilon = 1.2, truncation = "raw", min_loadings = 1,
               n_iter = 40, burnin = 20)
  expect_equal(fit$settings$truncation, "raw")
  expect_equal(dim(fit$draws$Lambda_std), dim(fit$draws$Lambda))
  ok <- !is.na(fit$draws$Lambda_std)
  expect_true(all(abs(fit$draws$Lambda_std[ok]) < 1))
})

test_that("nu_discrete sets the local shrinkage of binary and count rows only", {
  s <- trunc_setup()
  expect_equal(FMGPT:::nu_rows(s$dat, s$pr), rep(3, 6))
  pr <- fmgpt_priors(nu = 3, nu_discrete = 40)
  expect_equal(FMGPT:::nu_rows(s$dat, pr), c(3, 3, 40, 40, 40, 40))
})

# Geweke (2004) test of the loading-shrinkage block with row-specific nu: Lambda
# plays the role of the data. Marginal-conditional draws come from the prior;
# the successive-conditional chain alternates update_mgp() (phi, vartheta, a1,
# a2 | Lambda) with Lambda | phi, vartheta drawn from its prior.
test_that("Geweke test: multiplicative gamma process with nu_discrete", {
  skip_on_cran()
  skip_if_not_installed("coda")
  set.seed(77)
  s <- trunc_setup(n2 = 20, m = 3)
  dat <- s$dat
  pr <- fmgpt_priors(nu = 3, nu_discrete = 12, a1_prior = c(40, 10), a2_prior = c(40, 10))
  q <- dat$q
  m <- 3
  nu <- FMGPT:::nu_rows(dat, pr)
  rtg1 <- function(shape, rate) repeat { a <- rgamma(1, shape, rate); if (a > 1) return(a) }
  draw_lambda <- function(st) {
    prec <- sweep(st$phi, 2, cumprod(st$vartheta), `*`)
    matrix(rnorm(q * m, 0, sqrt(1 / prec)), q, m)
  }
  prior_draw <- function() {
    st <- list(a1 = rtg1(40, 10), a2 = rtg1(40, 10))
    st$vartheta <- c(rgamma(1, st$a1, 1), rgamma(m - 1, st$a2, 1))
    st$phi <- matrix(rgamma(q * m, nu / 2, nu / 2), q, m)
    st$Lambda <- draw_lambda(st)
    st
  }
  tf <- function(st) {
    c(phi_c = mean(st$phi[dat$idx_cont, ]), phi_d = mean(st$phi[dat$idx_disc, ]),
      lphi_c = mean(log(st$phi[dat$idx_cont, ])), lphi_d = mean(log(st$phi[dat$idx_disc, ])),
      vt1 = st$vartheta[1], vt2 = st$vartheta[2], a1 = st$a1, a2 = st$a2,
      L2c = mean(st$Lambda[dat$idx_cont, ]^2 * st$phi[dat$idx_cont, ]),
      L2d = mean(st$Lambda[dat$idx_disc, ]^2 * st$phi[dat$idx_disc, ]))
  }
  M <- 20000
  Tsc <- 40000
  mc <- t(replicate(M, tf(prior_draw())))
  st <- prior_draw()
  sc <- matrix(NA_real_, Tsc, ncol(mc))
  for (t in seq_len(Tsc)) {
    st <- FMGPT:::update_mgp(st, dat, pr)
    st$Lambda <- draw_lambda(st)
    sc[t, ] <- tf(st)
  }
  ess <- coda::effectiveSize(coda::mcmc(sc))
  z <- (colMeans(mc) - colMeans(sc)) / sqrt(apply(mc, 2, var) / M + apply(sc, 2, var) / ess)
  expect_true(all(abs(z) < 4.5), info = paste(colnames(mc), round(z, 2), collapse = " "))
  # the discrete rows really do use the lighter tail: E[log phi] differs by row type
  expect_gt(mean(mc[, "lphi_d"]) - mean(mc[, "lphi_c"]), 0.1)
})

test_that("communality is bounded and the separation check flags binary traits near 1", {
  s <- trunc_setup()
  h2 <- FMGPT:::communality(s$st, s$dat)
  expect_true(all(h2 >= 0 & h2 < 1))
  s$st$Lambda[3, 1] <- 50
  expect_gt(FMGPT:::communality(s$st, s$dat)[3], 0.99)
  H <- matrix(0.4, 50, 6)
  expect_silent(FMGPT:::check_separation(H, s$dat))
  H[1:20, 4] <- 0.99
  expect_warning(nm <- FMGPT:::check_separation(H, s$dat), "quasi-separation")
  expect_equal(nm, "y4")
  H[, 5] <- 0.99  # count traits are not flagged
  H[1:20, 4] <- 0.4
  expect_silent(FMGPT:::check_separation(H, s$dat))
})

test_that("added factors start at zero loadings or from the prior", {
  s <- trunc_setup()
  st <- s$st
  st$Lambda[] <- 0.8
  set.seed(1)
  z <- FMGPT:::add_factor(st, s$dat, s$pr, "zero")
  expect_equal(z$Lambda[, 4], rep(0, 6))
  expect_equal(z$Lambda[, 1:3], st$Lambda)
  set.seed(1)
  p <- FMGPT:::add_factor(st, s$dat, s$pr, "prior")
  expect_true(all(p$Lambda[, 4] != 0))
  for (nm in c("phi", "b", "U_beta", "B", "F_mat")) expect_equal(ncol(z[[nm]]), 4)
  expect_length(z$vartheta, 4)
  # a zero column is redundant at the next check, whatever epsilon
  expect_equal(ncol(FMGPT:::adapt_factors(z, s$dat, s$pr, 0.01, 6)$Lambda), 3)
})

test_that("a missing factor is added from m_init = 1 with zero-initialized columns", {
  skip_on_cran()
  set.seed(11)
  n2 <- 500
  F0 <- matrix(rnorm(n2 * 2), n2, 2)
  L0 <- cbind(c(0.9, 0.9, 0.9, 0, 0, 0), c(0, 0, 0, 0.9, 0.9, 0.9))
  Y <- F0 %*% t(L0) + matrix(rnorm(n2 * 6, 0, 0.5), n2, 6)
  fit <- fmgpt(Y, rep("continuous", 6), X_hat = matrix(rnorm(n2 * 3), n2, 3), m_init = 1,
               n_iter = 600, burnin = 300)
  expect_gte(min(fit$draws$m), 2)
  expect_equal(fit$settings$add_init, "zero")
})
