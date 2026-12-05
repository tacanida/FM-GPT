# Variational Bayes fit (fmgptvb), Phase 0: continuous phenotypes, plug-in GReX.

vb_case <- function(seed = 7, n2 = 300, q = 6, m = 2, genes = 5) {
  set.seed(seed)
  sim <- simulate_fmgpt(n1 = 60, n2 = n2, n_regions = 1, genes_per_region = genes,
                        snps_per_gene = 4, q = q, m = m, h2_factor = 0.2)
  dat <- prepare_data(sim$Y, sim$response_types, sim$grex_gwas, NULL, NULL, NULL, NULL, NULL,
                      "factor", FALSE)
  list(sim = sim, dat = dat, vd = vb_data(dat))
}

# Run CAVI at one grid point to tight convergence.
vb_converge <- function(vd, pr, m, pi1, pi2, n_sweeps = 400) {
  vs <- vb_set_pi(vb_init(vd, pr, m), pi1, pi2)
  for (i in seq_len(n_sweeps)) vs <- vb_sweep(vs, vd, pr)
  vs
}

test_that("gene block with one factor and pi2 = 1 reproduces varbvs", {
  skip_if_not_installed("varbvs")
  set.seed(11)
  n <- 200
  p <- 8
  Z <- matrix(rnorm(n * p), n, p)
  X <- Z %*% chol(0.5 * diag(p) + 0.5)       # correlated predictors
  X <- standardize_cols(X, "X")
  attributes(X) <- list(dim = c(n, p))
  y <- 0.4 * X[, 2] - 0.3 * X[, 6] + rnorm(n)
  y <- y - mean(y)
  s2 <- 0.05
  pi1 <- 0.2
  alpha0 <- runif(p)
  mu0 <- rnorm(p, 0, 0.1)
  g <- list(omega = alpha0, u = matrix(1, p, 1), mb = matrix(mu0, p, 1),
            vb = matrix(s2, p, 1), s2 = s2)
  XtX <- crossprod(X)
  Xty <- crossprod(X, y)
  for (it in 1:2000) {
    old <- g$omega
    g <- vb_gene_sweep(g, XtX, Xty, pi1, 1)
    if (max(abs(g$omega - old)) < 1e-13) break
  }
  ref <- varbvs::varbvs(X, NULL, y, family = "gaussian", sigma = 1, sa = s2,
                        logodds = log10(pi1 / (1 - pi1)), update.sigma = FALSE,
                        update.sa = FALSE, alpha = alpha0, mu = mu0, tol = 1e-13,
                        maxiter = 1e5, verbose = FALSE)
  expect_equal(g$omega, unname(drop(ref$alpha)), tolerance = 1e-8)
  expect_equal(drop(g$mb), unname(drop(ref$mu)), tolerance = 1e-8)
  expect_equal(drop(g$vb), unname(drop(ref$s)), tolerance = 1e-10)
})

test_that("gene update equals the exact conditional of (I_j, U_j, b_j)", {
  # Brute force from the n-level marginal likelihoods N(R_l; 0, I + U s2 x x').
  set.seed(5)
  n <- 25
  m <- 2
  x <- rnorm(n)
  R <- cbind(0.5 * x + rnorm(n), rnorm(n))
  s2 <- 0.3
  pi1 <- 0.3
  pi2 <- 0.6
  ldmv <- function(r, S) {
    cS <- chol(S)
    -sum(log(diag(cS))) - 0.5 * sum(backsolve(cS, r, transpose = TRUE)^2)
  }
  lml <- sapply(1:m, function(l) c(off = ldmv(R[, l], diag(n)),
                                   on = ldmv(R[, l], diag(n) + s2 * tcrossprod(x))))
  states <- as.matrix(expand.grid(rep(list(0:1), m)))
  lw1 <- apply(states, 1, function(U) {
    log(pi1) + sum(ifelse(U == 1, log(pi2) + lml["on", ], log(1 - pi2) + lml["off", ]))
  })
  lw0 <- log(1 - pi1) + sum(lml["off", ])
  lse <- function(v) max(v) + log(sum(exp(v - max(v))))
  p_I <- exp(lse(lw1) - lse(c(lw0, lw1)))
  p_U <- sapply(1:m, function(l) exp(lse(lw1[states[, l] == 1]) - lse(lw1)))

  g <- list(omega = 0.5, u = matrix(0.5, 1, m), mb = matrix(0, 1, m), vb = matrix(s2, 1, m),
            s2 = s2)
  g <- vb_gene_sweep(g, matrix(sum(x^2)), matrix(crossprod(x, R), 1), pi1, pi2)
  expect_equal(g$omega, p_I, tolerance = 1e-10)
  expect_equal(drop(g$u), p_U, tolerance = 1e-10)
  # slab posterior given inclusion
  expect_equal(drop(g$vb), rep(1 / (sum(x^2) + 1 / s2), m))
  expect_equal(drop(g$mb), drop(crossprod(x, R)) / (sum(x^2) + 1 / s2))
})

test_that("the objective never decreases and every grid point converges", {
  cs <- vb_case()
  fit <- fmgptvb(cs$sim$Y, cs$sim$response_types, X_hat = cs$sim$grex_gwas, m = 2,
                 keep_fits = TRUE)
  expect_s3_class(fit, "fmgptvb")
  expect_equal(fit$elbo_decreases, 0L)
  expect_true(all(fit$grid$converged))
  expect_equal(sum(fit$grid$w), 1)
  for (f in fit$fits) {
    d <- diff(f$elbo_trace)
    expect_true(all(d > -1e-8 * abs(f$elbo)))
  }
})

test_that("each block is at a maximum of the objective after convergence", {
  cs <- vb_case(seed = 3)
  pr <- fmgpt_priors()
  vs <- vb_converge(cs$vd, pr, 2, 0.3, 0.7)
  e0 <- as.numeric(vb_elbo(vs, cs$vd, pr))
  set.seed(1)
  perturb <- list(
    EF = function(v) { v$EF <- v$EF + 1e-2 * rnorm(length(v$EF)); v },
    VF = function(v) { v$VF <- v$VF * 1.05; v },
    th_m = function(v) { v$th_m[2, ] <- v$th_m[2, ] + 1e-2; v },
    th_V = function(v) { v$th_V[, , 3] <- v$th_V[, , 3] * 1.05; v },
    psi = function(v) { v$psi_b <- v$psi_b * 1.02; v },
    phi = function(v) { v$phi_b <- v$phi_b * 1.05; v },
    vartheta = function(v) { v$vt_b <- v$vt_b * 1.05; v },
    a1 = function(v) { v$a1 <- v$a1 * 1.05; v },
    s2 = function(v) { v$gene$s2 <- v$gene$s2 * 1.05; v },
    omega = function(v) { v$gene$omega <- pmin(pmax(v$gene$omega + 0.01, 1e-6), 1 - 1e-6); v },
    mb = function(v) { v$gene$mb <- v$gene$mb + 1e-2; v },
    vb = function(v) { v$gene$vb <- v$gene$vb * 1.05; v }
  )
  for (nm in names(perturb)) {
    e1 <- as.numeric(vb_elbo(perturb[[nm]](vs), cs$vd, pr))
    expect_lt(e1, e0 + 1e-8, label = nm)
  }
})

test_that("fmgptvb finds the causal gene and recovers B Lambda'", {
  cs <- vb_case(seed = 21, n2 = 800, genes = 6)
  sim <- cs$sim
  fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2)
  expect_gt(min(fit$pip[sim$causal]), 0.95)
  expect_lt(max(fit$pip[!sim$causal]), 0.5)
  # truth on the scale of standardized GReX and phenotypes
  sx <- apply(sim$grex_gwas, 2, sd)
  sy <- apply(sim$Y, 2, sd)
  truth <- (sim$B * sx) %*% t(sim$Lambda / sy)
  expect_gt(cor(as.vector(truth), as.vector(fit$BLambda)), 0.95)
})

test_that("fmgptvb rejects inputs it does not support yet", {
  set.seed(2)
  sim <- simulate_fmgpt(n1 = 50, n2 = 100, n_regions = 1, genes_per_region = 3,
                        snps_per_gene = 3, q = 4, m = 1,
                        response_types = c("continuous", "binary", "continuous", "continuous"))
  expect_error(fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas), "continuous")
  y <- sim$Y[, -2]
  rt <- rep("continuous", 3)
  expect_error(fmgptvb(y, rt, Z_ref = sim$Z_ref, X_ref = sim$X_ref, Z_gwas = sim$Z_gwas,
                       snp_gene = sim$snp_gene), "plug-in")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, covariates = matrix(rnorm(100), 100)),
               "covariates")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, m = 5), "at most")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, pi1_grid = c(0, 0.5)), "pi1_grid")
})
