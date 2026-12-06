# Variational Bayes fit (fmgptvb): continuous, binary and count phenotypes,
# plug-in GReX, covariates at factor or trait level.

mixed_types <- c("continuous", "continuous", "binary", "binary", "count", "count")

vb_case <- function(seed = 7, n2 = 300, q = 6, m = 2, genes = 5,
                    types = rep("continuous", q), n_cov = 0, cov_level = "factor",
                    joint = FALSE, n1 = 60) {
  set.seed(seed)
  sim <- simulate_fmgpt(n1 = n1, n2 = n2, n_regions = 1, genes_per_region = genes,
                        snps_per_gene = 4, q = q, m = m, h2_factor = 0.2,
                        response_types = types, n_covariates = n_cov,
                        covariate_level = cov_level)
  dat <- if (joint) {
    prepare_data(sim$Y, sim$response_types, NULL, sim$Z_ref, sim$X_ref, sim$Z_gwas,
                 sim$snp_gene, sim$covariates, cov_level, FALSE)
  } else {
    prepare_data(sim$Y, sim$response_types, sim$grex_gwas, NULL, NULL, NULL, NULL,
                 sim$covariates, cov_level, FALSE)
  }
  pr <- fmgpt_priors()
  vd <- vb_data(dat, pr)
  vd$pairs <- vb_pairs(m)
  list(sim = sim, dat = dat, vd = vd, pr = pr, m = m)
}

# Run CAVI at one grid point for a fixed number of sweeps.
vb_converge <- function(cs, pi1, pi2, n_sweeps = 400) {
  vs <- vb_set_pi(vb_init(cs$vd, cs$dat, cs$pr, cs$m), pi1, pi2)
  for (i in seq_len(n_sweeps)) vs <- vb_sweep(vs, cs$vd, cs$pr)
  vs
}

# Objective decreases from small changes to every block at a converged state.
vb_perturbations <- function(vd) {
  out <- list(
    EF = function(v) { v$EF <- v$EF + 1e-2 * rnorm(length(v$EF)); v },
    VF = function(v) { v$VFpack <- v$VFpack * 1.05; v },
    th_m = function(v) { v$th_m[2, ] <- v$th_m[2, ] + 1e-2; v },
    th_V = function(v) { v$th_V[, , 3] <- v$th_V[, , 3] * 1.05; v },
    phi = function(v) { v$phi_b <- v$phi_b * 1.05; v },
    vartheta = function(v) { v$vt_b <- v$vt_b * 1.05; v },
    a1 = function(v) { v$a1 <- v$a1 * 1.05; v },
    s2 = function(v) { v$gene$s2 <- v$gene$s2 * 1.05; v },
    omega = function(v) { v$gene$omega <- pmin(pmax(v$gene$omega + 0.01, 1e-6), 1 - 1e-6); v },
    mb = function(v) { v$gene$mb <- v$gene$mb + 1e-2; v },
    vb = function(v) { v$gene$vb <- v$gene$vb * 1.05; v }
  )
  if (length(vd$idx_cont)) out$psi <- function(v) { v$psi_b <- v$psi_b * 1.02; v }
  if (length(vd$idx_disc)) {
    out$pg_c <- function(v) { v$pgc[, vd$idx_disc] <- v$pgc[, vd$idx_disc] * 1.05; v }
  }
  if (length(vd$idx_count)) {
    out$r_up <- function(v) { v$r[vd$idx_count] <- v$r[vd$idx_count] * 1.05; v }
    out$r_down <- function(v) { v$r[vd$idx_count] <- v$r[vd$idx_count] / 1.05; v }
  }
  if (vd$d_f > 0) {
    out$alpha_f <- function(v) { v$al_m <- v$al_m + 1e-2; v }
    out$alpha_V <- function(v) { v$al_V <- v$al_V * 1.05; v }
  }
  if (isTRUE(vd$joint)) {
    gx <- function(f) function(v) vb_grex_refresh(f(v), vd)
    out$gamma_nu <- gx(function(v) { v$grex$nu <- pmin(pmax(v$grex$nu + 0.01, 1e-6), 1 - 1e-6); v })
    out$gamma_nu_down <- gx(function(v) { v$grex$nu <- pmin(pmax(v$grex$nu - 0.01, 1e-6), 1 - 1e-6); v })
    out$gamma_m <- gx(function(v) { v$grex$mg <- v$grex$mg + 1e-3; v })
    out$gamma_v <- gx(function(v) { v$grex$vg <- v$grex$vg * 1.05; v })
    out$sigma2 <- function(v) { v$grex$sigma2 <- v$grex$sigma2 * 1.02; v }
    out$upsilon2 <- function(v) { v$grex$ups2 <- v$grex$ups2 * 1.05; v }
    out$pi_gamma <- function(v) { v$grex$pa <- v$grex$pa * 1.05; v }
  }
  out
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
  cases <- list(vb_case(),
                vb_case(seed = 12, types = mixed_types, n_cov = 2),
                vb_case(seed = 13, types = mixed_types, n_cov = 2, cov_level = "trait"))
  for (cs in cases) {
    sim <- cs$sim
    fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
                   covariate_level = cs$dat$cov_level, m = 2, keep_fits = TRUE,
                   pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8))
    expect_s3_class(fit, "fmgptvb")
    expect_equal(fit$elbo_decreases, 0L)
    expect_true(all(fit$grid$converged))
    expect_equal(sum(fit$grid$w), 1)
    for (f in fit$fits) {
      d <- diff(f$elbo_trace)
      expect_true(all(d > -1e-8 * abs(f$elbo)))
    }
  }
})

test_that("results do not depend on cores", {
  skip_on_os("windows")
  cs <- vb_case(seed = 14, types = mixed_types)
  sim <- cs$sim
  f1 <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2,
                pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8))
  f2 <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2,
                pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8), cores = 2)
  expect_identical(f1$pip, f2$pip)
  expect_identical(f1$BLambda, f2$BLambda)
})

test_that("each block is at a maximum of the objective after convergence", {
  cases <- list(
    continuous = vb_case(seed = 3),
    mixed_factor_cov = vb_case(seed = 4, types = mixed_types, n_cov = 2),
    mixed_trait_cov = vb_case(seed = 5, types = mixed_types, n_cov = 2, cov_level = "trait"),
    joint = vb_case(seed = 6, joint = TRUE),
    joint_mixed_cov = vb_case(seed = 8, types = mixed_types, n_cov = 2, joint = TRUE)
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    vs <- vb_converge(cs, 0.3, 0.7)
    # tilts at their optimum for the final moments (the sweep ends with q(F))
    vs <- vb_update_pg(vs, cs$vd)
    e0 <- as.numeric(vb_elbo(vs, cs$vd, cs$pr))
    set.seed(1)
    pert <- vb_perturbations(cs$vd)
    for (p in names(pert)) {
      e1 <- as.numeric(vb_elbo(pert[[p]](vs), cs$vd, cs$pr))
      expect_lt(e1, e0 + 1e-6, label = paste(nm, p))
    }
  }
})

test_that("the Polya-Gamma bound is exact without variance and a bound otherwise", {
  set.seed(9)
  th <- rnorm(20, 0, 2)
  y <- rbinom(20, 1, plogis(th))
  expect_equal(vb_pg_bound(y, 1, th, th^2, abs(th)), dbinom(y, 1, plogis(th), log = TRUE))
  r <- 4
  yc <- rnbinom(20, size = r, prob = 1 - plogis(th))
  lc <- lgamma(yc + r) - lgamma(r) - lgamma(yc + 1)
  exact <- dnbinom(yc, size = r, prob = 1 - plogis(th), log = TRUE)
  expect_equal(vb_pg_bound(yc, yc + r, th, th^2, abs(th), lc), exact)
  # with Gaussian theta (sd 1), the bound at the optimal tilt is below E[log p]
  z <- qnorm(ppoints(2000))
  for (i in 1:5) {
    tt <- th[i] + z
    e_exact <- mean(dbinom(y[i], 1, plogis(tt), log = TRUE))
    b <- vb_pg_bound(y[i], 1, th[i], th[i]^2 + 1, sqrt(th[i]^2 + 1))
    expect_lt(b, e_exact)
    expect_lt(vb_pg_bound(y[i], 1, th[i], th[i]^2 + 1, sqrt(th[i]^2 + 1) * 1.3), b)
  }
})

test_that("the r update maximizes the objective over r", {
  cs <- vb_case(seed = 4, types = mixed_types)
  vs <- vb_converge(cs, 0.3, 0.7, n_sweeps = 50)
  mom <- vb_theta_moments(vs, cs$vd)
  vs <- vb_update_pg(vs, cs$vd, mom)
  vs <- vb_update_r(vs, cs$vd, cs$pr, mom)
  e0 <- as.numeric(vb_elbo(vs, cs$vd, cs$pr))
  for (k in cs$vd$idx_count) {
    for (f in c(0.9, 0.99, 1.01, 1.1)) {
      v <- vs
      v$r[k] <- v$r[k] * f
      expect_lt(as.numeric(vb_elbo(v, cs$vd, cs$pr)), e0)
    }
  }
})

test_that("the F/mu shift and the r/mu ridge move do not decrease the objective", {
  cs <- vb_case(seed = 6, types = mixed_types, n_cov = 2)
  vs <- vb_converge(cs, 0.3, 0.7, n_sweeps = 3)
  e0 <- as.numeric(vb_elbo(vs, cs$vd, cs$pr))
  vs1 <- vb_shift_F_mu(vs, cs$vd, cs$pr)
  e1 <- as.numeric(vb_elbo(vs1, cs$vd, cs$pr))
  expect_gte(e1, e0 - 1e-8)
  # the shift leaves E[theta] unchanged
  expect_equal(vb_theta_moments(vs1, cs$vd)$Eth, vb_theta_moments(vs, cs$vd)$Eth)
  # a second shift finds nothing more to gain
  e2 <- as.numeric(vb_elbo(vb_shift_F_mu(vs1, cs$vd, cs$pr), cs$vd, cs$pr))
  expect_equal(e2, e1, tolerance = 1e-10)
  vs2 <- vb_ridge_r_mu(vs1, cs$vd, cs$pr)
  expect_gte(as.numeric(vb_elbo(vs2, cs$vd, cs$pr)), e1 - 1e-8)
  k <- cs$vd$idx_count
  expect_equal(vs2$th_m[k, 1] + log(vs2$r[k]), vs1$th_m[k, 1] + log(vs1$r[k]))
})

test_that("the F kernel matches dense per-person solves", {
  set.seed(8)
  n <- 30
  m <- 3
  pairs <- vb_pairs(m)
  A <- lapply(1:n, function(i) crossprod(matrix(rnorm(m * m), m)))
  M <- t(vapply(A, vb_pack, numeric(nrow(pairs)), pairs = pairs))
  H <- matrix(rnorm(n * m), n)
  res <- vb_F_kernel(M, H)
  for (i in c(1, 17, n)) {
    V <- solve(diag(m) + A[[i]])
    expect_equal(res$EF[i, ], drop(V %*% H[i, ]))
    expect_equal(vb_unpack(res$VFpack[i, ], pairs, m), V)
  }
  expect_equal(res$logdet, sum(vapply(A, function(a) -determinant(diag(m) + a)$modulus, 0)))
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
                        snps_per_gene = 3, q = 4, m = 1)
  y <- sim$Y
  rt <- sim$response_types
  expect_error(fmgptvb(y, rt, Z_ref = sim$Z_ref, X_ref = sim$X_ref, Z_gwas = sim$Z_gwas), "Supply")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, m = 5), "at most")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, pi_method = "grid", pi1_grid = c(0, 0.5)), "pi1_grid")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, m_max = 5), "at most")
  expect_error(fmgptvb(y, rt, X_hat = sim$grex_gwas, epsilon = 1), "epsilon")
})

test_that("fmgptvb recovers the mixed-type example with covariates", {
  skip_on_cran()
  ex <- readRDS(system.file("extdata", "fmgpt_example.rds", package = "FMGPT"))
  d <- ex$data
  fit <- fmgptvb(d$Y, d$response_types, X_hat = d$X_hat, covariates = d$covariates, m = 2,
                 cores = 2)
  expect_equal(fit$elbo_decreases, 0L)
  causal <- ex$truth$causal
  expect_gt(min(fit$pip[causal]), 0.95)
  expect_lt(max(fit$pip[!causal]), 0.5)
  expect_gt(cor(as.vector(ex$truth$gene_trait), as.vector(fit$BLambda)), 0.95)
  # NB mean r exp(mu) is identified even where r and mu separately are not
  k <- which(d$response_types == "count")
  expect_equal(unname(log(fit$r[k]) + fit$mu[k]), unname(log(ex$truth$r) + ex$truth$mu[k]),
               tolerance = 0.15)
})

# ---- choice of the number of factors -------------------------------------------

# Covariance of the factors of person i, unpacked from VFpack.
vb_VF_i <- function(vs, i) vb_unpack(vs$VFpack[i, ], vb_pairs(vs$m), vs$m)

test_that("keeping columns subsets every factor-indexed block", {
  for (cs in list(vb_case(seed = 31, m = 3),
                  vb_case(seed = 32, m = 3, types = mixed_types, n_cov = 2))) {
    vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 30)
    keep <- c(1L, 3L)
    vk <- vb_keep_columns(vs, cs$vd, keep)
    expect_equal(vk$m, 2L)
    expect_equal(vb_Lambda(vk, cs$vd), vb_Lambda(vs, cs$vd)[, keep])
    expect_equal(vk$EF, vs$EF[, keep])
    for (i in c(1L, 17L)) expect_equal(vb_VF_i(vk, i), vb_VF_i(vs, i)[keep, keep])
    lam <- cs$vd$ne + keep
    expect_equal(vk$th_V[, , 4], vs$th_V[c(vb_eta_idx(cs$vd), lam), c(vb_eta_idx(cs$vd), lam), 4])
    expect_equal(vb_EB(vk$gene), vb_EB(vs$gene)[, keep])
    if (cs$vd$d_f > 0) expect_equal(vk$al_m, vs$al_m[, keep])
    # identity when all columns are kept
    expect_equal(vb_keep_columns(vs, cs$vd, 1:3)[c("EF", "VFpack", "th_m", "th_V", "gene")],
                 vs[c("EF", "VFpack", "th_m", "th_V", "gene")])
    # CAVI runs from the reduced state without the objective going down
    vd2 <- cs$vd
    vd2$pairs <- vb_pairs(2)
    f <- vb_fit_one(vk, vd2, cs$pr, list(tol = 1e-4, tol_elbo = 1e-7, max_iter = 50L))
    expect_equal(f$elbo_decreases, 0L)
  }
})

test_that("an added column starts from the residual and recovers a missing factor", {
  cs <- vb_case(seed = 33, n2 = 600, q = 8, m = 2)
  cs1 <- cs
  cs1$m <- 1L
  cs1$vd$pairs <- vb_pairs(1)
  vs1 <- vb_converge(cs1, 0.3, 0.5, n_sweeps = 200)
  va <- vb_add_column(vs1, cs1$vd)
  expect_equal(va$m, 2L)
  expect_equal(va$EF[, 1], vs1$EF[, 1])
  expect_equal(dim(va$th_V), c(cs$vd$ne + 2L, cs$vd$ne + 2L, 8L))
  expect_equal(vb_VF_i(va, 5)[1, 1], vb_VF_i(vs1, 5)[1, 1])
  expect_equal(vb_VF_i(va, 5)[1, 2], 0)
  # the new factor is nearly uncorrelated with the old one
  expect_lt(abs(cor(va$EF[, 1], va$EF[, 2])), 0.2)
  ctrl <- list(tol = 1e-4, tol_elbo = 1e-7, max_iter = 500L)
  f1 <- vb_fit_one(vs1, cs1$vd, cs$pr, ctrl)
  f2 <- vb_fit_one(va, cs$vd, cs$pr, ctrl)
  expect_equal(f2$elbo_decreases, 0L)
  expect_gt(f2$elbo, f1$elbo + 10)
  # the two-factor fit spans the true loadings
  L <- vb_Lambda(f2, cs$vd)
  fit_true <- lm.fit(L, cs$sim$Lambda)
  expect_gt(1 - sum(fit_true$residuals^2) / sum(scale(cs$sim$Lambda, scale = FALSE)^2), 0.8)
})

test_that("the loading rule flags an empty column", {
  cs <- vb_case(seed = 34, m = 2)
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 50)
  vs <- vb_add_column(vs, cs$vd)
  vs$th_m[, cs$vd$ne + 3L] <- 1e-4
  eff <- vb_effective_columns(vs, cs$vd, cs$dat, 0.1, 2L)
  expect_equal(eff, c(TRUE, TRUE, FALSE))
})

test_that("fmgptvb chooses the true number of factors", {
  skip_on_cran()
  for (true_m in 1:3) {
    set.seed(40 + true_m)
    sim <- simulate_fmgpt(n1 = 100, n2 = 600, n_regions = 1, genes_per_region = 5,
                          snps_per_gene = 4, q = 8, m = true_m, h2_factor = 0.2)
    for (how in c("forward", "overfit")) {
      fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m_select = how,
                     m_max = 6, cores = 2, pi_method = "grid", pi1_grid = c(0.1, 0.3, 0.6), pi2_grid = c(0.3, 0.8))
      expect_equal(fit$m, true_m)
      expect_equal(fit$settings$m, true_m)
      expect_equal(ncol(fit$Lambda), true_m)
      expect_equal(fit$elbo_decreases, 0L)
      tab <- fit$m_selection
      expect_equal(sum(tab$chosen), 1L)
      expect_equal(tab$m[tab$chosen], true_m)
      expect_equal(tab$evidence[tab$chosen], max(tab$evidence[tab$accepted]))
      # a rejected candidate never had higher evidence than the choice
      expect_true(all(tab$evidence[!tab$accepted] <= tab$evidence[tab$chosen] |
                        tab$m_effective[!tab$accepted] < tab$m[!tab$accepted]))
      # q(m) over the effective factors tried, its mode at the choice
      expect_equal(sum(fit$q_m), 1)
      expect_setequal(as.integer(names(fit$q_m)), unique(tab$m_effective[tab$m_effective >= 1]))
      expect_equal(names(which.max(fit$q_m)), as.character(true_m))
      # only a rejected step can have been stopped early
      expect_type(tab$stopped_early, "logical")
      expect_false(any(tab$accepted & tab$stopped_early))
    }
  }
})

test_that("the ELBO is computed lazily; forecast rejection stops only below the bar", {
  ctrl <- list(tol = 1e-4, tol_elbo = 1e-7, max_iter = 2000L)
  for (cs in list(vb_case(seed = 21), vb_case(seed = 12, types = mixed_types))) {
    vs <- vb_set_pi(vb_init(cs$vd, cs$dat, cs$pr, cs$m), 0.3, 0.5)
    full <- vb_fit_one(vs, cs$vd, cs$pr, ctrl)
    expect_true(full$converged)
    expect_false(full$stopped_early)
    # the trace holds the sweeps where the ELBO was computed; convergence is
    # judged on two consecutive ones, and the reported ELBO is the state's
    sw <- attr(full$elbo_trace, "sweep")
    expect_equal(length(sw), length(full$elbo_trace))
    expect_equal(tail(sw, 2), full$iter - 1:0)
    expect_lt(length(sw), full$iter)
    expect_equal(full$elbo, as.numeric(vb_elbo(full, cs$vd, cs$pr)))
    expect_true(all(diff(full$elbo_trace) > -1e-8 * abs(full$elbo)))
    # a bar far below the optimum never stops the fit and changes nothing
    low <- vb_fit_one(vs, cs$vd, cs$pr, ctrl, reject_below = full$elbo - 1e6)
    expect_false(low$stopped_early)
    expect_equal(low$elbo, full$elbo)
    expect_equal(low$gene$omega, full$gene$omega)
    # a bar above the optimum stops it at the first forecast
    high <- vb_fit_one(vs, cs$vd, cs$pr, ctrl, reject_below = full$elbo + 1)
    expect_true(high$stopped_early)
    expect_false(high$converged)
    expect_equal(high$iter, 20L)
  }
})

test_that("early_reject makes the choice of m cheaper, not different", {
  set.seed(201)
  sim <- simulate_fmgpt(n1 = 100, n2 = 600, n_regions = 1, genes_per_region = 5,
                        snps_per_gene = 4, q = 8, m = 2, h2_factor = 0.2)
  on <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m_max = 6, n_draws = 0)
  off <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m_max = 6, n_draws = 0,
                 early_reject = FALSE)
  expect_equal(on$m, 2L)
  expect_equal(off$m, 2L)
  expect_true(on$settings$early_reject)
  expect_false(off$settings$early_reject)
  ton <- on$m_selection
  toff <- off$m_selection
  expect_equal(sum(ton$stopped_early), 1L)
  expect_false(ton$accepted[ton$stopped_early])
  expect_false(any(toff$stopped_early))
  expect_lt(sum(ton$sweeps), sum(toff$sweeps))
  # the accepted steps are the same fits
  expect_equal(ton$evidence[ton$accepted], toff$evidence[toff$accepted])
  expect_equal(on$pip, off$pip, tolerance = 1e-4)
  expect_equal(names(which.max(on$q_m)), "2")
  expect_error(fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, early_reject = NA),
               "early_reject")
})

test_that("a given m skips the selection", {
  cs <- vb_case(seed = 35)
  sim <- cs$sim
  fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2,
                 pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8))
  expect_null(fit$m_selection)
  expect_null(fit$q_m)
  expect_false(any(grepl("q(m)", capture.output(print(fit)), fixed = TRUE)))
  expect_equal(fit$m, 2L)
})

test_that("q(m) is the normalized exp(evidence), the largest per number of effective factors", {
  tried <- data.frame(m = c(1L, 2L, 3L, 3L, 4L), m_effective = c(1L, 2L, 3L, 2L, 0L),
                      evidence = c(-120, -100, -101, -99, -50))
  q <- vb_q_m(tried)
  ev <- c(-120, -99, -101)  # m_eff 2 keeps -99 (the m = 3 fit with an empty column); m_eff 0 dropped
  expect_equal(names(q), c("1", "2", "3"))
  expect_equal(unname(q), exp(ev - max(ev)) / sum(exp(ev - max(ev))))
  expect_null(vb_q_m(tried[5, ]))
})

# ---- joint GReX mode -------------------------------------------------------------

test_that("the reference-only cis-SNP fit reproduces varbvs for each gene", {
  skip_if_not_installed("varbvs")
  cs <- vb_case(seed = 51, joint = TRUE, n1 = 150)
  vd <- cs$vd
  gx <- vd$gx
  gr <- vd$grex0
  # fixed hyperparameters; pa = pb gives prior log-odds 0
  gr$pa[] <- 3
  gr$pb[] <- 3
  set.seed(2)
  gr$nu <- runif(gx$G)
  gr$mg <- rnorm(gx$G, 0, 0.1)
  gr0 <- gr
  for (it in 1:5000) {
    old <- gr$nu
    gr <- vb_grex_sweep(gr, vd, cs$pr, matrix(0, gx$p, 1), numeric(gx$p),
                        matrix(0, gx$G, 1), update_hyper = FALSE)
    if (max(abs(gr$nu - old)) < 1e-13) break
  }
  Zr <- cs$dat$gx$Z_ref
  Xr <- cs$dat$gx$X_ref
  for (j in seq_len(gx$p)) {
    S <- vd$genes[[j]]
    Zj <- Zr[, S]
    attributes(Zj) <- list(dim = dim(Zj))
    ref <- varbvs::varbvs(Zj, NULL, as.vector(Xr[, j]), family = "gaussian",
                          sigma = gr$sigma2[j], sa = gr$ups2[j], logodds = 0,
                          update.sigma = FALSE, update.sa = FALSE, alpha = gr0$nu[S],
                          mu = gr0$mg[S], tol = 1e-13, maxiter = 1e5, verbose = FALSE)
    expect_equal(gr$nu[S], unname(drop(ref$alpha)), tolerance = 1e-7)
    expect_equal(gr$mg[S], unname(drop(ref$mu)), tolerance = 1e-7)
    expect_equal(gr$vg[S], unname(drop(ref$s)), tolerance = 1e-10)
  }
})

test_that("the factor term of the objective is the expectation over q(Gamma) and q(B)", {
  cs <- vb_case(seed = 52, joint = TRUE, genes = 3, n2 = 120)
  vd <- cs$vd
  vd$pairs <- vb_pairs(cs$m)
  vs <- vb_converge(cs, 0.5, 0.7, n_sweeps = 30)
  # spread q(gamma) out so its variance matters
  vs$grex$nu <- pmin(pmax(vs$grex$nu, 0.3), 0.8)
  vs$grex$vg <- vs$grex$vg * 50
  vs <- vb_grex_refresh(vs, vd)
  g <- vs$gene
  gx <- vd$gx
  set.seed(3)
  S <- 4000
  acc <- 0
  for (s in seq_len(S)) {
    gam <- rbinom(gx$G, 1, vs$grex$nu) * rnorm(gx$G, vs$grex$mg, sqrt(vs$grex$vg))
    I <- rbinom(vd$p, 1, g$omega)
    U <- matrix(rbinom(length(g$u), 1, g$u), vd$p)
    B <- I * U * matrix(rnorm(length(g$mb), g$mb, sqrt(g$vb)), vd$p)
    Xs <- vd$ZG %*% gamma_matrix(gam, gx$snp_gene, vd$p)
    acc <- acc + sum((vs$EF - Xs %*% B)^2)
  }
  mc <- acc / S
  R <- vs$EF - vb_X(vs, vd) %*% vb_EB(g)
  exact <- sum(R^2) + sum(diag(vb_XtX(vs, vd)) * vb_VarB(g)) + sum(vs$Dg * rowSums(vb_EB(g)^2))
  expect_equal(mc, exact, tolerance = 0.01)
})

test_that("joint-mode fits never decrease the objective and find the causal gene", {
  for (cs in list(vb_case(seed = 53, joint = TRUE, n2 = 600, n1 = 150),
                  vb_case(seed = 54, joint = TRUE, n2 = 600, n1 = 150, types = mixed_types,
                          n_cov = 2, cov_level = "trait"))) {
    sim <- cs$sim
    fit <- fmgptvb(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                   Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene, covariates = sim$covariates,
                   covariate_level = cs$dat$cov_level, m = 2, keep_fits = TRUE,
                   pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8))
    expect_equal(fit$elbo_decreases, 0L)
    expect_true(all(fit$grid$converged))
    for (f in fit$fits) expect_true(all(diff(f$elbo_trace) > -1e-8 * abs(f$elbo)))
    expect_gt(min(fit$pip[sim$causal]), 0.9)
    expect_equal(fit$mode, "joint")
    expect_length(fit$gamma, ncol(sim$Z_ref))
    expect_length(fit$pip_snp, ncol(sim$Z_ref))
    expect_true(all(fit$pip_snp >= 0 & fit$pip_snp <= 1))
    expect_equal(dim(fit$X_hat), dim(sim$grex_gwas))
    expect_gt(min(diag(cor(fit$X_hat, sim$grex_gwas))), 0.6)
  }
})

test_that("choosing m works in joint mode", {
  skip_on_cran()
  cs <- vb_case(seed = 55, joint = TRUE, n2 = 600, n1 = 150, q = 8)
  sim <- cs$sim
  fit <- fmgptvb(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                 Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene, cores = 2,
                 pi_method = "grid", pi1_grid = c(0.1, 0.5), pi2_grid = c(0.3, 0.8))
  expect_equal(fit$m, 2L)
  expect_equal(fit$elbo_decreases, 0L)
})

# ---- C++ kernels against plain-R references ----------------------------------------

test_that("theta moments and the q(t_k) update match plain R", {
  cs <- vb_case(seed = 61, types = mixed_types, n_cov = 2, cov_level = "trait")
  vd <- cs$vd
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 10)
  ED <- cbind(vd$Dfix, vs$EF)
  lam <- vb_lam_idx(vs, vd)
  pw <- vb_pack_w(vd$pairs)
  Eth2 <- matrix(0, vd$n, vd$q)
  for (k in seq_len(vd$q)) {
    Ett <- vs$th_V[, , k] + tcrossprod(vs$th_m[k, ])
    Eth2[, k] <- rowSums((ED %*% Ett) * ED) +
      drop(vs$VFpack %*% (vb_pack(Ett[lam, lam, drop = FALSE], vd$pairs) * pw))
  }
  mom <- vb_theta_moments(vs, vd)
  expect_equal(mom$Eth, ED %*% t(vs$th_m))
  expect_equal(mom$Eth2, Eth2)

  up <- vb_update_theta(vs, vd, cs$pr)
  wt <- vb_weights(vs, vd)
  Ephi <- vb_Ephi(vs)
  Eeta <- vb_Eeta(vs)
  for (k in seq_len(vd$q)) {
    w <- wt$W[, k]
    P <- crossprod(ED, w * ED)
    P[lam, lam] <- P[lam, lam] + vb_unpack(colSums(w * vs$VFpack), vd$pairs, vs$m)
    diag(P) <- diag(P) + c(1 / cs$pr$mu_var, rep(1 / cs$pr$alpha_var, vd$dt), Ephi[k, ] * Eeta)
    V <- solve(P)
    expect_equal(up$th_V[, , k], V, tolerance = 1e-10)
    expect_equal(up$th_m[k, ], drop(V %*% crossprod(ED, wt$WY[, k])), tolerance = 1e-10)
  }
})

test_that("both forms of the count sum agree, with their derivatives", {
  set.seed(62)
  y <- rnbinom(500, size = 3, mu = 40)
  y[1:10] <- 0
  tu <- table(y[y > 0])
  t <- seq_len(max(y)) - 1
  tab <- list(use_table = TRUE, t = t, N = vapply(t, function(tt) sum(y > tt), 0))
  val <- list(use_table = FALSE, u = as.numeric(names(tu)), c = as.numeric(tu))
  for (r in c(0.3, 2, 25)) {
    exact <- sum(lgamma(y + r) - lgamma(r))
    expect_equal(vb_count_sum_cpp(tab, r), exact, tolerance = 1e-10)
    expect_equal(vb_count_sum_cpp(val, r), exact, tolerance = 1e-10)
  }
})

test_that("the r and ridge updates find the maximum that optimize() finds", {
  cs <- vb_case(seed = 63, types = mixed_types)
  vd <- cs$vd
  pr <- cs$pr
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 30)
  mom <- vb_theta_moments(vs, vd)
  for (form in c("table", "values")) {
    vd2 <- vd
    for (kk in names(vd2$count_tab)) vd2$count_tab[[kk]]$use_table <- form == "table" &&
      !is.null(vd2$count_tab[[kk]]$N)
    for (k in vd$idx_count) {
      y <- vd$Y[, k]
      lin <- sum(vb_log2cosh(vs$pgc[, k]) + mom$Eth[, k] / 2)
      f <- function(lr) {
        r <- exp(lr)
        sum(lgamma(y + r) - lgamma(r)) - r * lin + (pr$r_shape - 1) * lr - pr$r_rate * r
      }
      ref <- exp(stats::optimize(f, log(c(1e-3, 1e4)), maximum = TRUE, tol = 1e-10)$maximum)
      for (r0 in c(0.5, vs$r[k], 50)) {
        vs2 <- vs
        vs2$r[k] <- r0
        expect_equal(vb_update_r(vs2, vd2, pr, mom)$r[k], ref, tolerance = 1e-6,
                     label = paste(form, k, r0))
      }
    }
  }
  # ridge: the joint move ends at the maximum along r e^s, mu - s
  vs$r[vd$idx_count] <- vs$r[vd$idx_count] * 3
  out <- vb_ridge_r_mu(vs, vd, pr, mom)
  for (k in vd$idx_count) {
    g <- function(s) {
      v <- vs
      v$r[k] <- vs$r[k] * exp(s)
      v$th_m[k, 1] <- vs$th_m[k, 1] - s
      # the moments shift with mu: E[theta] - s, E[theta^2] - 2 s E[theta] + s^2
      as.numeric(vb_elbo(v, vd, pr))
    }
    s_hat <- log(out$r[k] / vs$r[k])
    expect_gt(g(s_hat), g(s_hat - 1e-3))
    expect_gt(g(s_hat), g(s_hat + 1e-3))
  }
})

# ---- several starts ----------------------------------------------------------------

test_that("a rotated start leaves E[theta] unchanged", {
  cs <- vb_case(seed = 71, m = 3)
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 5)
  set.seed(1)
  Q <- vb_random_rotation(3)
  expect_equal(crossprod(Q), diag(3))
  vr <- vb_rotate_start(vs, cs$vd, Q)
  expect_equal(vb_theta_moments(vr, cs$vd)$Eth, vb_theta_moments(vs, cs$vd)$Eth)
})

test_that("n_starts pools the starts by their ELBO weights", {
  cs <- vb_case(seed = 72, n2 = 400)
  sim <- cs$sim
  run <- function() {
    set.seed(5)
    fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_starts = 3,
            pi_method = "grid")
  }
  fit <- run()
  G <- 15L   # default grid, 5 x 3
  expect_equal(nrow(fit$grid), 3L * G)
  expect_equal(sort(unique(fit$grid$start)), 1:3)
  expect_equal(sum(fit$grid$w), 1)
  expect_equal(dim(fit$pip_starts), c(ncol(sim$grex_gwas), 3L))
  ws <- tapply(fit$grid$w, fit$grid$start, sum)
  expect_equal(unname(fit$pip), unname(drop(fit$pip_starts %*% ws)), tolerance = 1e-12)
  lw <- tapply(fit$grid$logw, fit$grid$start, function(x) max(x) + log(sum(exp(x - max(x)))))
  expect_equal(fit$starts$log_evidence, unname(as.vector(lw)))
  expect_equal(fit$elbo_decreases, 0L)
  expect_identical(run()$pip, fit$pip)
  # one start: same as before, no start column
  f1 <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, pi_method = "grid")
  expect_equal(nrow(f1$grid), G)
  expect_null(f1$grid$start)
  expect_equal(unname(f1$pip_starts[, 1]), unname(f1$pip))
  expect_output(print(fit), "3 starts")
})

# ---- pseudo-draws ------------------------------------------------------------------

test_that("row-wise Cholesky factors reproduce the covariances of q(F)", {
  set.seed(81)
  m <- 3
  n <- 7
  pairs <- vb_pairs(m)
  Vs <- lapply(seq_len(n), function(i) crossprod(matrix(rnorm(m * m), m)) + diag(0.1, m))
  VFpack <- t(vapply(Vs, function(V) V[pairs], numeric(nrow(pairs))))
  L <- vb_rowwise_chol(VFpack, m)
  for (i in seq_len(n)) expect_equal(tcrossprod(L[i, , ]), Vs[[i]])
})

test_that("pseudo-draws follow q: moments of every block", {
  cs <- vb_case(seed = 82, m = 2, types = c(rep("continuous", 4), "binary", "count"),
                n_cov = 2, cov_level = "factor")
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 60)
  vd <- cs$vd
  set.seed(1)
  S <- 4000
  d <- vb_draws(list(vs), 1, vd, cs$dat, S)
  mc <- function(x, mean, var) {   # Monte Carlo agreement, 5 standard errors
    expect_true(all(abs(x - mean) <= 5 * sqrt(var / S) + 1e-12))
  }
  g <- vs$gene
  mc(colMeans(d$I_beta), g$omega, g$omega * (1 - g$omega))
  EB <- vb_EB(g)
  mc(apply(d$B, c(2, 3), mean), EB, vb_VarB(g))
  mc(colMeans(inclusion_draws(list(draws = d, gene_names = NULL))), vb_gene_pip(g),
     vb_gene_pip(g) * (1 - vb_gene_pip(g)))
  lam <- vb_lam_idx(vs, vd)
  vlam <- t(vapply(seq_len(vd$q), function(k) diag(vs$th_V[, , k])[lam], numeric(vs$m)))
  mc(apply(d$Lambda, c(2, 3), mean), vb_Lambda(vs, vd), vlam)
  mc(colMeans(d$mu), vs$th_m[, 1], vapply(seq_len(vd$q), function(k) vs$th_V[1, 1, k], 0))
  ic <- vd$idx_cont
  a <- vs$psi_a[ic]
  b <- vs$psi_b[ic]
  mc(colMeans(d$tau2[, ic]), b / (a - 1), b^2 / ((a - 1)^2 * (a - 2)))
  expect_true(all(is.na(d$tau2[, -ic])))
  expect_equal(unname(d$r[1, ]), unname(vs$r))
  mc(apply(d$alpha, c(2, 3), mean), vs$al_m, matrix(diag(vs$al_V), vd$d_f, vs$m))
  expect_true(all(d$pi1_beta == 0.3) && all(d$pi2_beta == 0.5) && all(d$m == 2L))
  # B is exactly 0 when the gene or the pair is excluded
  expect_true(all(d$B[, , 1][d$I_beta == 0] == 0))
})

test_that("pseudo-draws of the cis-SNP weights follow q in joint mode", {
  cs <- vb_case(seed = 83, joint = TRUE)
  vs <- vb_converge(cs, 0.3, 0.5, n_sweeps = 40)
  set.seed(2)
  S <- 4000
  d <- vb_draws(list(vs), 1, cs$vd, cs$dat, S)
  gr <- vs$grex
  expect_true(all(abs(colMeans(d$I_gamma) - gr$nu) <= 5 * sqrt(gr$nu * (1 - gr$nu) / S) + 1e-12))
  expect_true(all(abs(colMeans(d$gamma) - vb_grex_Eg(gr)) <= 5 * sqrt(vb_grex_Vg(gr) / S) + 1e-12))
  expect_true(all(d$gamma[d$I_gamma == 0] == 0))
})

test_that("a VB fit with pseudo-draws works with the fmgpt() summaries", {
  cs <- vb_case(seed = 84, n2 = 500)
  sim <- cs$sim
  set.seed(9)
  fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 500)
  expect_s3_class(fit, c("fmgptvb", "fmgpt"), exact = TRUE)
  expect_equal(dim(fit$draws$B), c(500L, ncol(sim$grex_gwas), 2L))
  expect_identical(pip(fit), fit$pip)
  expect_identical(pip(fit, by_factor = TRUE), fit$pip_factor)
  # pi draws come from q(pi) (mean-field default)
  b <- fit$q_pi[1, ]
  expect_equal(mean(fit$draws$pi1_beta), b[["a1"]] / (b[["a1"]] + b[["b1"]]), tolerance = 0.1)
  ge <- gene_trait_effects(fit)
  expect_lt(max(abs(ge$mean - fit$BLambda)), 0.05)
  s <- summary(fit)
  expect_true(s$variational)
  expect_equal(s$genes$pip, unname(sort(fit$pip, decreasing = TRUE)))
  expect_output(print(s), "variational fit")
  expect_s3_class(credible_sets(fit), "fmgpt_credible_sets")
  expect_type(predict(fit, newdata_X_hat = sim$grex_gwas[1:3, ])$mean, "double")
  expect_error(convergence(fit), "does not apply to a variational")
  expect_error(fmgpt_extend(fit, 10), "does not apply to a variational")
  expect_error(plot_trace(fit), "does not apply to a variational")
  expect_error(plot_running_pip(fit), "does not apply to a variational")
  expect_output(print(fit), "FM-GPT variational fit")
  # reproducible with set.seed; the fit itself does not depend on the draws
  set.seed(9)
  again <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 500)
  expect_identical(again$draws, fit$draws)
  f0 <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 0)
  expect_identical(class(f0), "fmgptvb")
  expect_null(f0$draws)
  expect_identical(f0$pip, fit$pip)
  expect_error(fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = -1),
               "n_draws")
})

# ---- mean-field and adaptive q(pi) -------------------------------------------------

test_that("mean-field q(pi): concentrated q gives the fixed-pi gene update", {
  cs <- vb_case(seed = 91)
  vs <- vb_converge(cs, 0.3, 0.6, n_sweeps = 20)
  big <- 1e9
  L <- vb_pi_logs(list(q_pi = big * c(0.3, 0.7, 0.6, 0.4)))
  expect_equal(unlist(L), unlist(vb_pi_logs_fixed(0.3, 0.6)), tolerance = 1e-7)
  XtX <- vb_XtX(vs, cs$vd)
  XtF <- crossprod(vb_X(vs, cs$vd), vs$EF)
  g1 <- vb_gene_sweep(vs$gene, XtX, XtF, 0.3, 0.6)
  g2 <- vb_gene_sweep(vs$gene, XtX, XtF, NA, NA, logs = L)
  expect_equal(g2$omega, g1$omega, tolerance = 1e-6)
  expect_equal(g2$u, g1$u, tolerance = 1e-6)
  # with fixed pi the generalized KL equals the Bernoulli KL of before
  g <- vs$gene
  kl_norm <- 0.5 * (log(g$s2 / g$vb) + (g$vb + g$mb^2) / g$s2 - 1)
  old <- sum(vb_kl_bern(g$omega, 0.3)) + sum(g$omega * rowSums(vb_kl_bern(g$u, 0.6) + g$u * kl_norm))
  expect_equal(-unname(attr(vb_elbo(vs, cs$vd, cs$pr), "parts")[["kl_gene"]]), old)
})

test_that("mean-field q(pi): conjugate update, monotone ELBO and optimum in every block", {
  cases <- list(continuous = vb_case(seed = 92),
                mixed_cov = vb_case(seed = 93, types = mixed_types, n_cov = 2),
                joint = vb_case(seed = 94, joint = TRUE))
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    vs <- vb_set_pi(vb_init(cs$vd, cs$dat, cs$pr, cs$m), NA, NA)
    e <- numeric(150)
    for (i in seq_along(e)) {
      vs <- vb_sweep(vs, cs$vd, cs$pr)
      e[i] <- as.numeric(vb_elbo(vs, cs$vd, cs$pr))
    }
    expect_true(all(diff(e) > -1e-8 * abs(e[-1])), label = paste(nm, "monotone"))
    g <- vs$gene
    expect_equal(vs$q_pi, c(1 + sum(g$omega), 1 + length(g$omega) - sum(g$omega),
                            1 + sum(g$omega * g$u), 1 + sum(g$omega) * cs$m - sum(g$omega * g$u)))
    vs <- vb_update_pg(vs, cs$vd)
    e0 <- as.numeric(vb_elbo(vs, cs$vd, cs$pr))
    set.seed(1)
    pert <- vb_perturbations(cs$vd)
    for (k in 1:4) for (f in c(0.97, 1.03)) {
      pert[[sprintf("q_pi%d_%g", k, f)]] <- local({
        kk <- k; ff <- f
        function(v) { v$q_pi[kk] <- v$q_pi[kk] * ff; v }
      })
    }
    for (p in names(pert)) {
      e1 <- as.numeric(vb_elbo(pert[[p]](vs), cs$vd, cs$pr))
      expect_lt(e1, e0 + 1e-6, label = paste(nm, p))
    }
  }
})

test_that("pi_method: mean-field default, adaptive nodes and weights, grid unchanged", {
  cs <- vb_case(seed = 95, n2 = 500)
  sim <- cs$sim
  fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 0)
  expect_identical(fit$pi_method, "mean_field")
  expect_equal(nrow(fit$grid), 1L)
  expect_true(is.na(fit$grid$pi1) && fit$grid$w == 1)
  expect_equal(colnames(fit$q_pi), c("a1", "b1", "a2", "b2"))
  expect_equal(fit$elbo_decreases, 0L)
  expect_output(print(fit), "q\\(pi1\\): mean")
  ad <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 0,
                pi_method = "adaptive")
  expect_equal(nrow(ad$grid), 9L)
  expect_equal(sum(ad$grid$w), 1)
  expect_equal(ad$q_pi, fit$q_pi)
  b <- fit$q_pi[1, ]
  n1 <- vb_logit_normal(b[["a1"]], b[["b1"]])
  expect_equal(sort(unique(qlogis(ad$grid$pi1))), n1[["mean"]] + c(-1, 0, 1) * sqrt(3) * n1[["sd"]])
  # if the weights were exactly the normal approximation, the rule weights come back
  nd <- vb_adaptive_nodes(b)
  n2 <- vb_logit_normal(b[["a2"]], b[["b2"]])
  dens <- dnorm(qlogis(nd$pi1), n1[["mean"]], n1[["sd"]], log = TRUE) +
    dnorm(qlogis(nd$pi2), n2[["mean"]], n2[["sd"]], log = TRUE)
  expect_equal(sum(exp(nd$lcorr + dens)), 1)
  expect_output(print(ad), "adaptive grid \\(9 points\\)")
  expect_true(cor(ad$pip, fit$pip) > 0.95)
  gr <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 2, n_draws = 0, pi_method = "grid")
  expect_equal(nrow(gr$grid), 15L)
  expect_null(gr$q_pi)
  expect_error(fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, pi1_grid = c(0.1, 0.5)),
               "pi_method")
  # m chosen with mean-field fits
  fm <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_draws = 0)
  expect_equal(fm$m, 2L)
  expect_equal(names(which.max(fm$q_m)), "2")
  expect_true(any(grepl("q(m): m = 1", capture.output(print(fm)), fixed = TRUE)))
})
