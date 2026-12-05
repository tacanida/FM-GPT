# Pseudo-draws from the variational posterior (Phase 4).
#
# The variational posterior of fmgptvb() is a mixture over the fitted grid
# points (and starts) with weights grid$w. A pseudo-draw picks a grid point
# with its weight and draws every block from that point's q: the trait
# coefficients t_k = (mu_k, [alpha_k], lambda_k) from N(th_m[k, ], th_V[, , k]),
# tau2_k = 1 / psi_k with psi_k ~ Ga(psi_a, psi_b), F_i ~ N(EF_i, V_i), the
# factor-level covariate effects from N(al_m[, l], al_V), the gene block from
# the paired family (I_j ~ Ber(omega_j), U_jl ~ Ber(u_jl), b_jl ~ N(mb_jl, vb_jl),
# B_jl = I_j U_jl b_jl) and, in joint mode, gamma_d = I_d g_d from the paired
# family of each cis-SNP. Point estimates (r, s2, a1, a2, sigma2, upsilon2)
# enter as they are; pi1 and pi2 are the grid point's values, or draws from
# q(pi1), q(pi2) in mean-field mode.
#
# The draws are stored by the Gibbs sampler's store_draw(), so latent SDs,
# standardized loadings and communalities are computed exactly as for fmgpt(),
# and every summary that reads fit$draws works on a VB fit. Draws are
# independent: they carry no Monte Carlo autocorrelation, and their joint
# distribution is the mean-field one (blocks independent within a grid point).

# Lower-triangular Cholesky factors of the n row covariances V_i of q(F),
# packed as in vs$VFpack (n x m(m+1)/2): an n x m x m array L with
# V_i = L[i, , ] L[i, , ]'.
vb_rowwise_chol <- function(VFpack, m) {
  pairs <- vb_pairs(m)
  n <- nrow(VFpack)
  V <- function(a, b) VFpack[, which(pairs[, 1] == min(a, b) & pairs[, 2] == max(a, b))]
  L <- array(0, c(n, m, m))
  for (j in seq_len(m)) {
    s <- V(j, j)
    for (k in seq_len(j - 1L)) s <- s - L[, j, k]^2
    L[, j, j] <- sqrt(pmax(s, 0))
    for (i in seq_len(m - j) + j) {
      s <- V(i, j)
      for (k in seq_len(j - 1L)) s <- s - L[, i, k] * L[, j, k]
      L[, i, j] <- ifelse(L[, j, j] > 0, s / L[, j, j], 0)
    }
  }
  L
}

# One draw of the Gibbs sampler's state from the q of one grid point. `pre`
# holds what does not change between draws of the same point (Cholesky factors).
vb_draw_state <- function(vs, vd, dat, pre) {
  n <- vd$n
  q <- vd$q
  m <- vs$m
  K <- ncol(vs$th_m)
  th <- vs$th_m + t(vapply(seq_len(q), function(k) drop(pre$Lt[[k]] %*% stats::rnorm(K)), numeric(K)))
  th <- matrix(th, q, K)
  Z <- matrix(stats::rnorm(n * m), n, m)
  F_mat <- vs$EF
  for (i in seq_len(m)) {
    for (j in seq_len(i)) F_mat[, i] <- F_mat[, i] + pre$LF[, i, j] * Z[, j]
  }
  g <- vs$gene
  p <- vd$p
  I <- stats::runif(p) < g$omega
  U <- matrix(stats::runif(p * m) < g$u, p, m)
  b <- g$mb + sqrt(g$vb) * matrix(stats::rnorm(p * m), p, m)
  st <- list(Lambda = th[, vb_lam_idx(vs, vd), drop = FALSE], F_mat = F_mat, mu = th[, 1],
             B = (I * U) * b, I_beta = as.numeric(I),
             tau2 = rep(NA_real_, q), r = vs$r, s2 = vs$gene$s2, pi1 = vs$pi1, pi2 = vs$pi2,
             a1 = vs$a1, a2 = vs$a2)
  if (!is.null(vs$q_pi)) {
    st$pi1 <- stats::rbeta(1, vs$q_pi[1], vs$q_pi[2])
    st$pi2 <- stats::rbeta(1, vs$q_pi[3], vs$q_pi[4])
  }
  ic <- vd$idx_cont
  st$tau2[ic] <- 1 / stats::rgamma(length(ic), vs$psi_a[ic], vs$psi_b[ic])
  if (vd$dt > 0) st$alpha <- th[, 1 + seq_len(vd$dt), drop = FALSE]
  if (vd$d_f > 0) st$alpha <- vs$al_m + pre$La %*% matrix(stats::rnorm(vd$d_f * m), vd$d_f, m)
  if (isTRUE(vd$joint)) {
    gr <- vs$grex
    Ig <- stats::runif(length(gr$nu)) < gr$nu
    st$grex <- list(I_gamma = as.numeric(Ig),
                    gamma = Ig * (gr$mg + sqrt(gr$vg) * stats::rnorm(length(gr$nu))))
  }
  st
}

# Precomputed Cholesky factors of one grid point.
vb_draw_prep <- function(vs, vd) {
  pre <- list(Lt = lapply(seq_len(vd$q), function(k) t(chol(vb_sym(vs$th_V[, , k])))),
              LF = vb_rowwise_chol(vs$VFpack, vs$m))
  if (vd$d_f > 0) pre$La <- t(chol(vb_sym(vs$al_V)))
  pre
}

vb_sym <- function(A) (A + t(A)) / 2

# n_draws pseudo-draws from the grid mixture, in the format of fmgpt()'s
# fit$draws. Uses R's random number generator.
vb_draws <- function(fits, w, vd, dat, n_draws) {
  m <- fits[[1]]$m
  store <- init_store(dat, n_draws, m)
  pick <- sort(sample.int(length(fits), n_draws, replace = TRUE, prob = w))
  for (i in unique(pick)) {
    pre <- vb_draw_prep(fits[[i]], vd)
    for (s in which(pick == i)) store <- store_draw(store, s, vb_draw_state(fits[[i]], vd, dat, pre), dat)
  }
  # draws in random order of grid point, so that halves of the draws are alike
  name_store(subset_draws(store, sample.int(n_draws)), dat)
}

# Functions about the Markov chain (diagnostics, trace plots, extending the
# chain) do not apply to the independent pseudo-draws of a variational fit.
vb_refuse <- function(fit, what) {
  if (inherits(fit, "fmgptvb")) {
    stop(what, " is about the Markov chain of fmgpt() and does not apply to a variational ",
         "fit (fmgptvb()), whose draws are independent pseudo-draws.", call. = FALSE)
  }
  invisible(TRUE)
}
