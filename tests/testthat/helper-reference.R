# Brute-force reference implementations of the Gibbs kernels, written directly
# from the n-level likelihoods (dense Kronecker posteriors and explicit
# likelihood ratios) rather than from sufficient statistics. They consume R's
# RNG in the same order as the C++ kernels, so with a common seed the two must
# agree exactly; this checks both the algebra and the incremental bookkeeping.

ref_rmvn_canonical <- function(P, h) {
  U <- chol(P)
  mu <- backsolve(U, forwardsolve(t(U), h))
  drop(mu + backsolve(U, stats::rnorm(length(h))))
}

# log N(vec(R) | vec(x beta'), W^{-1} (x) I_n) up to a constant
ref_matnorm_ll <- function(R, x, beta, W) {
  E <- R - tcrossprod(x, beta)
  -0.5 * sum((E %*% W) * E)
}

ref_B_block <- function(X, G, b, I, U, W, s2, pi1, pi2) {
  p <- ncol(X)
  m <- ncol(G)
  n <- nrow(X)
  B <- b * U * I
  for (j in seq_len(p)) {
    xj <- X[, j]
    R <- G - X[, -j, drop = FALSE] %*% B[-j, , drop = FALSE]
    z <- I[j] * U[j, ]
    A <- kronecker(diag(m), matrix(xj, ncol = 1)) %*% diag(z, m)
    Sinv <- kronecker(W, diag(n))
    P <- crossprod(A, Sinv %*% A) + W / s2
    h <- crossprod(A, Sinv %*% as.vector(R))
    b[j, ] <- ref_rmvn_canonical(P, drop(h))
    beta1 <- U[j, ] * b[j, ]
    llr <- ref_matnorm_ll(R, xj, beta1, W) - ref_matnorm_ll(R, xj, 0 * beta1, W)
    I[j] <- as.numeric(stats::runif(1) < stats::plogis(stats::qlogis(pi1) + llr))
    for (l in seq_len(m)) {
      if (I[j] == 0) {
        U[j, l] <- as.numeric(stats::runif(1) < pi2)
        next
      }
      on <- U[j, ] * b[j, ]
      on[l] <- b[j, l]
      off <- on
      off[l] <- 0
      llr <- ref_matnorm_ll(R, xj, on, W) - ref_matnorm_ll(R, xj, off, W)
      U[j, l] <- as.numeric(stats::runif(1) < stats::plogis(stats::qlogis(pi2) + llr))
    }
    B[j, ] <- I[j] * U[j, ] * b[j, ]
  }
  list(b = b, I_beta = I, U_beta = U, B = B)
}

ref_gamma_block <- function(ZR, XR, ZG, G, B, W, snp_gene, gamma, I_gamma, sigma2,
                            upsilon2, pi_gamma, a_ups, b_ups, a_sig, b_sig, a_pi, b_pi) {
  p <- ncol(XR)
  n1 <- nrow(ZR)
  for (j in seq_len(p)) {
    S <- which(snp_gene == j)
    beta <- B[j, ]
    w <- drop(t(beta) %*% W %*% beta)
    s2 <- sigma2[j]
    vv <- s2 * upsilon2[j]
    for (d in S) {
      g0 <- gamma
      g0[d] <- 0
      eR <- XR[, j] - ZR[, S, drop = FALSE] %*% g0[S]
      Gam0 <- matrix(0, length(gamma), p)
      Gam0[cbind(seq_along(gamma), snp_gene)] <- g0
      Rd <- G - ZG %*% Gam0 %*% B
      a <- sum(ZR[, d]^2) / s2 + w * sum(ZG[, d]^2)
      h <- sum(ZR[, d] * eR) / s2 + drop(crossprod(ZG[, d], Rd) %*% W %*% beta)
      prec <- a + 1 / vv
      logbf <- -0.5 * log1p(a * vv) + 0.5 * h^2 / prec
      Id <- as.numeric(stats::runif(1) < stats::plogis(stats::qlogis(pi_gamma[j]) + logbf))
      gamma[d] <- if (Id == 1) h / prec + stats::rnorm(1) / sqrt(prec) else 0
      I_gamma[d] <- Id
    }
    A <- S[I_gamma[S] > 0.5]
    if (length(A)) {
      gmj <- gamma
      gmj[S] <- 0
      Gm <- matrix(0, length(gamma), p)
      Gm[cbind(seq_along(gamma), snp_gene)] <- gmj
      Rj <- G - ZG %*% Gm %*% B
      P <- crossprod(ZR[, A, drop = FALSE]) / s2 + w * crossprod(ZG[, A, drop = FALSE]) + diag(1 / vv, length(A))
      h <- crossprod(ZR[, A, drop = FALSE], XR[, j]) / s2 + crossprod(ZG[, A, drop = FALSE], Rj) %*% W %*% beta
      gamma[S] <- 0
      gamma[A] <- ref_rmvn_canonical(P, drop(h))
    }
    nA <- sum(I_gamma[S])
    gg <- sum(gamma[S]^2)
    rss <- sum((XR[, j] - ZR[, S, drop = FALSE] %*% gamma[S])^2)
    sigma2[j] <- 1 / stats::rgamma(1, a_sig + 0.5 * (n1 + nA), rate = b_sig + 0.5 * (rss + gg / upsilon2[j]))
    upsilon2[j] <- 1 / stats::rgamma(1, a_ups + 0.5 * nA, rate = b_ups + 0.5 * gg / sigma2[j])
    pi_gamma[j] <- stats::rbeta(1, a_pi + nA, b_pi + length(S) - nA)
  }
  list(gamma = gamma, I_gamma = I_gamma, sigma2 = sigma2, upsilon2 = upsilon2, pi_gamma = pi_gamma)
}

rand_spd <- function(m, scale = 1) {
  A <- matrix(stats::rnorm(m * m), m)
  scale * (crossprod(A) / m + diag(m))
}
