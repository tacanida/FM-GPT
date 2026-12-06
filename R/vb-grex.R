# Variational Bayes for FM-GPT: joint GReX mode (Phase 3).
#
# Equation (1): x_j = Z^R_j gamma_j + eps_j, eps_j ~ N(0, sigma2_j I), with
# gamma_d = I_d g_d, g_d ~ N(0, upsilon2_j sigma2_j), I_d ~ Ber(pi_j), and the
# GWAS GReX X_hat = Z_G Gamma (not standardized, as in fmgpt()).
#
# q(I_d, g_d) is the paired family of varbvs for each cis-SNP (independent
# across SNPs and of every other block): I_d ~ Ber(nu_d), g_d | I_d = 1 ~
# N(mg_d, vg_d), g_d | I_d = 0 ~ prior. q(pi_j) is Beta; sigma2_j and
# upsilon2_j are point estimates (the maximizers of the objective under their
# inverse-gamma priors). A point estimate of pi_j could collapse to 0, which
# would switch the gene's GReX off for good; the Beta keeps it away from 0.
#
# With q(Gamma) and q(B) independent, the factor model needs only
# E[X_hat] = Z_G E[Gamma] and E[X_hat' X_hat] = E[X_hat]' E[X_hat] + diag(D),
# D_j = sum_{d in gene j} (Z_G'Z_G)_dd Var(gamma_d). The gene block uses them in
# place of X and X'X; the objective's factor term gains sum_j D_j ||E[beta_j]||^2.
#
# The reference-only fit (B = 0) is exactly varbvs's linear model per gene
# (prior variance sa * sigma with sa = upsilon2_j, sigma = sigma2_j).

# Joint-mode pieces of the VB data.
vb_grex_data <- function(vd, dat) {
  gx <- dat$gx
  ZG <- dat$Z_gwas
  attributes(ZG) <- list(dim = dim(ZG))
  vd$joint <- TRUE
  vd$gx <- gx[c("ZRtZR", "ZRtx", "xtx", "n1", "gstart", "gend", "snp_gene", "snp_order",
                "G", "p")]
  vd$genes <- lapply(seq_len(gx$p), function(j) (gx$gstart[j] + 1L):(gx$gend[j] + 1L))
  vd$ZG <- ZG
  vd$ZGtZG <- dat$ZGtZG
  vd
}

# Design and Gram matrix of the factor model: fixed in plug-in mode,
# E[X_hat] and E[X_hat' X_hat] in joint mode.
vb_X <- function(vs, vd) if (isTRUE(vd$joint)) vs$X else vd$X
vb_XtX <- function(vs, vd) if (isTRUE(vd$joint)) vs$XtX else vd$XtX

vb_grex_Eg <- function(gr) gr$nu * gr$mg
vb_grex_Vg <- function(gr) gr$nu * (gr$vg + gr$mg^2) - (gr$nu * gr$mg)^2

# Recompute E[X_hat], E[X_hat' X_hat] and D from q(gamma).
vb_grex_refresh <- function(vs, vd) {
  Gm <- gamma_matrix(vb_grex_Eg(vs$grex), vd$gx$snp_gene, vd$p)
  X <- vd$ZG %*% Gm
  D <- as.vector(rowsum(diag(vd$ZGtZG) * vb_grex_Vg(vs$grex), vd$gx$snp_gene))
  vs$X <- X
  vs$XtX <- crossprod(X) + diag(D, vd$p)
  vs$Dg <- D
  vs
}

# One CAVI sweep over the cis-SNPs, gene by gene. EB, w (= E||beta_j||^2) and
# ZGtF (= Z_G'(E[F] - C E[alpha])) describe the factor model; with EB = 0 and
# w = 0 this is the reference-only (two-stage) fit.
vb_grex_sweep <- function(gr, vd, pr, EB, w, ZGtF, update_hyper = TRUE) {
  gx <- vd$gx
  Eg <- vb_grex_Eg(gr)
  M <- Eg * EB[gx$snp_gene, , drop = FALSE]
  Elogit <- digamma(gr$pa) - digamma(gr$pb)
  for (j in seq_len(vd$p)) {
    S <- vd$genes[[j]]
    RR <- gx$ZRtZR[S, S, drop = FALSE]
    GG <- vd$ZGtZG[S, S, drop = FALSE]
    v <- EB[j, ]
    gS <- Eg[S]
    # GWAS linear term from the data and the other genes (fixed within gene j)
    hG0 <- drop(ZGtF[S, , drop = FALSE] %*% v) -
      drop(vd$ZGtZG[S, , drop = FALSE] %*% (M %*% v)) + drop(GG %*% gS) * sum(v^2)
    s2 <- gr$sigma2[j]
    vv <- s2 * gr$ups2[j]
    rR <- drop(RR %*% gS)
    rG <- drop(GG %*% gS)
    for (a in seq_along(S)) {
      d <- S[a]
      h <- (gx$ZRtx[d] - rR[a] + RR[a, a] * gS[a]) / s2 + hG0[a] - w[j] * (rG[a] - GG[a, a] * gS[a])
      vg <- 1 / (RR[a, a] / s2 + w[j] * GG[a, a] + 1 / vv)
      mg <- vg * h
      nu <- stats::plogis(Elogit[j] + 0.5 * log(vg / vv) + mg^2 / (2 * vg))
      delta <- nu * mg - gS[a]
      rR <- rR + RR[, a] * delta
      rG <- rG + GG[, a] * delta
      gS[a] <- nu * mg
      gr$nu[d] <- nu
      gr$mg[d] <- mg
      gr$vg[d] <- vg
    }
    Eg[S] <- gS
    M[S, ] <- outer(gS, v)
    if (update_hyper) {
      nuS <- gr$nu[S]
      m2 <- nuS * (gr$mg[S]^2 + gr$vg[S])
      rss <- gx$xtx[j] - 2 * sum(gS * gx$ZRtx[S]) + sum(gS * rR) + sum(diag(RR) * (m2 - gS^2))
      gr$sigma2[j] <- (rss / 2 + sum(m2) / (2 * gr$ups2[j]) + pr$sigma2_rate) /
        (gx$n1 / 2 + sum(nuS) / 2 + pr$sigma2_shape + 1)
      gr$ups2[j] <- (sum(m2) / (2 * gr$sigma2[j]) + pr$upsilon2_rate) /
        (sum(nuS) / 2 + pr$upsilon2_shape + 1)
      gr$pa[j] <- pr$pi_gamma[1] + sum(nuS)
      gr$pb[j] <- pr$pi_gamma[2] + length(S) - sum(nuS)
    }
  }
  gr
}

# Joint-mode step of a CAVI sweep: update q(gamma) given the factor model, then
# refresh E[X_hat] and E[X_hat' X_hat].
vb_update_grex <- function(vs, vd, pr) {
  g <- vs$gene
  EB <- vb_EB(g)
  w <- rowSums(EB^2) + rowSums(vb_VarB(g))
  ZGtF <- crossprod(vd$ZG, vs$EF - vb_Calpha(vs, vd))
  vs$grex <- vb_grex_sweep(vs$grex, vd, pr, EB, w, ZGtF)
  vb_grex_refresh(vs, vd)
}

# Reference-only fit of q(gamma) (B = 0), the common start of every grid point.
# Starts from ridge weights as the Gibbs sampler does.
vb_grex_init <- function(vd, pr, tol = 1e-8, max_iter = 2000L) {
  gx <- vd$gx
  mg <- numeric(gx$G)
  sigma2 <- numeric(gx$p)
  for (j in seq_len(gx$p)) {
    S <- vd$genes[[j]]
    RR <- gx$ZRtZR[S, S, drop = FALSE]
    gj <- solve(RR + diag(gx$n1 / 10, length(S)), gx$ZRtx[S])
    mg[S] <- gj
    rss <- gx$xtx[j] - 2 * sum(gj * gx$ZRtx[S]) + drop(t(gj) %*% RR %*% gj)
    sigma2[j] <- max(rss / gx$n1, 0.05)
  }
  gr <- list(nu = rep(1, gx$G), mg = mg, vg = rep(0.01, gx$G), sigma2 = sigma2,
             ups2 = rep(pr$upsilon2_rate / pr$upsilon2_shape, gx$p),
             pa = rep(pr$pi_gamma[1] + 1, gx$p), pb = rep(pr$pi_gamma[2] + 1, gx$p))
  EB0 <- matrix(0, gx$p, 1)
  Z0 <- matrix(0, gx$G, 1)
  for (it in seq_len(max_iter)) {
    old <- c(gr$nu, vb_grex_Eg(gr))
    gr <- vb_grex_sweep(gr, vd, pr, EB0, numeric(gx$p), Z0)
    if (max(abs(c(gr$nu, vb_grex_Eg(gr)) - old)) < tol) break
  }
  gr
}

# Objective terms of Equation (1) and the gamma block.
vb_grex_elbo <- function(vs, vd, pr) {
  gr <- vs$grex
  gx <- vd$gx
  Eg <- vb_grex_Eg(gr)
  Vg <- vb_grex_Vg(gr)
  lik_x <- 0
  for (j in seq_len(vd$p)) {
    S <- vd$genes[[j]]
    RR <- gx$ZRtZR[S, S, drop = FALSE]
    rss <- gx$xtx[j] - 2 * sum(Eg[S] * gx$ZRtx[S]) + drop(t(Eg[S]) %*% RR %*% Eg[S]) +
      sum(diag(RR) * Vg[S])
    lik_x <- lik_x - gx$n1 / 2 * log(2 * pi * gr$sigma2[j]) - unname(rss) / (2 * gr$sigma2[j])
  }
  gene <- gx$snp_gene
  vv <- gr$sigma2[gene] * gr$ups2[gene]
  El <- digamma(gr$pa) - digamma(gr$pa + gr$pb)
  El1 <- digamma(gr$pb) - digamma(gr$pa + gr$pb)
  kl_slab <- gr$nu * 0.5 * (log(vv / gr$vg) + (gr$mg^2 + gr$vg) / vv - 1)
  kl_ind <- vb_xlogy(gr$nu, gr$nu) + vb_xlogy(1 - gr$nu, 1 - gr$nu) -
    gr$nu * El[gene] - (1 - gr$nu) * El1[gene]
  a0 <- pr$pi_gamma[1]
  b0 <- pr$pi_gamma[2]
  kl_pi <- lbeta(a0, b0) - lbeta(gr$pa, gr$pb) + (gr$pa - a0) * El + (gr$pb - b0) * El1
  lp_hyper <- sum(-(pr$sigma2_shape + 1) * log(gr$sigma2) - pr$sigma2_rate / gr$sigma2 -
                    (pr$upsilon2_shape + 1) * log(gr$ups2) - pr$upsilon2_rate / gr$ups2)
  c(lik_x = lik_x, kl_gamma = -sum(kl_slab + kl_ind) - sum(kl_pi), prior_grex = lp_hyper)
}

# Joint-mode output: grid-averaged weights and SNP PIPs (original SNP order),
# GReX at the averaged weights, sigma2 of the best grid point.
vb_grex_out <- function(fits, w, best, vd, gnames) {
  gx <- vd$gx
  Eg <- Reduce(`+`, Map(function(f, wi) wi * vb_grex_Eg(f$grex), fits, w))
  nu <- pmin(pmax(Reduce(`+`, Map(function(f, wi) wi * f$grex$nu, fits, w)), 0), 1)
  gamma <- pip <- numeric(gx$G)
  gamma[gx$snp_order] <- Eg
  pip[gx$snp_order] <- nu
  X_hat <- vd$ZG %*% gamma_matrix(Eg, gx$snp_gene, gx$p)
  colnames(X_hat) <- gnames
  list(gamma = gamma, pip_snp = pip, X_hat = X_hat,
       sigma2 = stats::setNames(best$grex$sigma2, gnames), snp_order = gx$snp_order,
       snp_gene_sorted = gx$snp_gene)
}
