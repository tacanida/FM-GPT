# Variational Bayes for FM-GPT: choice of the number of factors (Phase 2).
#
# Two procedures, both using the standardized-loading rule of fmgpt()
# (a factor is effective when at least `min_loadings` of its standardized
# loadings reach `epsilon`; the Gibbs sampler's standardized_loadings() applied
# to the variational means) and the evidence ELBO + m_eff log 2.
# The fits use mean-field q(pi) when `sub` is a single row of NA (pi_method
# "mean_field" and "adaptive"), else the grid points in `sub`.
# The m_eff log 2 term is for the sign symmetry of the m_eff effective columns:
# flipping the signs of (lambda_.l, F_.l, beta_.l) leaves likelihood and prior
# unchanged, so the posterior has 2^m_eff mirror modes of which the variational
# fit captures one. An empty column has no such modes. The MGP prior is not
# exchangeable over columns, so there is no m! term.
#
# "forward" (default): fit m = 1 on the pass-1 sub-grid of (pi1, pi2); at the
#    sub-grid point with the largest ELBO, add one factor at a time while the
#    evidence at that point goes up and the new factor passes the loading rule.
#    Each candidate is fitted from two starts, the current fit plus a column
#    from the leading component of the residual, and the spectral start with
#    m + 1 factors, and the one with the larger ELBO is kept. The warm start
#    alone can stay in a poor optimum: with too few factors, count traits
#    absorb the missing factor variance as overdispersion (small r_k, large
#    mu_k), and the fit with more factors may not leave that region.
# "overfit": fit m_max factors on the sub-grid, drop the columns failing the
#    loading rule, then remove or add one factor at a time while the evidence
#    goes up. Here the evidence is log sum_g exp(ELBO_g + log prior_g) over the
#    sub-grid plus m_eff log 2. Spurious columns of the overfitted fit die out
#    slowly (hundreds of sweeps at m_max), which makes this the slower route.

# Keep the columns `keep` (in that order) of a variational state.
vb_keep_columns <- function(vs, vd, keep) {
  m <- vs$m
  old_pairs <- vb_pairs(m)
  new_pairs <- vb_pairs(length(keep))
  map <- cbind(pmin(keep[new_pairs[, 1]], keep[new_pairs[, 2]]),
               pmax(keep[new_pairs[, 1]], keep[new_pairs[, 2]]))
  col <- match(paste(map[, 1], map[, 2]), paste(old_pairs[, 1], old_pairs[, 2]))
  idx <- c(vb_eta_idx(vd), vd$ne + keep)
  vs$m <- length(keep)
  vs$EF <- vs$EF[, keep, drop = FALSE]
  vs$VFpack <- vs$VFpack[, col, drop = FALSE]
  vs$th_m <- vs$th_m[, idx, drop = FALSE]
  vs$th_V <- vs$th_V[idx, idx, , drop = FALSE]
  vs$phi_b <- vs$phi_b[, keep, drop = FALSE]
  vs$vt_a <- vs$vt_a[keep]
  vs$vt_b <- vs$vt_b[keep]
  for (nm in c("u", "mb", "vb")) vs$gene[[nm]] <- vs$gene[[nm]][, keep, drop = FALSE]
  if (vd$d_f > 0) vs$al_m <- vs$al_m[, keep, drop = FALSE]
  vs$elbo <- vs$elbo_trace <- vs$iter <- vs$converged <- NULL
  vs
}

# Add one column, started from the leading component of the weighted residual
# of the working responses: R_ik = sqrt(W_ik) (z_ik - E[theta_ik]) with
# z = WY / W (y for continuous traits). If R ~ d u v', the new factor scores
# are sqrt(n) u (unit variance) and the loadings d v_k / (sqrt(n) sqrt(mean_i W_ik)).
# A column started at zero would stay there: with E[lambda_.l] = 0 the factor
# update gives E[F_.l] = E[B]'x, and with E[F_.l] near zero the loadings stay 0.
vb_add_column <- function(vs, vd) {
  n <- vd$n
  m <- vs$m
  vd$pairs <- vb_pairs(m)
  wt <- vb_weights(vs, vd)
  mom <- vb_theta_moments(vs, vd)
  R <- sqrt(wt$W) * (wt$WY / wt$W - mom$Eth)
  sv <- svd(R, nu = 1, nv = 1)
  f_new <- sqrt(n) * sv$u[, 1]
  lam_new <- sv$d[1] * sv$v[, 1] / sqrt(n) / sqrt(colMeans(wt$W))
  K <- vd$ne + m
  vs$m <- m + 1L
  vs$EF <- cbind(vs$EF, f_new)
  diag_new <- c(rep(0, m), 0.1)
  vs$VFpack <- cbind(vs$VFpack, matrix(rep(diag_new, each = n), n))
  vs$th_m <- cbind(vs$th_m, lam_new, deparse.level = 0)
  V <- array(0, c(K + 1L, K + 1L, vd$q))
  for (k in seq_len(vd$q)) {
    V[seq_len(K), seq_len(K), k] <- vs$th_V[, , k]
    V[K + 1L, K + 1L, k] <- 0.01
  }
  vs$th_V <- V
  vs$phi_b <- cbind(vs$phi_b, vs$phi_a)
  vs$vt_a <- c(vs$vt_a, 1)
  vs$vt_b <- c(vs$vt_b, 1)
  g <- vs$gene
  g$u <- cbind(g$u, 0.5)
  g$mb <- cbind(g$mb, 0)
  g$vb <- cbind(g$vb, g$s2)
  vs$gene <- g
  if (vd$d_f > 0) vs$al_m <- cbind(vs$al_m, 0)
  vs$elbo <- vs$elbo_trace <- vs$iter <- vs$converged <- NULL
  vs
}

# Standardized loadings of a variational state, by the Gibbs sampler's
# standardized_loadings() applied to the variational means.
vb_standardized_loadings <- function(vs, vd, dat) {
  st <- list(Lambda = vb_Lambda(vs, vd), F_mat = vs$EF, mu = vs$th_m[, 1],
             tau2 = ifelse(dat$response_types == "continuous", vs$psi_b / (vs$psi_a - 1), NA_real_),
             r = vs$r)
  if (vd$dt > 0) st$alpha <- vs$th_m[, 1 + seq_len(vd$dt), drop = FALSE]
  standardized_loadings(st, dat)
}

# Columns that pass the loading rule (logical).
vb_effective_columns <- function(vs, vd, dat, epsilon, min_loadings) {
  Ls <- vb_standardized_loadings(vs, vd, dat)
  colSums(abs(Ls) >= epsilon) >= min(min_loadings, vd$q)
}

# Fit a start at every sub-grid point; returns the fits, the evidence of m and
# the best fit.
vb_fit_subgrid <- function(start, sub, vd, dat, pr, ctrl, cores, epsilon, min_loadings) {
  fits <- vb_lapply(seq_len(nrow(sub)), cores, function(i) {
    vb_fit_one(vb_set_pi(start, sub$pi1[i], sub$pi2[i]), vd, pr, ctrl)
  })
  elbo <- vapply(fits, `[[`, 0, "elbo")
  lw <- elbo + vb_log_grid_prior(sub$pi1, pr$pi1_beta) + vb_log_grid_prior(sub$pi2, pr$pi2_beta)
  best <- fits[[which.max(elbo)]]
  eff <- vb_effective_columns(best, vd, dat, epsilon, min_loadings)
  list(fits = fits, best = best, m = best$m, m_eff = sum(eff), effective = eff,
       evidence = max(lw) + log(sum(exp(lw - max(lw)))) + sum(eff) * log(2),
       sweeps = sum(vapply(fits, `[[`, 0L, "iter")),
       decreases = sum(vapply(fits, `[[`, 0L, "elbo_decreases")))
}

# The "overfit" procedure (see the top of this file). Returns the chosen m,
# the best sub-grid fit at that m (the start of the final grid fit), a table of
# the candidates tried and the number of ELBO decreases.
vb_select_overfit <- function(vd, dat, pr, ctrl, sub, m_max, epsilon, min_loadings, cores, verbose) {
  rows <- list()
  decreases <- 0L
  fit_m <- function(start, step) {
    res <- vb_fit_subgrid(start, sub, vd, dat, pr, ctrl, cores, epsilon, min_loadings)
    if (verbose) message(sprintf("choosing m, %s: m = %d (%d effective), evidence %.3f",
                                 step, res$m, res$m_eff, res$evidence))
    rows[[length(rows) + 1L]] <<- data.frame(step = step, m = res$m, m_effective = res$m_eff,
                                             evidence = res$evidence, sweeps = res$sweeps,
                                             accepted = TRUE, stopped_early = FALSE)
    decreases <<- decreases + res$decreases
    res
  }
  reject_last <- function() rows[[length(rows)]]$accepted <<- FALSE

  cur <- fit_m(vb_init(vd, dat, pr, m_max), "overfitted start")
  keep <- which(cur$effective)
  if (!length(keep)) keep <- which.max(colSums(vb_standardized_loadings(cur$best, vd, dat)^2))
  if (length(keep) < cur$m) cur <- fit_m(vb_keep_columns(cur$best, vd, keep), "pruned")

  # Hill-climb on the evidence: fewer factors first; more only if no drop helped.
  moved <- FALSE
  for (dir in c(-1L, 1L)) {
    while (cur$m + dir >= 1L && cur$m + dir <= m_max) {
      if (dir < 0L) {
        Ls <- vb_standardized_loadings(cur$best, vd, dat)
        cand <- fit_m(vb_keep_columns(cur$best, vd, seq_len(cur$m)[-which.min(colSums(Ls^2))]),
                      "drop weakest")
      } else {
        cand <- fit_m(vb_add_column(cur$best, vd), "add residual factor")
      }
      if (cand$evidence <= cur$evidence || (dir > 0L && !all(cand$effective))) {
        reject_last()
        break
      }
      cur <- cand
      moved <- TRUE
    }
    if (moved) break
  }
  tried <- do.call(rbind, rows)
  tried$chosen <- FALSE
  tried$chosen[max(which(tried$accepted & tried$m == cur$m))] <- TRUE
  list(m = cur$m, best = cur$best, tried = tried, decreases = decreases)
}

# The "forward" procedure (see the top of this file); returns as
# vb_select_overfit().
vb_select_forward <- function(vd, dat, pr, ctrl, sub, m_max, epsilon, min_loadings, cores, verbose) {
  rows <- list()
  record <- function(f, step, evidence, eff, sweeps) {
    if (verbose) message(sprintf("choosing m, %s: m = %d (%d effective), evidence %.3f",
                                 step, f$m, sum(eff), evidence))
    rows[[length(rows) + 1L]] <<- data.frame(step = step, m = f$m, m_effective = sum(eff),
                                             evidence = evidence, sweeps = sweeps,
                                             accepted = TRUE, stopped_early = early)
  }
  early <- FALSE
  res <- vb_fit_subgrid(vb_init(vd, dat, pr, 1L), sub, vd, dat, pr, ctrl, cores, epsilon,
                        min_loadings)
  cur <- res$best
  cur_ev <- cur$elbo + res$m_eff * log(2)
  record(cur, "one factor", cur_ev, res$effective, res$sweeps)
  decreases <- res$decreases
  while (cur$m < m_max) {
    starts <- list(vb_add_column(cur, vd),
                   vb_set_pi(vb_init(vd, dat, pr, cur$m + 1L), cur$pi1, cur$pi2))
    # a candidate whose forecast evidence stays 2 below the current one is stopped
    below <- if (isTRUE(ctrl$early_reject)) {
      cur_ev - (cur$m + 1) * log(2) - 2
    } else -Inf
    two <- vb_lapply(1:2, min(cores, 2L), function(i) vb_fit_one(starts[[i]], vd, pr, ctrl, below))
    # The step is rejected early only if both starts were stopped; otherwise a
    # stopped start may still climb above the other (a plateau, then a rise),
    # so it is resumed to convergence.
    stopped <- vapply(two, function(f) isTRUE(f$stopped_early), NA)
    early <- all(stopped)
    if (any(stopped) && !early) {
      for (i in which(stopped)) {
        it0 <- two[[i]]$iter
        two[[i]] <- vb_fit_one(two[[i]], vd, pr, ctrl)
        two[[i]]$iter <- two[[i]]$iter + it0
      }
    }
    cand <- two[[which.max(vapply(two, `[[`, 0, "elbo"))]]
    eff <- vb_effective_columns(cand, vd, dat, epsilon, min_loadings)
    ev <- cand$elbo + sum(eff) * log(2)
    record(cand, c("add factor (warm start)", "add factor (spectral start)")[which.max(
      vapply(two, `[[`, 0, "elbo"))], ev, eff, two[[1]]$iter + two[[2]]$iter)
    decreases <- decreases + two[[1]]$elbo_decreases + two[[2]]$elbo_decreases
    if (ev <= cur_ev || !all(eff)) {
      rows[[length(rows)]]$accepted <- FALSE
      break
    }
    cur <- cand
    cur_ev <- ev
  }
  tried <- do.call(rbind, rows)
  tried$chosen <- FALSE
  tried$chosen[max(which(tried$accepted))] <- TRUE
  list(m = cur$m, best = cur, tried = tried, decreases = decreases)
}

# Variational posterior over the number of factors, from the fits made while
# choosing m: q(m) proportional to exp(evidence) over the numbers of effective
# factors tried (flat prior). A fit's evidence (ELBO + m_eff log 2, for "grid"
# the first-pass grid evidence) is a lower bound on log p(y | m) + m log 2, so
# the largest one per m is kept. A fit with columns failing the loading rule
# counts for its effective factors: an empty column adds almost nothing to the
# ELBO, and fmgpt() counts effective factors too. Fits with no effective factor
# are left out. No cost: only the evidence already computed is used.
vb_q_m <- function(tried) {
  tab <- tried[tried$m_effective >= 1L, , drop = FALSE]
  if (!nrow(tab)) return(NULL)
  ev <- tapply(tab$evidence, tab$m_effective, max)
  w <- exp(ev - max(ev))
  stats::setNames(as.numeric(w / sum(w)), names(ev))
}
