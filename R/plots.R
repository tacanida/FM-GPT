# Graphics for FM-GPT fits (base R graphics only).
#
# Style: the colours follow one reference palette (categorical slots in a
# fixed order, a blue-grey-red diverging scale for signed effects, grey for
# "not selected"). Multi-panel functions set and restore par(mfrow); single
# panel functions draw into the current device so they can be combined.

.fm_col <- list(
  ink = "#0b0b0b", ink2 = "#52514e", muted = "#898781", grid = "#e1e0d9",
  surface = "#fcfcfb", neutral = "#f0efec", neg = "#2a78d6", pos = "#e34948",
  other = "#b8b7b1", factor = "#1baf7a",
  series = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
             "#6250d6", "#e34948")
)

.fm_par <- function(...) {
  graphics::par(bg = .fm_col$surface, fg = .fm_col$ink2, col.axis = .fm_col$ink2,
                col.lab = .fm_col$ink2, col.main = .fm_col$ink, font.main = 1,
                cex.main = 1, las = 1, tcl = -0.2, mgp = c(2, 0.5, 0), bty = "n", ...)
}

.diverging <- function(n = 101) {
  grDevices::colorRampPalette(c(.fm_col$neg, .fm_col$neutral, .fm_col$pos))(n)
}

# Genes to display: explicit `genes`, else those selected at BFDR `alpha`.
.pick_genes <- function(fit, genes, alpha, fallback_all = 0L) {
  p <- pip(fit)
  if (!is.null(genes)) {
    if (is.numeric(genes)) genes <- names(p)[genes]
    bad <- setdiff(genes, names(p))
    if (length(bad)) stop("Unknown genes: ", paste(bad, collapse = ", "), call. = FALSE)
    return(genes)
  }
  if (length(p) <= fallback_all) return(names(p))
  sel <- names(p)[p >= bfdr(p, alpha)]
  if (!length(sel)) {
    stop(sprintf("No gene passes the BFDR %.2f threshold; supply `genes` or raise `alpha`.", alpha),
         call. = FALSE)
  }
  sel
}

.pick_traits <- function(fit, traits) {
  if (is.null(traits)) return(fit$phenotype_names)
  if (is.numeric(traits)) traits <- fit$phenotype_names[traits]
  bad <- setdiff(traits, fit$phenotype_names)
  if (length(bad)) stop("Unknown phenotypes: ", paste(bad, collapse = ", "), call. = FALSE)
  traits
}

# Draws of one entry of B Lambda' (gene j -> phenotype k).
.gte_draws <- function(fit, gene, trait) {
  B <- fit$draws$B
  L <- fit$draws$Lambda
  vapply(seq_along(fit$draws$m), function(s) {
    m <- fit$draws$m[s]
    sum(B[s, gene, seq_len(m)] * L[s, trait, seq_len(m)])
  }, numeric(1))
}

# Heatmap panel with a diverging scale centred at 0; `star` marks cells.
.heat_panel <- function(M, main, zlim = NULL, star = NULL, values = TRUE, cex = 0.75) {
  nr <- nrow(M)
  nc <- ncol(M)
  if (is.null(zlim)) zlim <- max(abs(M), 1e-8, na.rm = TRUE)
  graphics::image(seq_len(nc), seq_len(nr), t(M[nr:1, , drop = FALSE]), col = .diverging(),
                  zlim = c(-zlim, zlim), axes = FALSE, xlab = "", ylab = "", main = main)
  graphics::abline(h = seq(0.5, nr + 0.5), v = seq(0.5, nc + 0.5), col = .fm_col$surface, lwd = 2)
  graphics::axis(1, seq_len(nc), colnames(M), tick = FALSE, line = -0.5, cex.axis = 0.85)
  graphics::axis(2, seq_len(nr), rev(rownames(M)), tick = FALSE, line = -0.5, cex.axis = 0.85)
  if (values) {
    lab <- sprintf("%.2f", M)
    lab[abs(M) < 0.005] <- "0"
    if (!is.null(star)) lab[star] <- paste0(lab[star], "*")
    graphics::text(rep(seq_len(nc), each = nr), rep(nr:1, times = nc), lab, cex = cex,
                   col = .fm_col$ink)
  } else if (!is.null(star) && any(star)) {
    idx <- which(star, arr.ind = TRUE)
    graphics::text(idx[, 2], nr + 1 - idx[, 1], "*", cex = 1.2, col = .fm_col$ink)
  }
  invisible(zlim)
}

.trace_panel <- function(x, main, ylim = NULL, step = FALSE, chain = NULL) {
  if (is.null(ylim)) ylim <- range(x, na.rm = TRUE)
  if (is.null(chain)) chain <- rep(1L, length(x))
  xs <- split(x, chain)
  graphics::plot(c(1, max(lengths(xs))), ylim, type = "n", ylab = "",
                 xlab = if (length(xs) > 1L) "retained draw within chain" else "retained draw",
                 main = main, yaxt = if (step) "n" else "s")
  for (i in seq_along(xs)) {
    graphics::lines(xs[[i]], type = if (step) "s" else "l", lwd = 1,
                    col = if (length(xs) == 1L) .fm_col$series[1] else
                      grDevices::adjustcolor(.chain_col(i), 0.8))
  }
  if (step) graphics::axis(2, at = sort(unique(x)))
}

.chain_col <- function(i) .fm_col$series[(i - 1L) %% length(.fm_col$series) + 1L]

# Spread label positions so that neighbours are at least `gap` apart.
.spread <- function(y, gap) {
  o <- order(y)
  z <- y[o]
  for (i in seq_along(z)[-1]) z[i] <- max(z[i], z[i - 1] + gap)
  over <- max(0, z[length(z)] - max(y))
  z <- z - over / 2
  out <- numeric(length(y))
  out[o] <- z
  out
}

# ---------------------------------------------------------------------------
# Factor alignment
# ---------------------------------------------------------------------------

#' Align the latent factors across posterior draws
#'
#' The loadings \eqn{\Lambda} and gene effects \eqn{B} are identified only up
#' to an orthogonal rotation of the factors (which includes their order and
#' sign), and the number of factors changes during sampling. To summarise them
#' per factor, every draw is rotated onto a common reference:
#'
#' 1. The reference loadings are the leading `k` eigen-directions of the
#'    posterior mean of \eqn{\Lambda\Lambda^\top} (which is rotation invariant),
#'    \eqn{\Lambda^* = V_k D_k^{1/2}}, optionally varimax-rotated for
#'    interpretability, and oriented so that each factor's loadings sum to a
#'    positive number. By default `k` is the number of directions carrying at
#'    least `threshold` of the loading variance (the "effective factors" of
#'    [summary.fmgpt()]).
#' 2. Each draw \eqn{\Lambda^{(s)}} (\eqn{q \times m_s}) is matched to the
#'    reference by orthogonal Procrustes: \eqn{R_s = U V^\top}, where
#'    \eqn{U D V^\top} is the SVD of \eqn{\Lambda^{(s)\top}\Lambda^*}.
#' 3. The aligned draws are \eqn{\Lambda^{(s)} R_s}, \eqn{B^{(s)} R_s} and (for
#'    factor-level covariates) \eqn{\alpha^{(s)} R_s}. With
#'    the factor residual covariance fixed at \eqn{I} the aligned factors
#'    \eqn{R_s^\top F} again have unit residual variance, so the gene effects
#'    and loadings stay on the model's scales.
#'
#' Redundant columns (factor splitting) are absorbed by the projection, so a
#' true factor that the sampler spreads over two columns appears as one aligned
#' factor. The chain itself is not modified. Rotation-free summaries such as
#' [gene_trait_effects()] need no alignment.
#'
#' @param fit An `fmgpt` object.
#' @param k Number of aligned factors (default: effective factors).
#' @param threshold Minimum share of loading variance for a direction to count
#'   as an effective factor (used when `k = NULL`).
#' @param rotation How draws are matched to the reference. `"varimax"` and
#'   `"none"` rotate each draw by orthogonal Procrustes onto the varimax-rotated
#'   or principal-direction reference (steps 1-3 above). `"match"` only
#'   permutes and sign-flips each draw's columns: each draw column is assigned
#'   to at most one reference factor so that the sum of absolute cross-products
#'   \eqn{|\lambda_l^{(s)\top}\lambda^*_f|} is largest (Hungarian algorithm),
#'   draw columns left over are discarded and reference factors without a
#'   column get zeros; the reference is then replaced by the mean of the
#'   matched draws and the matching repeated once. Matching keeps exact zeros,
#'   so it is the default for spike-and-slab fits
#'   (`loading_prior = "spike_slab"`), for which it also reports inclusion
#'   probabilities; rotating would mix zero and nonzero loadings.
#'   `"varimax_match"` rotates each draw on its own: its leading `k` principal
#'   directions are varimax-rotated and then matched to the (varimax)
#'   reference by permutation and sign, as in MatchAlign (Poworoznek, Ferrari
#'   and Dunson, 2021). Unlike Procrustes, which pulls every draw onto the
#'   reference, this keeps the posterior uncertainty about where the varimax
#'   factors lie, so per-factor intervals are wider (experimental).
#' @param probs Quantiles for the credible intervals.
#' @param reference Optional \eqn{q \times k} matrix of reference loadings
#'   (rows in the order of the phenotypes). The draws are then aligned to it
#'   as given (no varimax, reordering, sign change or update), and `k` and
#'   `threshold` are ignored. Aligning several fits of the same phenotypes
#'   (e.g. one per region) to one reference makes their factors comparable;
#'   [factor_genetic()] does this for a list of fits.
#' @return An object of class `fmgpt_factors`: lists `Lambda`, `B` and (when
#'   available) `alpha`, each with posterior `mean`, `lower`, `upper` and
#'   `significant` (credible interval excludes 0) matrices; the aligned `draws`
#'   (with `resid_var`, \eqn{S \times k}: the residual variance of each aligned
#'   factor, \eqn{diag(R_s^\top R_s)}, 1 unless the draw has fewer factors than
#'   the reference or, with `"match"`, no column matched to it);
#'   the `reference` loadings; `k`; `share`, the share of loading variance of
#'   each aligned factor; `rotation`; and `probs`. With `rotation = "match"`,
#'   `inclusion` holds the posterior probabilities that each loading
#'   (`Lambda`, \eqn{q \times k}) and each gene effect (`B`, \eqn{p \times k})
#'   of the aligned factors is nonzero.
#' @seealso [plot_paths()], [plot_loadings()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' af <- align_factors(fit)
#' round(af$Lambda$mean, 2)
#' @export
align_factors <- function(fit, k = NULL, threshold = 0.05, rotation = NULL,
                          probs = c(0.025, 0.975), reference = NULL) {
  stopifnot(inherits(fit, "fmgpt"))
  rotation <- rotation %||% (if (is_spike_slab_fit(fit)) "match" else "varimax")
  rotation <- match.arg(rotation, c("varimax", "none", "match", "varimax_match"))
  # CUSP fits: only active factors are aligned (inactive columns set to zero)
  L <- active_lambda_draws(fit)
  B <- active_lambda_draws(fit, fit$draws$B)
  S <- dim(L)[1]
  q <- dim(L)[2]
  p <- dim(B)[2]
  mvec <- fit$draws$m
  LL <- matrix(0, q, q)
  for (s in seq_len(S)) LL <- LL + tcrossprod(matrix(L[s, , seq_len(mvec[s])], q))
  ev <- pmax(eigen(LL / S, symmetric = TRUE, only.values = TRUE)$values, 0)
  fixed_ref <- !is.null(reference)
  if (fixed_ref) {
    ref <- check_reference(reference, fit$phenotype_names)
    k <- ncol(ref)
    fac <- colnames(ref)
  } else {
    ref <- reference_loadings(LL / S, k, threshold, rotation, max(mvec))
    k <- ncol(ref)
    fac <- paste0("F", seq_len(k))
    dimnames(ref) <- list(fit$phenotype_names, fac)
  }

  has_alpha <- !is.null(fit$draws$alpha) && identical(fit$covariate_level, "factor")
  La <- array(NA_real_, c(S, q, k))
  Ba <- array(NA_real_, c(S, p, k))
  Ra <- matrix(NA_real_, S, k)
  if (has_alpha) {
    d <- dim(fit$draws$alpha)[2]
    Aa <- array(NA_real_, c(S, d, k))
  }
  if (rotation == "match") {
    # match every draw to the reference, then to the mean of the matched draws
    for (pass in if (fixed_ref) 2L else 1:2) {
      maps <- lapply(seq_len(S), function(s) match_columns(matrix(L[s, , seq_len(mvec[s])], q), ref))
      Lm <- array(0, c(S, q, k))
      for (s in seq_len(S)) Lm[s, , ] <- apply_match(matrix(L[s, , seq_len(mvec[s])], q), maps[[s]], k)
      if (pass == 1) {
        new_ref <- apply(Lm, c(2, 3), mean)
        new_ref <- matrix(new_ref, q, k)
        ok <- colSums(new_ref^2) > 0
        ref[, ok] <- new_ref[, ok]
        o <- order(-colSums(ref^2))
        ref <- orient_reference(ref[, o, drop = FALSE])
        dimnames(ref) <- list(fit$phenotype_names, fac)
      }
    }
    for (s in seq_len(S)) {
      ms <- seq_len(mvec[s])
      La[s, , ] <- Lm[s, , ]
      Ba[s, , ] <- apply_match(matrix(B[s, , ms], p), maps[[s]], k)
      Ra[s, ] <- as.numeric(maps[[s]]$col > 0)
      if (has_alpha) Aa[s, , ] <- apply_match(matrix(fit$draws$alpha[s, , ms], d), maps[[s]], k)
    }
  } else if (rotation == "varimax_match") {
    # each draw's own leading k directions, varimax-rotated, then matched to the
    # reference by permutation and sign: the draw's uncertainty about where the
    # varimax factors lie is kept (instead of pulling every draw onto the
    # reference as Procrustes does)
    for (s in seq_len(S)) {
      ms <- seq_len(mvec[s])
      Ls <- matrix(L[s, , ms], q)
      R <- varimax_match_rotation(Ls, ref)
      Ra[s, ] <- colSums(R^2)
      La[s, , ] <- Ls %*% R
      Ba[s, , ] <- matrix(B[s, , ms], p) %*% R
      if (has_alpha) Aa[s, , ] <- matrix(fit$draws$alpha[s, , ms], d) %*% R
    }
  } else {
    for (s in seq_len(S)) {
      ms <- seq_len(mvec[s])
      Ls <- matrix(L[s, , ms], q)
      sv <- svd(crossprod(Ls, ref))
      R <- sv$u %*% t(sv$v)
      Ra[s, ] <- colSums(R^2)
      La[s, , ] <- Ls %*% R
      Ba[s, , ] <- matrix(B[s, , ms], p) %*% R
      if (has_alpha) Aa[s, , ] <- matrix(fit$draws$alpha[s, , ms], d) %*% R
    }
  }
  summarise <- function(A, rn) {
    out <- list(mean = apply(A, c(2, 3), mean),
                lower = apply(A, c(2, 3), stats::quantile, probs[1]),
                upper = apply(A, c(2, 3), stats::quantile, probs[2]))
    out <- lapply(out, function(x) {
      x <- matrix(x, length(rn))
      dimnames(x) <- list(rn, fac)
      x
    })
    out$significant <- out$lower > 0 | out$upper < 0
    out
  }
  dimnames(La) <- list(NULL, fit$phenotype_names, fac)
  dimnames(Ba) <- list(NULL, fit$gene_names, fac)
  out <- list(Lambda = summarise(La, fit$phenotype_names), B = summarise(Ba, fit$gene_names),
              draws = list(Lambda = La, B = Ba, resid_var = Ra), reference = ref, k = k,
              share = stats::setNames(colSums(ref^2) / sum(ev), fac), rotation = rotation,
              probs = probs)
  if (rotation == "match") {
    out$inclusion <- list(Lambda = apply(La != 0, c(2, 3), mean), B = apply(Ba != 0, c(2, 3), mean))
    out$inclusion <- lapply(out$inclusion, function(x) { x <- matrix(x, length(x) / k); x })
    dimnames(out$inclusion$Lambda) <- list(fit$phenotype_names, fac)
    dimnames(out$inclusion$B) <- list(fit$gene_names, fac)
  }
  if (has_alpha) {
    cn <- fit$covariate_names %||% paste0("cov", seq_len(d))
    dimnames(Aa) <- list(NULL, cn, fac)
    out$alpha <- summarise(Aa, cn)
    out$draws$alpha <- Aa
  }
  structure(out, class = "fmgpt_factors")
}

#' @export
print.fmgpt_factors <- function(x, digits = 2, ...) {
  cat(sprintf("FM-GPT factors aligned across draws (%s): k = %d (%s of the loading variance)\n",
              if (identical(x$rotation, "match")) "permutation and sign" else "rotation",
              x$k, paste(sprintf("%.0f%%", 100 * x$share), collapse = ", ")))
  if (!is.null(x$inclusion)) {
    cat("Posterior mean loadings [P(loading != 0)] (* = P >= 0.5):\n")
    I <- x$inclusion$Lambda
    M <- matrix(sprintf(paste0("%.", digits, "f [%.2f]%s"), x$Lambda$mean, I, ifelse(I >= 0.5, "*", " ")),
                nrow(I), dimnames = dimnames(I))
    print(M, quote = FALSE, right = TRUE)
    cat("Gene -> factor inclusion probabilities P(B != 0):\n")
    print(round(x$inclusion$B, 2))
    return(invisible(x))
  }
  cat("Posterior mean loadings (* = credible interval excludes 0):\n")
  M <- matrix(sprintf(paste0("%.", digits, "f%s"), x$Lambda$mean, ifelse(x$Lambda$significant, "*", " ")),
              nrow(x$Lambda$mean), dimnames = dimnames(x$Lambda$mean))
  print(M, quote = FALSE, right = TRUE)
  invisible(x)
}

# Assign the columns of a draw's loadings Ls (q x m) to the reference factors
# (q x k): the assignment maximising the summed |cross-product| (Hungarian
# algorithm on the padded square problem), with the sign of each assigned
# column's cross-product. Returns, per reference factor, the draw column (0 =
# none) and the sign.
# Reference loadings for align_factors(): the leading k eigen-directions of a
# rotation-invariant q x q matrix LL (the posterior mean of Lambda Lambda'),
# scaled by the square roots of their eigenvalues, varimax-rotated (unless
# rotation = "none"), ordered by size and oriented so that each column sums to
# a positive number. k = NULL: directions with at least `threshold` of the
# loading variance.
reference_loadings <- function(LL, k, threshold, rotation, max_m) {
  q <- nrow(LL)
  e <- eigen(LL, symmetric = TRUE)
  ev <- pmax(e$values, 0)
  share_all <- ev / sum(ev)
  if (is.null(k)) k <- max(1L, sum(share_all >= threshold))
  k <- as.integer(min(k, q, max_m))
  ref <- e$vectors[, seq_len(k), drop = FALSE] %*% diag(sqrt(ev[seq_len(k)]), k)
  if (rotation %in% c("varimax", "match", "varimax_match") && k > 1) {
    ref <- ref %*% stats::varimax(ref)$rotmat
  }
  ref <- ref[, order(-colSums(ref^2)), drop = FALSE]
  orient_reference(ref)
}

# Sign convention: loadings of each factor sum to a positive number (the
# usual EFA convention); the largest loading decides near-balanced columns.
orient_reference <- function(ref) {
  sgn <- sign(colSums(ref))
  tie <- abs(colSums(ref)) < 1e-8 * sqrt(colSums(ref^2))
  sgn[tie] <- sign(ref[cbind(apply(abs(ref), 2, which.max), seq_len(ncol(ref)))])[tie]
  sgn[sgn == 0] <- 1
  sweep(ref, 2, sgn, `*`)
}

check_reference <- function(reference, traits) {
  ref <- as.matrix(reference)
  if (!is.numeric(ref) || nrow(ref) != length(traits) || ncol(ref) < 1L || anyNA(ref)) {
    stop("`reference` must be a numeric matrix with one row per phenotype and no missing values.",
         call. = FALSE)
  }
  if (!is.null(rownames(ref)) && !is.null(traits) && !identical(rownames(ref), traits)) {
    stop("The rows of `reference` must be the phenotypes, in the order of the fit.", call. = FALSE)
  }
  dimnames(ref) <- list(traits, colnames(ref) %||% paste0("F", seq_len(ncol(ref))))
  ref
}

# Rotation (m x k, orthonormal columns or zero columns) taking a draw's
# loadings Ls (q x m) to its own leading min(m, k) principal directions,
# varimax-rotated, with the columns then permuted and sign-flipped to match
# the reference (q x k). Reference factors left without a column get zeros.
varimax_match_rotation <- function(Ls, ref) {
  m <- ncol(Ls)
  k <- ncol(ref)
  kk <- min(m, k)
  V <- svd(Ls, nu = 0, nv = kk)$v                 # m x kk
  if (kk > 1) V <- V %*% stats::varimax(Ls %*% V)$rotmat
  map <- match_columns(Ls %*% V, ref)
  R <- matrix(0, m, k)
  on <- map$col > 0
  if (any(on)) R[, on] <- sweep(V[, map$col[on], drop = FALSE], 2, map$sign[on], `*`)
  R
}

match_columns <- function(Ls, ref) {
  m <- ncol(Ls)
  k <- ncol(ref)
  C <- crossprod(Ls, ref)                       # m x k
  n <- max(m, k)
  W <- matrix(0, n, n)
  W[seq_len(m), seq_len(k)] <- abs(C)
  a <- hungarian_max(W)                         # a[i] = reference assigned to draw column i
  col <- integer(k)
  sgn <- rep(1, k)
  for (i in seq_len(m)) {
    f <- a[i]
    if (f <= k && W[i, f] > 0) {
      col[f] <- i
      sgn[f] <- if (C[i, f] < 0) -1 else 1
    }
  }
  list(col = col, sign = sgn)
}

apply_match <- function(X, map, k) {
  out <- matrix(0, nrow(X), k)
  on <- map$col > 0
  if (any(on)) out[, on] <- sweep(X[, map$col[on], drop = FALSE], 2, map$sign[on], `*`)
  out
}

# Hungarian algorithm (Kuhn-Munkres, O(n^3) potentials version) for the
# assignment maximising sum W[i, a[i]] over permutations a of 1..n.
hungarian_max <- function(W) {
  n <- nrow(W)
  cost <- max(W) - W
  u <- numeric(n + 1)
  v <- numeric(n + 1)
  p <- integer(n + 1)          # p[j + 1]: row matched to column j (0 = none)
  way <- integer(n + 1)
  for (i in seq_len(n)) {
    p[1] <- i
    j0 <- 0L
    minv <- rep(Inf, n + 1)
    used <- rep(FALSE, n + 1)
    repeat {
      used[j0 + 1] <- TRUE
      i0 <- p[j0 + 1]
      delta <- Inf
      j1 <- 0L
      for (j in seq_len(n)) {
        if (!used[j + 1]) {
          cur <- cost[i0, j] - u[i0 + 1] - v[j + 1]
          if (cur < minv[j + 1]) {
            minv[j + 1] <- cur
            way[j + 1] <- j0
          }
          if (minv[j + 1] < delta) {
            delta <- minv[j + 1]
            j1 <- j
          }
        }
      }
      for (j in 0:n) {
        if (used[j + 1]) {
          u[p[j + 1] + 1] <- u[p[j + 1] + 1] + delta
          v[j + 1] <- v[j + 1] - delta
        } else {
          minv[j + 1] <- minv[j + 1] - delta
        }
      }
      j0 <- j1
      if (p[j0 + 1] == 0L) break
    }
    repeat {
      j1 <- way[j0 + 1]
      p[j0 + 1] <- p[j1 + 1]
      j0 <- j1
      if (j0 == 0L) break
    }
  }
  a <- integer(n)
  for (j in seq_len(n)) a[p[j + 1]] <- j
  a
}

# ---------------------------------------------------------------------------
# Trace plots
# ---------------------------------------------------------------------------

#' Trace plots of an FM-GPT fit
#'
#' Plots the retained (post burn-in, thinned) draws of selected parameters, one
#' panel each.
#'
#' Available entries for `which`:
#' - `"m"`: the number of factors (truncation level), as a step plot;
#' - `"s2"`, `"pi1_beta"`, `"pi2_beta"`, `"a1"`, `"a2"`: scalar parameters;
#' - `"tau2"` (continuous phenotypes), `"mu"` (all), `"r"` (count phenotypes):
#'   one panel per phenotype in `traits`;
#' - `"effects"`: gene \eqn{\to} phenotype effects \eqn{B\Lambda^\top} (rotation
#'   invariant, so their traces are meaningful even though the factors are not
#'   identified), chosen by `effects`;
#' - `"running_pip"`: see [plot_running_pip()];
#' - spike-and-slab fits only: `"n_loadings"`, the number of nonzero loadings,
#'   and `"rho"`, the loading inclusion probability of each factor label (up to
#'   the posterior median of \eqn{m}; labels can switch when factors are
#'   added or dropped); with `rho_prior = "hierarchical"` also `"rho_mu"`,
#'   the common mean of the \eqn{\rho_l}; with `column_prior = "cusp"` also
#'   `"n_active"`, the number of active factors.
#'
#' Individual loadings or gene effects are not traced because they are not
#' identified (see [align_factors()]).
#'
#' For multi-chain fits (`n_chains` in [fmgpt()]) every panel shows one line
#' per chain, in the colours of the package's categorical palette (chain 1
#' blue, chain 2 orange, chain 3 green, ...), against the draw number within
#' the chain. See [convergence()] for numerical diagnostics.
#'
#' @param fit An `fmgpt` object.
#' @param which Parameters to plot, in order.
#' @param traits Phenotypes for `"tau2"`, `"mu"` and `"r"` (names or indices).
#'   By default the first phenotype of each response type is used.
#' @param effects Gene-phenotype pairs for `"effects"`: a number `n` (the `n`
#'   pairs with the largest posterior mean \eqn{|B\Lambda^\top|}), a character
#'   vector such as `c("gene2:y3", "gene5:y4")`, or a two-column matrix of gene
#'   and phenotype names.
#' @param alpha BFDR level for the running PIP panel.
#' @param layout If `TRUE`, arrange the panels in a grid (and restore the
#'   previous layout afterwards); if `FALSE`, draw into the current layout.
#' @return The plotted traces (pooled over chains), invisibly, as a named list.
#' @export
plot_trace <- function(fit, which = c("m", "s2", "pi1_beta", "tau2", "mu", "r", "effects",
                                      "running_pip"),
                       traits = NULL, effects = 2, alpha = 0.1, layout = TRUE) {
  stopifnot(inherits(fit, "fmgpt"))
  vb_refuse(fit, "plot_trace()")
  allowed <- c("m", "s2", "pi1_beta", "pi2_beta", "a1", "a2", "tau2", "mu", "r", "effects",
               "running_pip", "rho", "n_loadings", "rho_mu", "n_active")
  if (any(c("rho", "n_loadings") %in% which) && !is_spike_slab_fit(fit)) {
    stop("\"rho\" and \"n_loadings\" are traced for spike-and-slab fits only.", call. = FALSE)
  }
  if ("n_active" %in% which && is.null(fit$draws$n_active)) {
    stop("\"n_active\" is traced for fits with column_prior = \"cusp\" only.", call. = FALSE)
  }
  if ("rho_mu" %in% which && is.null(fit$draws$rho_mu)) {
    stop("\"rho_mu\" is traced for spike-and-slab fits with rho_prior = \"hierarchical\" only.",
         call. = FALSE)
  }
  bad <- setdiff(which, allowed)
  if (length(bad)) stop("Unknown `which`: ", paste(bad, collapse = ", "), call. = FALSE)
  types <- stats::setNames(fit$response_types, fit$phenotype_names)
  if (is.null(traits)) {
    traits <- fit$phenotype_names[!duplicated(fit$response_types)]
  } else {
    traits <- .pick_traits(fit, traits)
  }
  labels <- c(m = "Number of factors m", s2 = "Gene-effect scale s2",
              pi1_beta = "Gene inclusion probability pi1", pi2_beta = "Factor inclusion probability pi2",
              a1 = "Shrinkage shape a1", a2 = "Shrinkage shape a2",
              rho_mu = "Common mean mu of the inclusion probabilities rho",
              n_active = "Number of active factors (CUSP)")
  panels <- list()
  for (w in which) {
    if (w %in% names(labels)) {
      panels[[w]] <- list(x = as.numeric(fit$draws[[w]]), main = labels[[w]],
                          step = w %in% c("m", "n_active"),
                          ylim = if (w %in% c("pi1_beta", "pi2_beta", "rho_mu")) c(0, 1))
    } else if (w %in% c("tau2", "mu", "r")) {
      keep <- switch(w, tau2 = traits[types[traits] == "continuous"],
                     r = traits[types[traits] == "count"], mu = traits)
      for (k in keep) {
        main <- switch(w, tau2 = sprintf("Residual variance tau2 (%s)", k),
                       mu = sprintf("Intercept mu (%s, %s)", k, types[[k]]),
                       r = sprintf("NB dispersion r (%s)", k))
        panels[[paste0(w, ":", k)]] <- list(x = fit$draws[[w]][, k], main = main)
      }
    } else if (w == "effects") {
      pairs <- .effect_pairs(fit, effects)
      for (i in seq_len(nrow(pairs))) {
        panels[[paste0("effect:", pairs[i, 1], ":", pairs[i, 2])]] <-
          list(x = .gte_draws(fit, pairs[i, 1], pairs[i, 2]),
               main = sprintf("Effect %s -> %s (B Lambda')", pairs[i, 1], pairs[i, 2]))
      }
    } else if (w == "running_pip") {
      panels[["running_pip"]] <- list(running_pip = TRUE)
    } else if (w == "n_loadings") {
      L <- active_lambda_draws(fit)
      panels[["n_loadings"]] <- list(x = rowSums(matrix(!is.na(L) & L != 0, dim(L)[1])),
                                     main = "Number of nonzero loadings", step = TRUE)
    } else if (w == "rho") {
      m_med <- max(1L, as.integer(round(stats::median(fit$draws$m))))
      for (l in seq_len(m_med)) {
        panels[[paste0("rho:", l)]] <- list(x = fit$draws$rho[, l], ylim = c(0, 1),
                                            main = sprintf("Loading inclusion rho (factor label %d)", l))
      }
    }
  }
  if (!length(panels)) stop("Nothing to plot for these `which` and `traits`.", call. = FALSE)
  nc <- n_chains_of(fit)
  if (layout) {
    op <- .fm_par(mfrow = grDevices::n2mfrow(length(panels)), mar = c(3.2, 3.2, 2.4, 0.8),
                  oma = c(0, 0, if (nc > 1L) 1.4 else 0, 0))
  } else {
    op <- .fm_par()
  }
  on.exit(graphics::par(op), add = TRUE)
  out <- list()
  for (nm in names(panels)) {
    pn <- panels[[nm]]
    if (isTRUE(pn$running_pip)) {
      out[[nm]] <- plot_running_pip(fit, alpha = alpha)
    } else {
      .trace_panel(pn$x, pn$main, ylim = pn$ylim, step = isTRUE(pn$step), chain = fit$draws$chain)
      out[[nm]] <- pn$x
    }
  }
  if (layout && nc > 1L) {
    for (i in seq_len(nc)) {
      graphics::mtext(paste("chain", i), side = 3, outer = TRUE, line = 0.2, cex = 0.8, font = 2,
                      at = 0.5 + (i - (nc + 1) / 2) * 0.09, col = .chain_col(i))
    }
  }
  invisible(out)
}

.effect_pairs <- function(fit, effects) {
  if (is.numeric(effects) && length(effects) == 1) {
    if (effects < 1) return(matrix(character(0), 0, 2))
    g <- gene_trait_effects(fit)$mean
    o <- order(-abs(g))[seq_len(min(effects, length(g)))]
    idx <- arrayInd(o, dim(g))
    return(cbind(rownames(g)[idx[, 1]], colnames(g)[idx[, 2]]))
  }
  if (is.character(effects) && is.null(dim(effects))) {
    effects <- do.call(rbind, strsplit(effects, ":", fixed = TRUE))
  }
  effects <- as.matrix(effects)
  if (ncol(effects) != 2) stop("`effects` must give gene and phenotype pairs.", call. = FALSE)
  bad <- setdiff(effects[, 1], fit$gene_names)
  if (length(bad)) stop("Unknown genes: ", paste(bad, collapse = ", "), call. = FALSE)
  .pick_traits(fit, effects[, 2])
  effects
}

#' Running posterior inclusion probabilities
#'
#' Plots, for each gene, the PIP computed from the first \eqn{s} retained draws
#' against \eqn{s}. Curves that have levelled off indicate that the selection
#' has converged; curves still drifting suggest running the chain longer
#' (see [fmgpt_extend()]).
#' Genes selected at BFDR level `alpha` (or those in `genes`) are coloured; up
#' to eight genes get their own colour, the rest are grey.
#'
#' For multi-chain fits each chain gets its own running PIP curve (same colour
#' for a gene, line type by chain), so chains that settle at different levels
#' are visible; see also [convergence()].
#'
#' @param fit An `fmgpt` object.
#' @param genes Genes to highlight (default: selected at BFDR `alpha`).
#' @param alpha BFDR level.
#' @param main Plot title.
#' @return The \eqn{S \times p} matrix of running PIPs, invisibly; for
#'   multi-chain fits an array of draw within chain by gene by chain.
#' @export
plot_running_pip <- function(fit, genes = NULL, alpha = 0.1, main = "Running gene PIP") {
  stopifnot(inherits(fit, "fmgpt"))
  vb_refuse(fit, "plot_running_pip()")
  nz <- inclusion_draws(fit)
  ch <- chain_of(fit)
  nc <- max(ch)
  runs <- lapply(seq_len(nc), function(c) {
    z <- nz[ch == c, , drop = FALSE]
    matrix(apply(z, 2, cumsum) / seq_len(nrow(z)), nrow(z), dimnames = list(NULL, fit$gene_names))
  })
  run <- runs[[1]]
  final <- colMeans(nz)
  hi <- tryCatch(.pick_genes(fit, genes, alpha), error = function(e) character(0))
  hi <- hi[order(-final[hi])]
  col_hi <- stats::setNames(rep(.fm_col$other, length(hi)), hi)
  col_hi[seq_len(min(8, length(hi)))] <- .fm_col$series[seq_len(min(8, length(hi)))]
  op <- .fm_par()
  on.exit(graphics::par(op), add = TRUE)
  S <- max(vapply(runs, nrow, 1L))
  graphics::plot(c(1, S), c(0, 1), type = "n", main = main, ylab = "PIP",
                 xlab = if (nc > 1L) "retained draw within chain" else "retained draw")
  lo <- setdiff(fit$gene_names, hi)
  # Highlighted genes are drawn from the top PIP down with decreasing width, so
  # curves that coincide (e.g. several genes at PIP 1) stay visible.
  lw <- stats::setNames(seq(3.5, 1.5, length.out = max(2, length(hi)))[seq_along(hi)], hi)
  if (nc > 1L) lw[] <- 1.6
  for (c in seq_len(nc)) {
    lty <- (c - 1L) %% 6L + 1L
    for (g in lo) graphics::lines(runs[[c]][, g], col = .fm_col$other, lwd = 1, lty = lty)
    for (g in hi) graphics::lines(runs[[c]][, g], col = col_hi[[g]], lwd = lw[[g]], lty = lty)
  }
  shown <- hi[seq_len(min(8, length(hi)))]
  leg <- c(shown, if (length(hi) && (length(lo) || length(hi) > 8)) "other genes")
  col <- c(col_hi[shown], if (length(leg) > length(shown)) .fm_col$other)
  lwd <- c(rep(2, length(shown)), if (length(leg) > length(shown)) 1)
  lty <- rep(1, length(leg))
  if (nc > 1L) {
    leg <- c(leg, paste("chain", seq_len(nc)))
    col <- c(col, rep(.fm_col$ink2, nc))
    lwd <- c(lwd, rep(1.2, nc))
    lty <- c(lty, (seq_len(nc) - 1L) %% 6L + 1L)
  }
  if (length(leg)) {
    graphics::legend("bottomright", leg, col = col, lwd = lwd, lty = lty, seg.len = 2.5,
                     bty = "n", text.col = .fm_col$ink2, cex = 0.8, ncol = if (length(leg) > 5) 2 else 1)
  }
  if (nc > 1L) {
    run <- array(unlist(runs), c(nrow(runs[[1]]), ncol(nz), nc),
                 dimnames = list(NULL, fit$gene_names, paste0("chain", seq_len(nc))))
  }
  invisible(run)
}

# ---------------------------------------------------------------------------
# PIPs and number of factors
# ---------------------------------------------------------------------------

#' Bar plot of gene PIPs with the Bayesian FDR threshold
#'
#' @param fit An `fmgpt` object, or a list of them (one per region), in which
#'   case the PIPs are pooled and a single BFDR threshold is applied.
#' @param alpha BFDR level for the dashed threshold line.
#' @param top Show only the `top` genes with the largest PIP (default: all genes
#'   if there are at most 50, otherwise the top 50).
#' @param sort Order bars by decreasing PIP (default when `top` is used);
#'   otherwise genes keep their input order.
#' @param sets If `TRUE`, colour the bars by gene credible set
#'   ([credible_sets()], with `coverage` and `min_purity`): genes of the same
#'   set share a colour, genes in no set are grey, and genes not selected at
#'   BFDR `alpha` are drawn paler. The legend gives each set's coverage.
#' @param coverage,min_purity Passed to [credible_sets()] when `sets = TRUE`.
#' @param main Plot title.
#' @return A data frame of genes, PIPs and selection status (and credible set
#'   when `sets = TRUE`), invisibly.
#' @export
plot_pip <- function(fit, alpha = 0.1, top = NULL, sort = NULL, sets = FALSE, coverage = 0.95,
                     min_purity = 0.5, main = "Gene PIPs") {
  p <- pip(fit)
  thr <- bfdr(p, alpha)
  if (is.null(top) && length(p) > 50) top <- 50
  if (is.null(sort)) sort <- !is.null(top)
  idx <- seq_along(p)
  if (sort) idx <- order(-p)
  if (!is.null(top)) idx <- idx[seq_len(min(top, length(idx)))]
  pp <- p[idx]
  sel <- pp >= thr
  op <- .fm_par(mar = c(5, 4, 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  cols <- ifelse(sel, .fm_col$series[1], .fm_col$other)
  set_of <- NULL
  if (sets) {
    cs <- credible_sets(fit, coverage, min_purity)
    # genes of a named list of regions are named <region>.<gene> by pip()
    key <- if (is.list(fit) && !inherits(fit, "fmgpt") && !is.null(names(fit))) {
      unlist(lapply(seq_along(cs$members), function(i) {
        stats::setNames(rep(names(cs$members)[i], length(cs$members[[i]])),
                        paste(cs$sets$region[i], cs$members[[i]], sep = "."))
      }))
    } else {
      unlist(lapply(names(cs$members), function(nm) stats::setNames(rep(nm, length(cs$members[[nm]])),
                                                                     cs$members[[nm]])))
    }
    set_of <- unname(key[names(pp)])
    set_col <- stats::setNames(.chain_col(seq_along(cs$members)), names(cs$members))
    cols <- ifelse(is.na(set_of), .fm_col$other, set_col[set_of])
    cols <- ifelse(sel, cols, grDevices::adjustcolor(cols, 0.45))
  }
  bp <- graphics::barplot(pp, col = cols, border = NA,
                          ylim = c(0, if (sets) 1.3 else 1.15), main = main,
                          ylab = "posterior inclusion probability",
                          yaxt = "n", las = 2, cex.names = if (length(pp) > 20) 0.6 else 0.85)
  graphics::axis(2, at = seq(0, 1, 0.2))
  if (thr <= 1) {
    graphics::abline(h = thr, lty = 2, col = .fm_col$ink2)
    graphics::text(graphics::par("usr")[2], thr, sprintf("BFDR %.2g cut-off (PIP %.2f)", alpha, thr),
                   adj = c(1, -0.4), cex = 0.75, col = .fm_col$ink2)
  }
  if (length(pp) <= 30) graphics::text(bp, pp, sprintf("%.2f", pp), pos = 3, cex = 0.7, col = .fm_col$ink)
  if (sets) {
    shown <- intersect(names(set_col), set_of)
    leg <- c(sprintf("%s (coverage %.2f)", shown, cs$sets$coverage[match(shown, names(cs$members))]),
             "no set", "paler: not selected")
    graphics::legend("topleft", leg, border = NA, bty = "n", text.col = .fm_col$ink2, cex = 0.75,
                     fill = c(set_col[shown], .fm_col$other, grDevices::adjustcolor(.fm_col$other, 0.45)),
                     ncol = min(4L, length(leg)), inset = c(0, -0.02))
  } else {
    graphics::legend("topleft", c("selected", "not selected"), fill = c(.fm_col$series[1], .fm_col$other),
                     border = NA, bty = "n", horiz = TRUE, text.col = .fm_col$ink2, cex = 0.8)
  }
  out <- data.frame(gene = names(pp), pip = unname(pp), selected = unname(sel))
  if (sets) out$credible_set <- set_of
  invisible(out)
}

#' How many factors? Truncation level and effective factors
#'
#' Two bar plots: the posterior distribution of the truncation level \eqn{m}
#' (`fit$draws$m`), and the share of loading variance carried by each
#' eigen-direction of the posterior mean of \eqn{\Lambda\Lambda^\top}. The
#' truncation level can exceed the number of factors that matter: a column is
#' kept while at least `min_loadings` of its loadings reach `epsilon` (see
#' [fmgpt()]), and the retained draws may mix over several values of \eqn{m}.
#' The directions above `threshold` (coloured) are the effective factors.
#' Only the leading `n_show` directions are drawn, and only bars of at least
#' 0.5% are labelled; the returned shares cover every direction.
#'
#' @param fit An `fmgpt` object.
#' @param which `"m"`, `"variance"` or both.
#' @param threshold Share of loading variance that defines an effective factor.
#' @param n_show Number of leading eigen-directions to draw (default: the
#'   effective factors plus 3, at least 6).
#' @param layout If `TRUE`, place the panels side by side (restoring the layout
#'   afterwards).
#' @return A list with `m` (table) and `variance` (shares), invisibly.
#' @export
plot_factors <- function(fit, which = c("m", "variance"), threshold = 0.05, n_show = NULL,
                         layout = TRUE) {
  stopifnot(inherits(fit, "fmgpt"))
  which <- match.arg(which, c("m", "variance"), several.ok = TRUE)
  op <- if (layout) .fm_par(mfrow = c(1, length(which)), mar = c(4, 4, 3, 1)) else .fm_par()
  on.exit(graphics::par(op), add = TRUE)
  tab <- table(factor(fit$draws$m, levels = seq_len(max(fit$draws$m))))
  fv <- factor_variance(fit)
  if ("m" %in% which) {
    pr <- tab / sum(tab)
    bp <- graphics::barplot(pr, col = .fm_col$series[1], border = NA, ylim = c(0, min(1, max(pr) * 1.2)),
                            main = "Posterior of the truncation level m", xlab = "m",
                            ylab = "proportion of draws")
    lab <- pr > 0                      # levels never visited stay unlabelled
    graphics::text(bp[lab], pr[lab], sprintf("%.2f", pr[lab]), pos = 3, cex = 0.75, col = .fm_col$ink)
  }
  if ("variance" %in% which) {
    k <- sum(fv >= threshold)
    if (is.null(n_show)) n_show <- max(6L, k + 3L)
    sh <- fv[seq_len(min(length(fv), n_show))]
    bp <- graphics::barplot(sh, names.arg = seq_along(sh), border = NA, ylim = c(0, 1.1),
                            col = ifelse(sh >= threshold, .fm_col$series[1], .fm_col$other),
                            main = sprintf("Effective factors: %d (share >= %.2g)", k, threshold),
                            xlab = expression("eigen-direction of " * E * "[" * Lambda * Lambda^T * "]"),
                            ylab = "share of loading variance")
    graphics::abline(h = threshold, lty = 2, col = .fm_col$ink2)
    lab <- sh >= 0.005                 # near-zero shares would only print overlapping 0.00s
    graphics::text(bp[lab], sh[lab], sprintf("%.2f", sh[lab]), pos = 3, cex = 0.75, col = .fm_col$ink)
  }
  invisible(list(m = tab, variance = fv))
}

# ---------------------------------------------------------------------------
# Heatmaps
# ---------------------------------------------------------------------------

#' Heatmap of gene or covariate effects on the phenotypes
#'
#' Shows the rotation-invariant effects on each phenotype's linear predictor:
#' \eqn{B\Lambda^\top} for genes ([gene_trait_effects()]) or the covariate
#' effects ([covariate_trait_effects()]). Blue is negative, red positive;
#' continuous phenotypes are standardized, binary and count phenotypes are on
#' the logit scale.
#'
#' Marks (`*`): for gene effects, `mark = "lfsr"` (default) marks the
#' gene-by-trait claims selected by [trait_claims()] at BFDR `alpha` with
#' minimum standardized effect `delta`: genes selected at `alpha`, then
#' effects of at least `delta` latent SD in a direction, at a Bayesian FDR of
#' `alpha` over those claims. `mark = "ci"` marks cells whose credible interval
#' excludes zero (the rule of earlier versions, and the only one for
#' covariates and for fits made before FMGPT 0.6.0). For spike-and-slab fits,
#' `mark = "pip"` marks cells whose gene-by-trait inclusion probability
#' \eqn{P(\beta_{jk} \neq 0)} (`pip` of [gene_trait_effects()]) is at least
#' `pip_threshold`. Under the default loading
#' prior the credible-interval rule over-calls small effects, because every
#' gene on a factor gets a small, confidently signed effect on every trait the
#' factor touches.
#'
#' @param fit An `fmgpt` object.
#' @param type `"gene"` or `"covariate"`.
#' @param genes Genes to show (names or indices). By default all genes if there
#'   are at most 25, otherwise those selected at BFDR `alpha`.
#' @param traits Phenotypes to show (default: all).
#' @param alpha BFDR level used when `genes = NULL`, and for the claims marked
#'   by `mark = "lfsr"`.
#' @param probs Credible interval reported (and used by `mark = "ci"`).
#' @param values `TRUE` prints the posterior means in the cells, `FALSE`
#'   nothing, and `"prob"` prints \eqn{1 - lfsr_\delta}, the posterior
#'   probability of an effect beyond `delta` in its more likely direction
#'   (gene effects only).
#' @param mark `"lfsr"`, `"ci"` or (spike-and-slab fits) `"pip"`, see Details.
#' @param pip_threshold Inclusion probability cut-off for `mark = "pip"`.
#' @param delta Minimum standardized effect size for `mark = "lfsr"` and
#'   `values = "prob"`.
#' @param main Plot title.
#' @return The list returned by [gene_trait_effects()] or
#'   [covariate_trait_effects()], restricted to the plotted rows and columns,
#'   with the marks in `marked`, invisibly.
#' @export
plot_effects <- function(fit, type = c("gene", "covariate"), genes = NULL, traits = NULL,
                         alpha = 0.1, probs = c(0.025, 0.975), values = TRUE,
                         mark = c("lfsr", "ci", "pip"), delta = default_delta,
                         pip_threshold = 0.5, main = NULL) {
  stopifnot(inherits(fit, "fmgpt"))
  type <- match.arg(type)
  mark <- match.arg(mark)
  if (!(isTRUE(values) || isFALSE(values) || identical(values, "prob"))) {
    stop("`values` must be TRUE, FALSE or \"prob\".", call. = FALSE)
  }
  traits <- .pick_traits(fit, traits)
  has_sd <- !is.null(fit$draws$latent_sd) && !anyNA(fit$draws$latent_sd)
  if (type == "gene") {
    eff <- gene_trait_effects(fit, probs)
    rows <- .pick_genes(fit, genes, alpha, fallback_all = 25L)
    main <- main %||% "Gene -> phenotype effects B Lambda'"
  } else {
    eff <- covariate_trait_effects(fit, probs)
    rows <- rownames(eff$mean)
    main <- main %||% "Covariate -> phenotype effects"
    mark <- "ci"
    if (identical(values, "prob")) stop("values = \"prob\" is for gene effects only.", call. = FALSE)
  }
  if (type == "gene" && (mark == "lfsr" || identical(values, "prob")) && !has_sd) {
    message("This fit has no latent SD draws (made before FMGPT 0.6.0): marking credible ",
            "intervals instead and printing posterior means.")
    mark <- "ci"
    if (identical(values, "prob")) values <- TRUE
  }
  eff <- lapply(eff, function(x) x[rows, traits, drop = FALSE])
  if (mark == "pip") {
    if (is.null(eff$pip)) {
      stop("mark = \"pip\" needs a spike-and-slab fit (loading_prior = \"spike_slab\").", call. = FALSE)
    }
    star <- eff$pip >= pip_threshold
    legend <- sprintf("* = P(gene -> trait path active) >= %g", pip_threshold)
  } else if (mark == "lfsr") {
    tc <- trait_claims(fit, alpha = alpha, delta = delta)
    star <- matrix(FALSE, length(rows), length(traits), dimnames = list(rows, traits))
    sel <- tc[tc$selected & tc$gene %in% rows & tc$trait %in% traits, , drop = FALSE]
    star[cbind(sel$gene, sel$trait)] <- TRUE
    legend <- sprintf("* = effect beyond %g latent SD selected at BFDR %g (trait_claims())", delta, alpha)
  } else {
    star <- eff$lower > 0 | eff$upper < 0
    legend <- sprintf("* = %g%% credible interval excludes 0", 100 * diff(probs))
  }
  eff$marked <- star
  op <- .fm_par(mar = c(4, 6, 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  show_values <- !isFALSE(values) && length(eff$mean) <= 400
  if (identical(values, "prob")) {
    pr <- gene_trait_effects(fit, probs, delta = delta, scale = "standardized")
    P <- 1 - pr$lfsr[rows, traits, drop = FALSE]
    z <- .heat_panel(eff$mean, main, star = if (show_values) NULL else star, values = FALSE)
    if (show_values) {
      nr <- nrow(P)
      lab <- sprintf("%.2f", P)
      lab[star] <- paste0(lab[star], "*")
      graphics::text(rep(seq_len(ncol(P)), each = nr), rep(nr:1, times = ncol(P)), lab,
                     cex = 0.75, col = .fm_col$ink)
    }
    legend <- paste0(legend, "; values: P(effect beyond delta in its direction)")
  } else {
    z <- .heat_panel(eff$mean, main, star = star, values = show_values)
  }
  graphics::mtext(sprintf("blue < 0 < red (scale +/- %.2f); %s", z, legend),
                  side = 1, line = 2.5, cex = 0.7, col = .fm_col$ink2)
  invisible(eff)
}

#' Heatmaps of the aligned loadings and gene effects
#'
#' Per-factor summaries after aligning the factors across draws with
#' [align_factors()]: the loadings \eqn{\Lambda} (phenotypes by factors), the
#' gene effects \eqn{B} (genes by factors) and, for factor-level covariates,
#' \eqn{\alpha}. Cells whose credible interval excludes zero are marked `*`.
#'
#' @param fit An `fmgpt` object.
#' @param which Any of `"Lambda"`, `"B"`, `"alpha"`.
#' @param genes Genes shown in the `B` panel (default: all if at most 25,
#'   otherwise those selected at BFDR `alpha`).
#' @param alpha BFDR level used when `genes = NULL`.
#' @param aligned Output of [align_factors()]; computed with `...` if `NULL`.
#' @param layout If `TRUE`, place the panels side by side.
#' @param ... Passed to [align_factors()] (e.g. `k`, `rotation`, `probs`).
#' @return The `fmgpt_factors` object, invisibly.
#' @export
plot_loadings <- function(fit, which = c("Lambda", "B", "alpha"), genes = NULL, alpha = 0.1,
                          aligned = NULL, layout = TRUE, ...) {
  stopifnot(inherits(fit, "fmgpt"))
  which <- match.arg(which, c("Lambda", "B", "alpha"), several.ok = TRUE)
  af <- aligned %||% align_factors(fit, ...)
  if (is.null(af$alpha)) which <- setdiff(which, "alpha")
  op <- if (layout) .fm_par(mfrow = c(1, length(which)), mar = c(4, 6, 3, 1)) else .fm_par()
  on.exit(graphics::par(op), add = TRUE)
  fac_lab <- sprintf("%s (%.0f%%)", names(af$share), 100 * af$share)
  for (w in which) {
    x <- af[[w]]
    rows <- if (w == "B") .pick_genes(fit, genes, alpha, fallback_all = 25L) else rownames(x$mean)
    M <- x$mean[rows, , drop = FALSE]
    colnames(M) <- fac_lab
    main <- switch(w, Lambda = "Loadings Lambda", B = "Gene effects B", alpha = "Covariate effects alpha")
    incl <- af$inclusion[[w]]
    star <- if (!is.null(incl)) incl[rows, , drop = FALSE] >= 0.5 else x$significant[rows, , drop = FALSE]
    .heat_panel(M, main, star = star, values = length(M) <= 300)
  }
  legend <- if (!is.null(af$inclusion)) {
    "Factors matched across draws by permutation and sign; * = P(nonzero) >= 0.5"
  } else {
    sprintf("Factors aligned across draws (%s reference); * = %g%% credible interval excludes 0",
            if (identical(af$rotation, "none")) "principal-direction" else "varimax", 100 * diff(af$probs))
  }
  graphics::mtext(legend, side = 1, line = -1.2, outer = layout, cex = 0.7, col = .fm_col$ink2)
  invisible(af)
}

# ---------------------------------------------------------------------------
# Path diagram
# ---------------------------------------------------------------------------

#' Path diagram: genes to factors to phenotypes
#'
#' Draws the estimated paths from genes (left) through the aligned latent
#' factors (middle) to the phenotypes (right). Edge width is proportional to
#' the absolute posterior mean (gene effects \eqn{B} and loadings
#' \eqn{\Lambda} after [align_factors()]); red edges are positive, blue
#' negative. By default only the genes selected at BFDR `alpha` are shown, and
#' an edge is drawn only when its credible interval excludes zero.
#'
#' @param fit An `fmgpt` object.
#' @param genes Genes to show (names or indices; default: selected at BFDR
#'   `alpha`).
#' @param alpha BFDR level used when `genes = NULL`.
#' @param traits Phenotypes to show (default: all).
#' @param hide_nonsignificant If `TRUE` (default), omit edges that fail
#'   `edge_rule`; if `FALSE`, draw them faintly.
#' @param edge_rule Which edges count as present: `"pip"` (default for
#'   spike-and-slab fits) when the posterior probability that the gene effect
#'   or loading is nonzero, from [align_factors()] with `rotation = "match"`,
#'   is at least `pip_threshold`; `"ci"` (default otherwise) when its credible
#'   interval excludes zero.
#' @param pip_threshold Inclusion probability cut-off for `edge_rule = "pip"`.
#' @param drop_unconnected Omit factors without a drawn gene (or covariate)
#'   edge, and phenotypes without a drawn loading edge.
#' @param covariates Also show factor-level covariates as nodes on the left.
#' @param aligned Output of [align_factors()]; computed with `...` if `NULL`.
#' @param main Plot title.
#' @param ... Passed to [align_factors()] (e.g. `k`, `probs`).
#' @return A list of two data frames, `gene_factor` and `factor_trait` (and
#'   `covariate_factor` if requested), with the posterior mean, credible
#'   interval and whether each edge was drawn, invisibly.
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' plot_paths(fit, genes = 1:4)
#' @export
plot_paths <- function(fit, genes = NULL, alpha = 0.1, traits = NULL, hide_nonsignificant = TRUE,
                       drop_unconnected = TRUE, covariates = FALSE, aligned = NULL,
                       edge_rule = NULL, pip_threshold = 0.5,
                       main = "Gene -> factor -> phenotype paths", ...) {
  stopifnot(inherits(fit, "fmgpt"))
  genes <- .pick_genes(fit, genes, alpha)
  traits <- .pick_traits(fit, traits)
  af <- aligned %||% align_factors(fit, ...)
  edge_rule <- edge_rule %||% (if (!is.null(af$inclusion)) "pip" else "ci")
  edge_rule <- match.arg(edge_rule, c("pip", "ci"))
  if (edge_rule == "pip" && is.null(af$inclusion)) {
    stop("edge_rule = \"pip\" needs inclusion probabilities: a spike-and-slab fit aligned with ",
         "rotation = \"match\".", call. = FALSE)
  }
  if (covariates && is.null(af$alpha)) {
    warning("No factor-level covariates in this fit; `covariates` ignored.", call. = FALSE)
    covariates <- FALSE
  }
  edges <- function(x, rows, from, to, incl = NULL) {
    d <- expand.grid(from = rows, to = colnames(x$mean), stringsAsFactors = FALSE)
    idx <- cbind(match(d$from, rownames(x$mean)), match(d$to, colnames(x$mean)))
    d$estimate <- x$mean[idx]
    d$lower <- x$lower[idx]
    d$upper <- x$upper[idx]
    if (!is.null(incl)) d$pip <- incl[idx]
    d$significant <- if (edge_rule == "pip" && !is.null(incl)) incl[idx] >= pip_threshold else x$significant[idx]
    names(d)[1:2] <- c(from, to)
    d
  }
  gf <- edges(af$B, genes, "gene", "factor", af$inclusion$B)
  ft <- edges(af$Lambda, traits, "trait", "factor", af$inclusion$Lambda)
  ft <- ft[, c("factor", "trait", setdiff(names(ft), c("factor", "trait")))]
  cf <- if (covariates) edges(af$alpha, rownames(af$alpha$mean), "covariate", "factor") else NULL
  # A gene that is in the model in only part of the draws has many exact zeros;
  # treat edges with posterior mean 0 as absent.
  gf$drawn <- (gf$significant | !hide_nonsignificant) & gf$estimate != 0
  ft$drawn <- ft$significant | !hide_nonsignificant
  if (!is.null(cf)) cf$drawn <- cf$significant | !hide_nonsignificant
  facs <- colnames(af$B$mean)
  if (drop_unconnected) {
    used_f <- unique(c(gf$factor[gf$drawn], if (!is.null(cf)) cf$factor[cf$drawn]))
    if (length(used_f)) facs <- facs[facs %in% used_f]
    ft$drawn <- ft$drawn & ft$factor %in% facs
    traits <- traits[traits %in% ft$trait[ft$drawn]]
    if (!length(traits)) traits <- unique(ft$trait)
  }
  left <- c(genes, if (!is.null(cf)) rownames(af$alpha$mean))
  is_cov <- c(rep(FALSE, length(genes)), rep(TRUE, length(left) - length(genes)))
  pos_y <- function(n) {
    if (n == 1) return(0.5)
    step <- min(0.84 / (n - 1), 0.22)
    0.5 + step * ((n - 1) / 2 - seq_len(n) + 1)
  }
  y_left <- stats::setNames(pos_y(length(left)), left)
  y_fac <- stats::setNames(pos_y(length(facs)), facs)
  y_tr <- stats::setNames(pos_y(length(traits)), traits)
  x_left <- 0.3
  x_fac <- 1.5
  x_tr <- 2.6
  op <- .fm_par(mar = c(2.5, 1, 3, 1))
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  graphics::plot.window(xlim = c(-0.35, 3.45), ylim = c(0, 1))
  graphics::title(main = main)
  cex_lab <- if (max(length(left), length(traits)) > 15) 0.6 else 0.8
  draw <- function(d, from, x0, y0, x1, y1, wmax) {
    for (i in which(d$drawn & d[[from]] %in% names(y0) & d$factor %in% names(y1))) {
      faint <- !d$significant[i]
      col <- if (d$estimate[i] > 0) .fm_col$pos else .fm_col$neg
      graphics::segments(x0, y0[[d[[from]][i]]], x1, y1[[d$factor[i]]],
                         lwd = 1 + 9 * abs(d$estimate[i]) / wmax,
                         col = grDevices::adjustcolor(col, if (faint) 0.25 else 0.85),
                         lty = if (faint) 2 else 1)
    }
  }
  wl <- max(abs(c(gf$estimate[gf$drawn], if (!is.null(cf)) cf$estimate[cf$drawn])), 1e-8)
  draw(gf, "gene", x_left + 0.05, y_left, x_fac - 0.05, y_fac, wl)
  if (!is.null(cf)) draw(cf, "covariate", x_left + 0.05, y_left, x_fac - 0.05, y_fac, wl)
  ft2 <- ft[ft$trait %in% traits, ]
  wt <- max(abs(ft2$estimate[ft2$drawn]), 1e-8)
  for (i in which(ft2$drawn)) {
    faint <- !ft2$significant[i]
    col <- if (ft2$estimate[i] > 0) .fm_col$pos else .fm_col$neg
    graphics::segments(x_fac + 0.05, y_fac[[ft2$factor[i]]], x_tr - 0.05, y_tr[[ft2$trait[i]]],
                       lwd = 1 + 6 * abs(ft2$estimate[i]) / wt,
                       col = grDevices::adjustcolor(col, if (faint) 0.25 else 0.85),
                       lty = if (faint) 2 else 1)
  }
  pips <- pip(fit)
  graphics::points(rep(x_left, length(left)), y_left, pch = ifelse(is_cov, 23, 21), cex = 2.6,
                   bg = ifelse(is_cov, .fm_col$neutral, .fm_col$series[1]), col = .fm_col$surface)
  lab_left <- ifelse(is_cov, left, sprintf("%s  PIP %.2f", left, pips[left]))
  graphics::text(x_left - 0.12, y_left, lab_left, adj = 1, cex = cex_lab, col = .fm_col$ink)
  graphics::points(rep(x_fac, length(facs)), y_fac, pch = 22, cex = 4, bg = .fm_col$factor,
                   col = .fm_col$surface)
  flab <- sprintf("%s (%.0f%%)", facs, 100 * af$share[facs])
  fw <- graphics::strwidth(flab, cex = 0.85) / 2 + 0.03
  fh <- graphics::strheight("F", cex = 0.85)
  graphics::rect(x_fac - fw, y_fac + 0.065 - fh, x_fac + fw, y_fac + 0.065 + fh,
                 col = .fm_col$surface, border = NA)
  graphics::text(x_fac, y_fac + 0.065, flab, cex = 0.85, col = .fm_col$ink)
  types <- stats::setNames(fit$response_types, fit$phenotype_names)
  graphics::points(rep(x_tr, length(traits)), y_tr, pch = 21, cex = 2.6, bg = .fm_col$neutral,
                   col = .fm_col$ink2)
  graphics::text(x_tr + 0.12, y_tr, sprintf("%s (%s)", traits, types[traits]), adj = 0, cex = cex_lab,
                 col = .fm_col$ink)
  rule <- if (hide_nonsignificant) {
    sprintf("edges shown when the %g%% credible interval excludes 0", 100 * diff(af$probs))
  } else {
    sprintf("dashed = %g%% credible interval includes 0", 100 * diff(af$probs))
  }
  graphics::mtext(paste0("Width = |posterior mean| (gene effects and loadings scaled separately); red +, blue -; ",
                         rule, ". Factor % = share of loading variance."),
                  side = 1, line = 1, cex = 0.7, col = .fm_col$ink2)
  out <- list(gene_factor = gf, factor_trait = ft)
  if (!is.null(cf)) out$covariate_factor <- cf
  invisible(out)
}

# ---------------------------------------------------------------------------
# plot method
# ---------------------------------------------------------------------------

#' Plot an FM-GPT fit
#'
#' Dispatches to the plotting functions of the package.
#'
#' @param x An `fmgpt` object.
#' @param type One of `"trace"` ([plot_trace()]), `"pip"` ([plot_pip()]),
#'   `"running_pip"` ([plot_running_pip()]), `"factors"` ([plot_factors()]),
#'   `"effects"` ([plot_effects()]), `"loadings"` ([plot_loadings()]) or
#'   `"paths"` ([plot_paths()]) or `"ppc"` ([plot_ppc()], for fits with
#'   `ppc = TRUE`).
#' @param ... Passed to the chosen function.
#' @return The value of the chosen function, invisibly.
#' @export
plot.fmgpt <- function(x, type = c("paths", "pip", "trace", "running_pip", "factors", "effects",
                                   "loadings", "ppc"), ...) {
  type <- match.arg(type)
  f <- switch(type, trace = plot_trace, pip = plot_pip, running_pip = plot_running_pip,
              factors = plot_factors, effects = plot_effects, loadings = plot_loadings,
              paths = plot_paths, ppc = plot_ppc)
  invisible(f(x, ...))
}
