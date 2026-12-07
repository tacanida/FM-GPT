# Genetic variance and genetic correlation of the latent factors through
# GReX: the factor-level counterpart of genetic_cor().

#' Genetic variance and genetic correlation of the factors through GReX
#'
#' The factor-level counterpart of [genetic_cor()]. Every effect of a gene on
#' the traits passes through the factors, so the trait-level genetic
#' covariance of [genetic_cor()] is \eqn{G = \Lambda K \Lambda^\top}, where
#' \deqn{K = B^\top \Sigma_x B \quad (m \times m)}
#' is the covariance of the factors carried by the region's GReX (the factor
#' covariance is \eqn{K + I}). With many phenotypes, \eqn{K} and the loadings
#' summarise the \eqn{q \times q} genetic correlation matrix in a few numbers.
#'
#' Factors are identified only up to rotation, so the draws are first aligned
#' with [align_factors()]. Under the MGP prior each draw is varimax-rotated on
#' its own and its factors matched by permutation and sign to varimax
#' reference loadings (`rotation = "varimax_match"`); under spike-and-slab the
#' draws are only permuted and sign-flipped (`"match"`). Rotating each draw on
#' its own keeps the posterior uncertainty about where the varimax factors
#' lie: Procrustes onto the reference (`"varimax"`) pulls every draw onto it,
#' and in simulations its 95% intervals for factor \eqn{h^2} covered the truth
#' only 81-89% of the time (93-100% with `"varimax_match"`). Then, per draw,
#' with \eqn{K} on the aligned factors:
#'
#' * `h2`: \eqn{h^2_l = K_{ll}/(K_{ll} + 1)}, the share of factor \eqn{l}'s
#'   variance explained by the region's GReX;
#' * `rg`: \eqn{K_{ll'}/\sqrt{K_{ll}K_{l'l'}}}, the genetic correlation of two
#'   factors, i.e. whether the genes that move one factor also move the other;
#' * `genes`: \eqn{B_{jl}^2 \Sigma_{x,jj}/(K_{ll} + 1)}, the share of factor
#'   \eqn{l}'s variance explained by gene \eqn{j} alone (these do not add up to
#'   \eqn{h^2_l} when GReX are correlated).
#'
#' These depend on the rotation chosen for the factors, as any per-factor
#' summary does: read them together with the loadings of the factors
#' (`factors`, and [align_factors()]). Under the MGP prior varimax recovers
#' the factors when their true loadings are sparse; when it does not, factor
#' \eqn{h^2} and \eqn{r_g} describe the varimax factors, not the true ones.
#' `captured` is the share of the region's genetic variance on the active
#' factors that the aligned factors retain; a low value means the genes act on
#' directions the reference does not contain. For a region without genetic
#' signal it is a ratio of tiny numbers and meaningless; `print()` only
#' mentions regions whose genetic variance (`genetic_var`, the trace of
#' \eqn{K} before alignment) is at least `h2_rel_min` of the largest.
#'
#' `axes` needs no alignment. It is the spectrum of the genetic covariance of
#' the traits on the latent correlation scale,
#' \eqn{D^{-1/2} G D^{-1/2}} with \eqn{D = diag(V_k)} (see [genetic_cor()]):
#' the eigenvalues sum to \eqn{\sum_k h^2_k}, `share` is each axis's share of
#' that sum, and `n_eff` \eqn{= (\sum\lambda)^2/\sum\lambda^2} is the effective
#' number of independent directions in which the region's genes move the
#' traits (1 when all genes push the traits in one direction, as with one
#' causal gene). `profile` gives, for the leading axes of the posterior mean
#' of that matrix, each trait's loading (eigenvector times the square root of
#' its eigenvalue). The spectrum is computed from \eqn{m \times m} and
#' \eqn{p \times p} matrices, so it is cheap for many traits. It weighs every
#' trait equally, so a group of many similar traits dominates it.
#'
#' **Several regions.** Pass a list of fits (one per region, the same
#' phenotypes, regions far enough apart for their GReX to be uncorrelated).
#' The draws of every region are aligned to one reference, from the average
#' over regions of the posterior mean of \eqn{\Lambda\Lambda^\top} (or to
#' `reference`), so that factor \eqn{l} is the same factor in every region.
#' Each regional fit fixes the residual variance of its factors at 1, and that
#' residual holds the genetic variance of the other regions, so the regions'
#' \eqn{K} are on different scales. Each is therefore put on the scale of its
#' own factor variance, \eqn{C_r = D_r^{-1/2} K_r D_r^{-1/2}} with
#' \eqn{D_r = diag(K_r + I)} (the diagonal of \eqn{C_r} is the region's factor
#' \eqn{h^2}), and the \eqn{C_r} are added: with independent GReX the regions'
#' factor \eqn{h^2} add up to the pooled one, and \eqn{r_g} is computed from
#' the sum. (Trait-level [genetic_cor()] needs no such step, since the traits'
#' scale is the same in every fit.) Draws are paired after thinning each fit to
#' the smallest number of draws. The rescaling is exact when the regions'
#' factors are genetically uncorrelated; when several regions carry strong
#' signal on correlated factors it is approximate, and in simulations with
#' four strong regions the pooled estimates stayed unbiased but the 95%
#' intervals for \eqn{r_g} covered the truth only 80% of the time (93% for
#' \eqn{h^2}).
#'
#' By default (`factors = "active"`) gene effects on factors that carry no
#' signal (those the adaptive step would drop, as in [pip()]) are not
#' counted: such a factor moves no trait, so its genetic variance reaches no
#' phenotype.
#'
#' @param fit An `fmgpt` object, or a list of them (one per region, fitted to
#'   the same phenotypes).
#' @param k,threshold,rotation Passed to [align_factors()] to build the
#'   reference (number of factors; minimum share of loading variance for a
#'   factor when `k = NULL`; `"varimax_match"` (default under the MGP prior),
#'   `"varimax"`, `"none"` or `"match"` (default under spike-and-slab)).
#' @param reference Optional \eqn{q \times k} reference loadings (e.g. the
#'   `reference` of an earlier result), to align to instead of building one.
#' @param factors `"active"` (default) counts gene effects only on factors
#'   that carry signal; `"all"` counts every factor.
#' @param probs Quantiles for the credible intervals.
#' @param h2_rel_min Factors whose posterior mean \eqn{h^2} is below this share
#'   of the largest one are flagged as negligible; their \eqn{r_g} is noise.
#' @param n_top Number of traits listed per factor and per axis.
#' @return An object of class `fmgpt_factor_genetic`: `factors` (one row per
#'   aligned factor: `factor`, `share` of the loading variance, `traits`, its
#'   largest loadings); `h2` (one row per factor: `mean`, `lower`, `upper`,
#'   `negligible`); `rg` (lists of \eqn{k \times k} matrices `mean`, `lower`,
#'   `upper`, `prob_pos`, `defined`); `genes` (`mean`, `lower`, `upper`:
#'   genes \eqn{\times} factors; rows `region:gene` when gene names repeat
#'   across a list of fits);
#'   `axes` (`table`: eigenvalue `mean`, `lower`, `upper` and `share` of the
#'   leading axes; `n_eff`: mean and interval; `profile`: traits
#'   \eqn{\times} axes); `captured` and `genetic_var` (per region);
#'   `reference`; `k`;
#'   `rotation`; `n_regions`; the `draws` (`h2`; `K`, the aligned
#'   \eqn{K} summed over regions; `C`, the pooled genetic covariance on the
#'   factors' scale, whose diagonal is `h2`; `rg`; `eigen`; `n_eff`);
#'   `probs`.
#' @seealso [genetic_cor()], [align_factors()], [plot_factor_genetic()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 8, m = 2, n_causal_per_region = 2)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' fg <- factor_genetic(fit)
#' fg
#' @export
factor_genetic <- function(fit, k = NULL, threshold = 0.05, rotation = NULL, reference = NULL,
                           factors = c("active", "all"), probs = c(0.025, 0.975),
                           h2_rel_min = 0.05, n_top = 3L) {
  factors <- match.arg(factors)
  fits <- as_region_list(fit)
  traits <- fits[[1]]$phenotype_names
  for (f in fits) {
    if (!identical(f$phenotype_names, traits)) {
      stop("All fits must have the same phenotypes (in the same order).", call. = FALSE)
    }
    latent_sd_draws(f)  # informative error for fits made before 0.6.0
  }
  nr <- length(fits)
  q <- length(traits)
  rotation <- rotation %||% (if (is_spike_slab_fit(fits[[1]])) "match" else "varimax_match")
  rotation <- match.arg(rotation, c("varimax", "none", "match", "varimax_match"))
  masked <- lapply(fits, mask_inactive_B, factors = factors)
  if (is.null(reference) && nr > 1L) {
    LL <- Reduce(`+`, lapply(fits, mean_LL)) / nr
    reference <- reference_loadings(LL, k, threshold, rotation,
                                    max(vapply(fits, function(f) max(f$draws$m), 1)))
    dimnames(reference) <- list(traits, paste0("F", seq_len(ncol(reference))))
  }
  al <- lapply(masked, align_factors, k = k, threshold = threshold, rotation = rotation,
               probs = probs, reference = reference)
  ref <- al[[1]]$reference
  kk <- ncol(ref)
  fac <- colnames(ref)
  S <- min(vapply(fits, function(f) length(f$draws$m), 1L))

  # Each regional fit fixes its factors' residual variance at 1, a residual that
  # holds the other regions' genetic variance, so the regions' K are on
  # different scales. Put each on the scale of its own factor variance,
  # C_r = D_r^{-1/2} K_r D_r^{-1/2} with D_r = diag(K_r) + residual variance
  # (diag(C_r) = the region's factor h2), and add: with independent GReX the
  # regions' factor h2 add up to the pooled one. (Projecting each region's
  # trait-scale G on the reference loadings instead was tried and was more
  # biased when several regions carry signal.)
  K <- C <- array(0, c(S, kk, kk), dimnames = list(NULL, fac, fac))
  tot_any <- matrix(0, S, kk)
  Wl <- vector("list", nr)
  Vsum <- matrix(0, S, q)
  captured <- gvar <- numeric(nr)
  gene_draws <- vector("list", nr)
  for (r in seq_len(nr)) {
    rd <- region_factor_draws(fits[[r]], masked[[r]], al[[r]], S)
    K <- K + rd$K
    inv <- ifelse(rd$tot > 0, 1 / sqrt(rd$tot), 0)            # S x k
    for (s in seq_len(S)) C[s, , ] <- C[s, , ] + matrix(rd$K[s, , ], kk) * tcrossprod(inv[s, ])
    tot_any <- tot_any + rd$tot
    Vsum <- Vsum + rd$V
    Wl[[r]] <- rd$W
    captured[r] <- rd$captured
    gvar[r] <- rd$genetic_var
    # gene shares: B_jl^2 Sigma_jj over the region's own factor variance
    gene_draws[[r]] <- sweep(rd$gene, c(1, 3), inv^2, `*`)
  }
  V <- Vsum / nr
  h2 <- matrix(NA_real_, S, kk, dimnames = list(NULL, fac))
  rg <- array(NA_real_, c(S, kk, kk), dimnames = list(NULL, fac, fac))
  for (s in seq_len(S)) {
    Cs <- matrix(C[s, , ], kk)
    g <- diag(Cs)
    h2[s, ] <- ifelse(tot_any[s, ] > 0, g, NA_real_)
    sg <- sqrt(pmax(g, 0))
    R <- Cs / tcrossprod(sg)
    R[!(tcrossprod(sg) > 0)] <- NA
    rg[s, , ] <- pmin(pmax(R, -1), 1)
  }
  gene <- do.call(abind_genes, gene_draws)
  if (nr > 1L && anyDuplicated(dimnames(gene)[[2]])) {
    dimnames(gene)[[2]] <- unlist(lapply(seq_len(nr), function(r) {
      paste(names(fits)[r], fits[[r]]$gene_names, sep = ":")
    }))
  }

  ax <- genetic_axes(Wl, V, S, probs)
  dimnames(ax$summary$profile) <- list(traits, ax$summary$table$axis)
  ax$summary$table$traits <- top_traits(ax$summary$profile, n_top)

  qt <- function(x, p) if (all(is.na(x))) NA_real_ else stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  kmat <- function(A, fun, ...) {
    out <- apply(A, c(2, 3), fun, ...)
    out <- matrix(out, kk, kk, dimnames = list(fac, fac))
    out
  }
  defined <- kmat(rg, function(x) mean(!is.na(x)))
  rg_sum <- list(mean = kmat(rg, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)),
                 lower = kmat(rg, qt, p = probs[1]), upper = kmat(rg, qt, p = probs[2]),
                 prob_pos = kmat(rg, function(x) if (all(is.na(x))) NA_real_ else mean(x[!is.na(x)] > 0)),
                 defined = defined)
  for (nm in names(rg_sum)) diag(rg_sum[[nm]]) <- if (nm == "prob_pos") NA_real_ else 1
  h2_tab <- data.frame(factor = fac,
                       mean = colMeans(h2, na.rm = TRUE),
                       lower = apply(h2, 2, qt, p = probs[1]),
                       upper = apply(h2, 2, qt, p = probs[2]),
                       row.names = NULL)
  h2_tab$negligible <- h2_tab$mean < h2_rel_min * max(h2_tab$mean, na.rm = TRUE)
  gsum <- function(fun, ...) {
    out <- apply(gene, c(2, 3), fun, ...)
    matrix(out, dim(gene)[2], kk, dimnames = list(dimnames(gene)[[2]], fac))
  }
  ev_all <- pmax(eigen(Reduce(`+`, lapply(fits, mean_LL)) / nr, symmetric = TRUE,
                       only.values = TRUE)$values, 0)
  out <- list(
    factors = data.frame(factor = fac, share = colSums(ref^2) / sum(ev_all),
                         traits = top_traits(ref, n_top), row.names = NULL,
                         stringsAsFactors = FALSE),
    h2 = h2_tab, h2_rel_min = h2_rel_min, rg = rg_sum,
    genes = list(mean = gsum(mean), lower = gsum(qt, p = probs[1]), upper = gsum(qt, p = probs[2])),
    axes = ax$summary,
    captured = stats::setNames(captured, if (nr > 1L) names(fits) else NULL),
    genetic_var = stats::setNames(gvar, if (nr > 1L) names(fits) else NULL),
    reference = ref, k = kk, rotation = rotation, factors_rule = factors,
    n_regions = nr, region_names = if (is_region_list(fit)) names(fits),
    draws = list(h2 = h2, K = K, C = C, rg = rg, eigen = ax$eigen, axis_share = ax$share,
                 n_eff = ax$n_eff, genes = gene),
    probs = probs)
  structure(out, class = "fmgpt_factor_genetic")
}

# Posterior mean of Lambda Lambda' over the active columns (rotation invariant).
mean_LL <- function(fit) {
  L <- active_lambda_draws(fit)
  q <- dim(L)[2]
  LL <- matrix(0, q, q)
  for (s in seq_len(dim(L)[1])) LL <- LL + tcrossprod(matrix(L[s, , seq_len(fit$draws$m[s])], q))
  LL / dim(L)[1]
}

# A copy of the fit whose gene effects on factors without signal are zero
# (factors = "active"; see pip()).
mask_inactive_B <- function(fit, factors) {
  if (factors == "all" || inherits(fit, "fmgptvb")) return(fit)
  act <- active_factor_draws(fit)
  B <- fit$draws$B
  off <- !act & !is.na(B[, 1, ])
  if (any(off)) {
    for (s in which(rowSums(off) > 0)) B[s, , off[s, ]] <- 0
  }
  fit$draws$B <- B
  fit
}

# Per-draw quantities of one region at S draws (evenly thinned): the aligned
# genetic covariance K and total variance of the aligned factors, the latent
# variance V of the traits, the matrix W (q x p) with G = W W', the share of
# genetic variance the alignment keeps, and the gene contributions.
region_factor_draws <- function(fit, masked, al, S) {
  n <- length(fit$draws$m)
  idx <- if (n == S) seq_len(n) else round(seq(1, n, length.out = S))
  Sx <- grex_cov(fit)
  sxd <- diag(Sx)
  eS <- eigen(Sx, symmetric = TRUE)
  Sx_half <- eS$vectors %*% (sqrt(pmax(eS$values, 0)) * t(eS$vectors))
  L <- active_lambda_draws(fit)
  Ball <- active_lambda_draws(fit, fit$draws$B)
  Bm <- active_lambda_draws(fit, masked$draws$B)
  Ba <- al$draws$B
  Ra <- al$draws$resid_var
  sd <- fit$draws$latent_sd
  h2c <- fit$draws$communality
  p <- dim(Ba)[2]
  q <- dim(L)[2]
  k <- dim(Ba)[3]
  K <- array(NA_real_, c(S, k, k))
  tot <- matrix(NA_real_, S, k)
  V <- matrix(NA_real_, S, q)
  W <- array(NA_real_, c(S, q, p))
  gene <- array(NA_real_, c(S, p, k))
  tr_al <- tr_full <- 0
  for (i in seq_len(S)) {
    s <- idx[i]
    ms <- seq_len(fit$draws$m[s])
    Ls <- matrix(L[s, , ms], q)
    B_all <- matrix(Ball[s, , ms], p)
    B_act <- matrix(Bm[s, , ms], p)
    Bk <- matrix(Ba[s, , ], p)
    Kk <- crossprod(Bk, Sx %*% Bk)
    K[i, , ] <- Kk
    tot[i, ] <- diag(Kk) + Ra[s, ]
    K_all <- crossprod(B_all, Sx %*% B_all)
    v <- (1 - h2c[s, ]) * sd[s, ]^2
    V[i, ] <- rowSums((Ls %*% (K_all + diag(length(ms)))) * Ls) + v
    W[i, , ] <- Ls %*% crossprod(B_act, Sx_half)       # beta' Sigma^{1/2}
    gene[i, , ] <- Bk^2 * sxd
    tr_al <- tr_al + sum(diag(Kk))
    tr_full <- tr_full + sum(B_act * (Sx %*% B_act))
  }
  dimnames(gene) <- list(NULL, fit$gene_names, dimnames(Ba)[[3]])
  list(K = K, tot = tot, V = V, W = W, gene = gene,
       captured = if (tr_full > 0) tr_al / tr_full else NA_real_, genetic_var = tr_full / S)
}

abind_genes <- function(...) {
  parts <- list(...)
  S <- dim(parts[[1]])[1]
  k <- dim(parts[[1]])[3]
  p <- sum(vapply(parts, function(x) dim(x)[2], 1L))
  out <- array(NA_real_, c(S, p, k))
  at <- 0L
  for (x in parts) {
    j <- at + seq_len(dim(x)[2])
    out[, j, ] <- x
    at <- at + dim(x)[2]
  }
  dimnames(out) <- list(NULL, unlist(lapply(parts, function(x) dimnames(x)[[2]])), dimnames(parts[[1]])[[3]])
  out
}

# Spectrum of the standardized genetic covariance D^{-1/2} (sum_r G_r) D^{-1/2},
# G_r = W_r W_r', from the small Gram matrix of the stacked W, and the leading
# axes (trait profiles) of its posterior mean.
genetic_axes <- function(Wl, V, S, probs, n_store = 10L) {
  q <- ncol(V)
  eig <- matrix(0, S, n_store)
  n_eff <- numeric(S)
  M <- matrix(0, q, q)
  for (s in seq_len(S)) {
    Ws <- do.call(cbind, lapply(Wl, function(W) matrix(W[s, , ], q)))
    Ws <- Ws / sqrt(V[s, ])
    e <- if (ncol(Ws) <= q) {
      eigen(crossprod(Ws), symmetric = TRUE, only.values = TRUE)$values
    } else {
      eigen(tcrossprod(Ws), symmetric = TRUE, only.values = TRUE)$values
    }
    e <- pmax(e, 0)
    eig[s, ] <- c(e, rep(0, n_store))[seq_len(n_store)]
    n_eff[s] <- if (sum(e) > 0) sum(e)^2 / sum(e^2) else NA_real_
    M <- M + tcrossprod(Ws)
  }
  M <- M / S
  em <- eigen(M, symmetric = TRUE)
  tot <- rowSums(eig)
  share <- sweep(eig, 1, ifelse(tot > 0, tot, NA_real_), `/`)
  n_show <- max(1L, min(n_store, sum(em$values > 1e-3 * max(em$values, 1e-300))))
  ax <- paste0("A", seq_len(n_store))
  colnames(eig) <- colnames(share) <- ax
  prof <- em$vectors[, seq_len(n_show), drop = FALSE] %*% diag(sqrt(pmax(em$values[seq_len(n_show)], 0)), n_show)
  prof <- orient_reference(prof)
  tab <- data.frame(axis = ax[seq_len(n_show)],
                    mean = colMeans(eig)[seq_len(n_show)],
                    lower = apply(eig, 2, stats::quantile, probs[1], names = FALSE)[seq_len(n_show)],
                    upper = apply(eig, 2, stats::quantile, probs[2], names = FALSE)[seq_len(n_show)],
                    share = colMeans(share, na.rm = TRUE)[seq_len(n_show)],
                    row.names = NULL)
  list(summary = list(table = tab, n_eff = c(mean = mean(n_eff, na.rm = TRUE),
                                             stats::quantile(n_eff, probs, na.rm = TRUE)),
                      profile = prof),
       eigen = eig, share = share, n_eff = n_eff)
}

# "y3+, y7+, y1-": the n largest loadings of each column, with signs.
top_traits <- function(ref, n) {
  apply(ref, 2, function(x) {
    o <- order(-abs(x))[seq_len(min(n, length(x)))]
    paste0(rownames(ref)[o], ifelse(x[o] >= 0, "+", "-"), collapse = ", ")
  })
}

#' @export
print.fmgpt_factor_genetic <- function(x, digits = 2, ...) {
  pct <- 100 * diff(x$probs)
  cat(sprintf("FM-GPT genetic variance of the factors through GReX (%s; %d factors aligned by %s)\n",
              if (x$n_regions > 1L) sprintf("%d regions pooled", x$n_regions) else "one region",
              x$k, switch(x$rotation, match = "permutation and sign",
                         varimax_match = "per-draw varimax and matching", x$rotation)))
  cat(sprintf("Share of each factor's variance explained by GReX, h2 (mean [%g%% CI]):\n", pct))
  f <- sprintf(paste0("%.", digits + 1, "f"), 0)
  fmt <- paste0("%.", digits + 1, "f [%.", digits + 1, "f, %.", digits + 1, "f]")
  h <- x$h2
  print(data.frame(factor = h$factor,
                   h2 = ifelse(is.na(h$mean), "NA", sprintf(fmt, h$mean, h$lower, h$upper)),
                   loading_share = sprintf("%.0f%%", 100 * x$factors$share),
                   largest_loadings = x$factors$traits, check.names = FALSE),
        row.names = FALSE, right = FALSE)
  if (x$k > 1L) {
    cat("Genetic correlation of the factors (* = credible interval excludes 0; - = negligible h2):\n")
    M <- x$rg$mean
    star <- !is.na(x$rg$lower) & (x$rg$lower > 0 | x$rg$upper < 0)
    lab <- ifelse(is.na(M), "NA", sprintf(paste0("%.", digits, "f"), M))
    lab <- matrix(paste0(lab, ifelse(star, "*", " ")), nrow(M), dimnames = dimnames(M))
    neg <- x$h2$negligible
    lab[neg, ] <- "- "
    lab[, neg] <- "- "
    diag(lab) <- "1 "
    print(lab, quote = FALSE, right = TRUE)
  }
  G <- x$genes$mean
  keep <- apply(G, 1, max) >= 0.01 * max(G)
  if (any(keep)) {
    G <- G[keep, , drop = FALSE]
    G <- G[order(-apply(G, 1, max)), , drop = FALSE]
    cat("Share of each factor's variance explained by a gene alone (genes above 1% of the largest):\n")
    print(round(G, digits + 1))
  }
  a <- x$axes
  cat(sprintf("Genetic axes of the traits (no alignment needed): effective number %.2f [%.2f, %.2f]\n",
              a$n_eff[1], a$n_eff[2], a$n_eff[3]))
  print(data.frame(axis = a$table$axis, share = sprintf("%.0f%%", 100 * a$table$share),
                   largest_loadings = a$table$traits), row.names = FALSE, right = FALSE)
  # regions without genetic signal have a captured share of noise: skip them
  rel <- x$genetic_var / max(x$genetic_var, 1e-300)
  low <- which(x$captured < 0.9 & rel >= x$h2_rel_min)
  if (length(low)) {
    cat(sprintf("Note: the aligned factors keep only %s of the genetic variance%s; ",
                paste(sprintf("%.0f%%", 100 * x$captured[low]), collapse = ", "),
                if (x$n_regions > 1L) paste0(" of ", paste(names(x$captured)[low], collapse = ", ")) else ""),
        "the genes act partly on directions outside the reference factors.\n", sep = "")
  }
  invisible(x)
}

#' Plot the genetic variance and correlation of the factors through GReX
#'
#' Up to four panels from [factor_genetic()]: the share of each aligned
#' factor's variance explained by GReX (`"h2"`, mean and credible interval;
#' negligible factors in grey), the genetic correlation of the factors
#' (`"rg"`, stars: credible interval excludes 0), the share of each factor's
#' variance explained by single genes (`"genes"`) and the shares of the
#' genetic axes of the traits (`"axes"`, with credible intervals). Factor
#' labels on the h2 panel list each factor's largest loadings.
#'
#' @param x An `fmgpt` object, a list of them, or the output of
#'   [factor_genetic()].
#' @param which Panels: any of `"h2"`, `"rg"`, `"genes"`, `"axes"`.
#' @param genes Genes to show on the `"genes"` panel (default: those whose
#'   largest share is at least 1% of the overall largest, at most 20).
#' @param values Print the values in the heatmap cells.
#' @param ... Passed to [factor_genetic()] when `x` is a fit.
#' @return The [factor_genetic()] object, invisibly.
#' @export
plot_factor_genetic <- function(x, which = c("h2", "rg", "genes", "axes"), genes = NULL,
                                values = TRUE, ...) {
  fg <- if (inherits(x, "fmgpt_factor_genetic")) x else factor_genetic(x, ...)
  which <- match.arg(which, several.ok = TRUE)
  if (fg$k < 2L) which <- setdiff(which, "rg")
  old <- .fm_par(mfrow = c(1, length(which)), mar = c(5, 7, 3, 1))
  on.exit(graphics::par(old))
  for (w in which) {
    if (w == "h2") {
      h <- fg$h2
      y <- rev(seq_len(nrow(h)))
      lab <- paste0(h$factor, "\n", gsub(", ", " ", fg$factors$traits))
      graphics::plot(c(0, max(h$upper, 1e-6, na.rm = TRUE)), c(0.5, nrow(h) + 0.5), type = "n",
                     yaxt = "n", xlab = "share of factor variance", ylab = "", main = "factor h2 through GReX")
      graphics::axis(2, y, lab, tick = FALSE, cex.axis = 0.7)
      graphics::segments(h$lower, y, h$upper, y, col = .fm_col$muted, lwd = 2)
      graphics::points(h$mean, y, pch = 19, col = ifelse(h$negligible, .fm_col$other, .fm_col$factor))
    } else if (w == "rg") {
      M <- fg$rg$mean
      st <- !is.na(fg$rg$lower) & (fg$rg$lower > 0 | fg$rg$upper < 0)
      diag(st) <- FALSE
      neg <- fg$h2$negligible
      M[is.na(M)] <- 0
      .heat_panel(M, "factor genetic correlation", zlim = 1, star = st, values = values)
      mute <- outer(neg, neg, `|`)
      diag(mute) <- FALSE
      idx <- which(mute, arr.ind = TRUE)
      if (nrow(idx)) {
        n <- nrow(M)
        graphics::rect(idx[, 2] - 0.5, n + 1 - idx[, 1] - 0.5, idx[, 2] + 0.5, n + 1 - idx[, 1] + 0.5,
                       col = .fm_col$neutral, border = .fm_col$surface, lwd = 2)
        graphics::text(idx[, 2], n + 1 - idx[, 1], "-", col = .fm_col$muted, cex = 0.75)
      }
    } else if (w == "genes") {
      G <- fg$genes$mean
      if (is.null(genes)) {
        top <- apply(G, 1, max)
        g <- names(sort(top[top >= 0.01 * max(top)], decreasing = TRUE))
        g <- g[seq_len(min(20L, length(g)))]
      } else {
        g <- if (is.numeric(genes)) rownames(G)[genes] else genes
        bad <- setdiff(g, rownames(G))
        if (length(bad)) stop("Unknown genes: ", paste(bad, collapse = ", "), call. = FALSE)
      }
      .heat_panel(G[g, , drop = FALSE], "gene share of factor variance", values = values)
    } else {
      a <- fg$axes$table
      sh <- fg$draws$axis_share[, seq_len(nrow(a)), drop = FALSE]
      lo <- apply(sh, 2, stats::quantile, fg$probs[1], na.rm = TRUE)
      hi <- apply(sh, 2, stats::quantile, fg$probs[2], na.rm = TRUE)
      y <- rev(seq_len(nrow(a)))
      lab <- paste0(a$axis, "\n", gsub(", ", " ", a$traits))
      graphics::plot(c(0, 1), c(0.5, nrow(a) + 0.5), type = "n", yaxt = "n",
                     xlab = "share of genetic variance", ylab = "",
                     main = sprintf("genetic axes (n_eff %.1f)", fg$axes$n_eff[1]))
      graphics::axis(2, y, lab, tick = FALSE, cex.axis = 0.7)
      graphics::segments(lo, y, hi, y, col = .fm_col$muted, lwd = 2)
      graphics::points(a$share, y, pch = 19, col = .fm_col$series[1])
    }
  }
  invisible(fg)
}

#' @export
plot.fmgpt_factor_genetic <- function(x, ...) plot_factor_genetic(x, ...)
