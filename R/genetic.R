# Regional genetic variance and genetic correlation between traits, carried
# by the GReX of the genes in a region (or several regions).

#' Genetic variance and genetic correlation of the traits through GReX
#'
#' Splits each trait's latent covariance into the part carried by the GReX of
#' the region's genes and the rest, and summarises the genetic correlation
#' between traits that the region induces. For each posterior draw, with
#' \eqn{\beta = B\Lambda^\top} (\eqn{p \times q}, the gene-by-trait effects)
#' and \eqn{\Sigma_x} the covariance of the GReX:
#' \deqn{G = \beta^\top \Sigma_x \beta \quad \textrm{(genetic covariance of the latent traits)}}
#' \deqn{T = G + \Lambda\Lambda^\top \quad \textrm{(covariance carried by the factors)}}
#' \deqn{V_k = T_{kk} + v_k \quad \textrm{(latent variance of trait } k\textrm{, covariate-adjusted)}}
#' where \eqn{v_k} is the residual variance on the latent scale
#' (\eqn{\tau^2_k} for continuous traits, \eqn{\pi^2/3} for binary traits; see
#' `truncation` in [fmgpt()]). Then
#'
#' * `h2`: \eqn{h^2_{k} = G_{kk}/V_k}, the share of trait \eqn{k}'s latent
#'   variance explained by the region's GReX (a regional, expression-mediated
#'   heritability on the latent scale);
#' * `rg`: \eqn{r_{g,kk'} = G_{kk'}/\sqrt{G_{kk}G_{k'k'}}}, the genetic
#'   correlation of traits \eqn{k} and \eqn{k'} through the region's GReX;
#' * `latent_cor`: \eqn{T_{kk'}/\sqrt{V_k V_{k'}}}, the (covariate-adjusted)
#'   latent correlation of the traits, for comparison;
#' * `h2_gene` (one region only): \eqn{\beta_{jk}^2 \Sigma_{x,jj}/V_k}, the
#'   share of trait \eqn{k}'s latent variance explained by gene \eqn{j} alone
#'   (these do not add up to `h2` when GReX are correlated).
#'
#' All are invariant to rotations of the factors, so no alignment is needed,
#' and multi-chain fits are pooled. \eqn{r_g} is defined only in draws in
#' which both traits have nonzero genetic variance; its summaries use those
#' draws, and `rg$defined` gives their share.
#'
#' **Interpretation.** \eqn{G} has rank at most the number of genes in the
#' model at a draw. With one causal gene \eqn{r_g = \pm 1} in every draw:
#' it then only says whether the gene moves the two traits in the same
#' direction (as [trait_claims()] does). Genetic correlations become
#' informative when several genes (or regions) act on the traits through
#' different factors. Pass a list of fits (one per region, the same traits)
#' to pool regions: their genetic covariances are added draw by draw (the
#' regions are assumed to have uncorrelated GReX, as for loci far apart), and
#' \eqn{V_k} is averaged over regions. The draws of the regions are paired
#' after thinning each fit to the smallest number of draws; the fits are
#' independent, so the pairs are draws from the joint posterior.
#'
#' The genetic correlations of a trait whose regional genetic variance is
#' negligible are not interpretable: under the default MGP prior its loadings
#' are small but never exactly zero, so \eqn{r_g} is defined but driven by
#' noise (in simulations its credible intervals nearly always covered 0).
#' Traits whose posterior mean \eqn{h^2_k} is below `h2_rel_min` times the
#' largest are flagged in `h2$negligible`, and [plot_genetic_cor()] and
#' `print()` grey out their correlations.
#'
#' In joint mode \eqn{\Sigma_x} is the covariance of the GReX at the
#' posterior-mean weights (`fit$X_hat`), not redrawn with the weights.
#'
#' @param fit An `fmgpt` object, or a list of them (one per region, fitted to
#'   the same phenotypes).
#' @param probs Quantiles for the credible intervals.
#' @param h2_rel_min Traits whose posterior mean \eqn{h^2} is below this share
#'   of the largest one are flagged as negligible (default 0.05; in
#'   simulations this flagged 98% of traits without regional genetic variance
#'   and 0.6% of those with it, whose true \eqn{h^2} was below 0.005).
#' @return An object of class `fmgpt_genetic_cor`: `h2` (data frame with one
#'   row per trait: `trait`, `type`, `mean`, `lower`, `upper`, `negligible`); `rg` and
#'   `latent_cor` (lists of \eqn{q \times q} matrices `mean`, `lower`,
#'   `upper`, and for `rg` also `prob_pos`, the posterior probability of a
#'   positive genetic correlation, and `defined`); `h2_gene` (one region,
#'   \eqn{p \times q} posterior means); the `draws` (`h2`, \eqn{S \times q};
#'   `G`, `rg` and `latent_cor`, \eqn{S \times q \times q}); `n_regions`;
#'   `probs`.
#' @seealso [plot_genetic_cor()], [gene_trait_effects()], [trait_claims()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 2, n_causal_per_region = 2)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' gc <- genetic_cor(fit)
#' gc
#' @export
genetic_cor <- function(fit, probs = c(0.025, 0.975), h2_rel_min = 0.05) {
  fits <- as_region_list(fit)
  traits <- fits[[1]]$phenotype_names
  for (f in fits) {
    if (!identical(f$phenotype_names, traits)) {
      stop("All fits must have the same phenotypes (in the same order).", call. = FALSE)
    }
    latent_sd_draws(f)  # informative error for fits made before 0.6.0
  }
  q <- length(traits)
  S <- min(vapply(fits, function(f) length(f$draws$m), 1L))
  G <- array(0, c(S, q, q))
  Vsum <- matrix(0, S, q)
  Tsum <- array(0, c(S, q, q))
  per_region <- lapply(fits, function(f) region_cov_draws(f, S))
  for (r in per_region) {
    G <- G + r$G
    Tsum <- Tsum + r$T
    Vsum <- Vsum + r$V
  }
  nr <- length(fits)
  V <- Vsum / nr
  Tm <- Tsum / nr
  h2 <- matrix(NA_real_, S, q, dimnames = list(NULL, traits))
  rg <- lc <- array(NA_real_, c(S, q, q), dimnames = list(NULL, traits, traits))
  for (s in seq_len(S)) {
    g <- diag(G[s, , ])
    h2[s, ] <- g / V[s, ]
    sg <- sqrt(pmax(g, 0))
    R <- G[s, , ] / tcrossprod(sg)
    R[!(tcrossprod(sg) > 0)] <- NA
    rg[s, , ] <- pmin(pmax(R, -1), 1)
    lc[s, , ] <- Tm[s, , ] / sqrt(tcrossprod(V[s, ]))
    diag(lc[s, , ]) <- 1
  }
  q_mat <- function(A, p, na.rm = FALSE) {
    out <- apply(A, c(2, 3), function(x) {
      x <- x[!is.na(x)]
      if (!length(x)) NA_real_ else stats::quantile(x, p, names = FALSE)
    })
    dimnames(out) <- list(traits, traits)
    out
  }
  m_mat <- function(A) {
    out <- apply(A, c(2, 3), function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
    dimnames(out) <- list(traits, traits)
    out
  }
  defined <- apply(!is.na(rg), c(2, 3), mean)
  prob_pos <- apply(rg, c(2, 3), function(x) if (all(is.na(x))) NA_real_ else mean(x[!is.na(x)] > 0))
  dimnames(defined) <- dimnames(prob_pos) <- list(traits, traits)
  out <- list(
    h2 = data.frame(trait = traits, type = fits[[1]]$response_types,
                    mean = colMeans(h2),
                    lower = apply(h2, 2, stats::quantile, probs[1], names = FALSE),
                    upper = apply(h2, 2, stats::quantile, probs[2], names = FALSE),
                    row.names = NULL, stringsAsFactors = FALSE),
    h2_rel_min = h2_rel_min,
    rg = list(mean = m_mat(rg), lower = q_mat(rg, probs[1]), upper = q_mat(rg, probs[2]),
              prob_pos = prob_pos, defined = defined),
    latent_cor = list(mean = m_mat(lc), lower = q_mat(lc, probs[1]), upper = q_mat(lc, probs[2])),
    draws = list(h2 = h2, G = G, rg = rg, latent_cor = lc),
    n_regions = nr, region_names = if (is_region_list(fit)) names(fits), probs = probs)
  out$h2$negligible <- out$h2$mean < h2_rel_min * max(out$h2$mean)
  if (nr == 1L) out$h2_gene <- per_region[[1]]$h2_gene
  structure(out, class = "fmgpt_genetic_cor")
}

# Per-draw genetic covariance G, factor covariance T and adjusted latent
# variance V of one fit, at S draws (evenly thinned when the fit has more).
region_cov_draws <- function(fit, S) {
  n <- length(fit$draws$m)
  idx <- if (n == S) seq_len(n) else unique(round(seq(1, n, length.out = S)))
  if (length(idx) != S) idx <- round(seq(1, n, length.out = S))
  Sx <- grex_cov(fit)
  L <- fit$draws$Lambda
  B <- fit$draws$B
  sd <- fit$draws$latent_sd
  h2c <- fit$draws$communality
  p <- dim(B)[2]
  q <- dim(L)[2]
  G <- Tt <- array(NA_real_, c(S, q, q))
  V <- matrix(NA_real_, S, q)
  h2g <- matrix(0, p, q)
  sxd <- diag(Sx)
  for (i in seq_len(S)) {
    s <- idx[i]
    ms <- seq_len(fit$draws$m[s])
    Ls <- matrix(L[s, , ms], q)
    beta <- matrix(B[s, , ms], p) %*% t(Ls)        # p x q
    g <- crossprod(beta, Sx %*% beta)
    tt <- g + tcrossprod(Ls)
    v <- (1 - h2c[s, ]) * sd[s, ]^2                 # latent residual variance v_k
    G[i, , ] <- g
    Tt[i, , ] <- tt
    V[i, ] <- diag(tt) + v
    h2g <- h2g + sweep(beta^2 * sxd, 2, V[i, ], `/`)
  }
  h2g <- h2g / S
  dimnames(h2g) <- list(fit$gene_names, fit$phenotype_names)
  list(G = G, T = Tt, V = V, h2_gene = h2g)
}

# Covariance of the GReX on the model's scale: the internally standardized
# X_hat (plug-in; its correlation) or Z_gwas Gamma at the posterior-mean
# weights (joint).
grex_cov <- function(fit) {
  if (identical(fit$mode, "joint") && !is.null(fit$X_hat)) {
    X <- fit$X_hat
    return(crossprod(sweep(X, 2, colMeans(X))) / nrow(X))
  }
  fit$grex_cor
}

#' @export
print.fmgpt_genetic_cor <- function(x, digits = 2, ...) {
  cat(sprintf("FM-GPT genetic variance and correlation through GReX (%s)\n",
              if (x$n_regions > 1L) sprintf("%d regions pooled", x$n_regions) else "one region"))
  cat(sprintf("Share of latent variance explained by GReX, h2 (mean [%g%% CI]):\n", 100 * diff(x$probs)))
  h <- x$h2
  print(data.frame(trait = h$trait, h2 = sprintf(paste0("%.", digits + 1, "f [%.", digits + 1, "f, %.",
                                                         digits + 1, "f]"), h$mean, h$lower, h$upper)),
        row.names = FALSE, right = FALSE)
  cat("Genetic correlation r_g (* = credible interval excludes 0; . = defined in < 50% of draws;\n",
      "- = a trait with negligible h2):\n", sep = "")
  M <- x$rg$mean
  star <- !is.na(x$rg$lower) & (x$rg$lower > 0 | x$rg$upper < 0)
  lab <- ifelse(is.na(M), "NA", sprintf(paste0("%.", digits, "f"), M))
  lab <- paste0(lab, ifelse(star, "*", ifelse(x$rg$defined < 0.5, ".", " ")))
  lab <- matrix(lab, nrow(M), dimnames = dimnames(M))
  neg <- x$h2$negligible
  lab[neg, ] <- "- "
  lab[, neg] <- "- "
  diag(lab) <- "1 "
  print(lab, quote = FALSE, right = TRUE)
  if (any(neg)) {
    cat(sprintf("Negligible h2 (below %g of the largest): %s\n", x$h2_rel_min,
                paste(x$h2$trait[neg], collapse = ", ")))
  }
  invisible(x)
}

#' Plot the genetic correlation of the traits through GReX
#'
#' Two heatmaps: the posterior mean genetic correlation \eqn{r_g} of
#' [genetic_cor()] and the latent correlation of the traits, side by side
#' (stars: credible interval excludes 0), with the share of each trait's
#' latent variance explained by GReX (`h2`, posterior mean and credible
#' interval). Correlations of traits with negligible \eqn{h^2} (see
#' `h2_rel_min` in [genetic_cor()]) are greyed out, and their \eqn{h^2}
#' points drawn in grey.
#'
#' @param x An `fmgpt` object, a list of them, or the output of
#'   [genetic_cor()].
#' @param traits Phenotypes to show (names or indices; default all).
#' @param which Panels: any of `"rg"`, `"latent_cor"`, `"h2"`.
#' @param values Print the values in the cells.
#' @param ... Passed to [genetic_cor()] when `x` is a fit.
#' @return The [genetic_cor()] object, invisibly.
#' @export
plot_genetic_cor <- function(x, traits = NULL, which = c("rg", "latent_cor", "h2"),
                             values = TRUE, ...) {
  gc <- if (inherits(x, "fmgpt_genetic_cor")) x else genetic_cor(x, ...)
  which <- match.arg(which, several.ok = TRUE)
  tr <- gc$h2$trait
  if (!is.null(traits)) {
    if (is.numeric(traits)) traits <- tr[traits]
    bad <- setdiff(traits, tr)
    if (length(bad)) stop("Unknown phenotypes: ", paste(bad, collapse = ", "), call. = FALSE)
    tr <- traits
  }
  old <- .fm_par(mfrow = c(1, length(which)), mar = c(5, 6, 3, 1))
  on.exit(graphics::par(old))
  sig <- function(l) !is.na(l$lower) & (l$lower > 0 | l$upper < 0)
  for (w in which) {
    if (w == "h2") {
      h <- gc$h2[match(tr, gc$h2$trait), ]
      y <- rev(seq_along(tr))
      graphics::plot(c(0, max(h$upper, 1e-6)), c(0.5, length(tr) + 0.5), type = "n", yaxt = "n",
                     xlab = "share of latent variance", ylab = "", main = "h2 through GReX")
      graphics::axis(2, y, tr, tick = FALSE, cex.axis = 0.85)
      graphics::segments(h$lower, y, h$upper, y, col = .fm_col$muted, lwd = 2)
      graphics::points(h$mean, y, pch = 19,
                       col = ifelse(h$negligible, .fm_col$other, .fm_col$series[1]))
      next
    }
    l <- gc[[w]]
    M <- l$mean[tr, tr, drop = FALSE]
    st <- sig(l)[tr, tr, drop = FALSE]
    diag(st) <- FALSE
    M[is.na(M)] <- 0
    .heat_panel(M, if (w == "rg") "genetic correlation (GReX)" else "latent correlation",
                zlim = 1, star = st, values = values)
    if (w == "rg") {
      # grey out the correlations of traits with negligible regional h2
      neg <- gc$h2$negligible[match(tr, gc$h2$trait)]
      n <- length(tr)
      mute <- outer(neg, neg, `|`)
      diag(mute) <- FALSE
      idx <- which(mute, arr.ind = TRUE)
      if (nrow(idx)) {
        x0 <- idx[, 2]
        y0 <- n + 1 - idx[, 1]
        graphics::rect(x0 - 0.5, y0 - 0.5, x0 + 0.5, y0 + 0.5, col = .fm_col$neutral,
                       border = .fm_col$surface, lwd = 2)
        graphics::text(x0, y0, "-", col = .fm_col$muted, cex = 0.75)
      }
    }
  }
  invisible(gc)
}

#' @export
plot.fmgpt_genetic_cor <- function(x, ...) plot_genetic_cor(x, ...)
