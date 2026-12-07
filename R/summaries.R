#' Posterior inclusion probabilities of genes
#'
#' The gene-level PIP is the posterior probability of the omnibus alternative
#' \eqn{H_a: \bigcup_l \{\beta_{jl} \neq 0\}}, i.e. that gene \eqn{j} affects at
#' least one latent factor (Canida et al., 2026, Methods section 4). It is the
#' proportion of retained draws in which \eqn{I^{(\beta)}_j = 1} and
#' \eqn{U^{(\beta)}_{jl} = 1} for some active factor \eqn{l}: a factor that
#' carries signal, as defined by `factors`. The same definition is used by
#' [convergence()], [coinclusion()], [credible_sets()] and [plot_running_pip()].
#'
#' @param fit An `fmgpt` object, or a list of `fmgpt` objects (one per region),
#'   in which case the PIPs are concatenated. A list always means regions, never
#'   chains: to combine chains, fit them together with `n_chains` in [fmgpt()]
#'   (a list element can itself be such a multi-chain fit, whose chains are
#'   pooled).
#' @param by_factor If `TRUE`, return the \eqn{p \times m_{max}} matrix of
#'   \eqn{P(\beta_{jl} \neq 0 \mid data)}, averaging over the draws in which
#'   factor \eqn{l} exists. Factor labels can change when factors are added or
#'   dropped, so interpret this with the trace of `fit$draws$m` in mind. Labels
#'   are not comparable across chains, so for a multi-chain fit this warns and
#'   pools by label; use [align_factors()] instead.
#'   For a variational fit ([fmgptvb()]) the exact PIPs under the variational
#'   posterior are returned (`fit$pip`, `fit$pip_factor`), not their
#'   Monte Carlo estimates from the pseudo-draws.
#' @param factors Which factors count. `"active"` (default): only factors
#'   that carry signal, i.e. that the adaptation step would keep (at least
#'   `min_loadings` standardized loadings of at least `epsilon` under the MGP
#'   prior; that many nonzero loadings under spike-and-slab; the active columns
#'   under CUSP). With an adaptive number of factors the sampler usually
#'   carries a spare factor with negligible loadings, and a gene that acts only
#'   on it affects no phenotype; such draws are not counted. `"all"`: any
#'   factor in the draw (the definition of FMGPT 0.6.0 and earlier). Variational fits
#'   ([fmgptvb()]) always return their exact PIPs over all factors.
#' @return A named numeric vector (or matrix when `by_factor = TRUE`).
#' @export
pip <- function(fit, by_factor = FALSE, factors = c("active", "all")) {
  factors <- match.arg(factors)
  if (is.list(fit) && !inherits(fit, "fmgpt")) {
    return(unlist(lapply(fit, pip, by_factor = FALSE, factors = factors)))
  }
  stopifnot(inherits(fit, "fmgpt"))
  if (inherits(fit, "fmgptvb")) {
    return(if (by_factor) fit$pip_factor else fit$pip)  # exact under q, all factors
  }
  if (by_factor) {
    B <- fit$draws$B
    nz <- !is.na(B) & B != 0
    if (factors == "active") nz <- nz & active_mask(fit)
    if (n_chains_of(fit) > 1L) {
      warning("Factor labels are not comparable across chains; pip(by_factor = TRUE) pools them ",
              "by label. Use align_factors() for per-factor summaries.", call. = FALSE)
    }
    present <- apply(!is.na(B), c(2, 3), sum)
    out <- apply(nz, c(2, 3), sum) / present
    out[present == 0] <- NA
    return(out)
  }
  stats::setNames(colMeans(inclusion_draws(fit, factors)), fit$gene_names)
}

#' Bayesian false discovery rate threshold
#'
#' Finds the PIP cutoff that controls the Bayesian FDR
#' \eqn{BFDR(z) = \sum_j (1 - PIP_j) d_j(z) / \sum_j d_j(z)},
#' \eqn{d_j(z) = I\{1 - PIP_j < z\}}, at level `alpha` (Newton et al., 2004;
#' Canida et al., 2026, Methods section 4). Genes with `pips >= bfdr(pips, alpha)`
#' are declared putatively causal. Pool the PIPs of all regions before calling.
#'
#' The same rule selects any family of claims from their posterior
#' probabilities of being right: the largest set whose mean error probability
#' is at most `alpha`. Besides gene PIPs, `pips` can be `1 - lfsr` of
#' gene-by-trait claims ([trait_claims()] does this) or the probabilities of
#' pleiotropy claims ([pleiotropy()]). `bfdr_select()` returns the selection
#' directly.
#'
#' @param pips Numeric vector of gene PIPs, e.g. from [pip()], or other
#'   posterior probabilities of claims.
#' @param alpha Target BFDR level.
#' @return `bfdr()`: the probability threshold (1 if no claim can be selected;
#'   values above 1 never select anything). `bfdr_select()`: a logical vector,
#'   `pips >= bfdr(pips, alpha)`.
#' @examples
#' pips <- c(0.99, 0.95, 0.6, 0.2, 0.01)
#' thr <- bfdr(pips, 0.1)
#' pips >= thr
#' bfdr_select(pips, 0.1)
#' @export
bfdr <- function(pips, alpha = 0.1) {
  stopifnot(is.numeric(pips), all(pips >= 0 & pips <= 1, na.rm = TRUE))
  # the threshold is the k-th largest value itself (not 1 - (1 - value), which can
  # round above it and drop the boundary claim from pips >= threshold)
  o <- sort(pips, decreasing = TRUE)
  fdr <- cumsum(1 - o) / seq_along(o)
  k <- max(c(0, which(fdr <= alpha)))
  if (k == 0) return(1 + .Machine$double.eps)
  unname(o[k])
}

#' @rdname bfdr
#' @export
bfdr_select <- function(pips, alpha = 0.1) pips >= bfdr(pips, alpha)

#' Posterior summaries of the factor loadings
#'
#' Applies the post-hoc unit scaling of Canida et al. (2026) to every stored
#' draw: each loading column \eqn{\lambda_l} is divided by its Euclidean norm and
#' the corresponding column of \eqn{B} is multiplied by it, so
#' \eqn{\Lambda F^\top} is unchanged. Columns are sign-aligned with the last
#' draw, loadings smaller than `threshold` in absolute value are set to zero,
#' and the results are averaged over the draws in which each factor exists.
#' The chain itself is never modified. For multi-chain fits the factors of
#' different chains are matched only through the sign alignment, which is
#' unreliable, so this warns; use [align_factors()] instead.
#'
#' @param fit An `fmgpt` object.
#' @param unit_scale Normalize each loading column to unit length.
#' @param threshold Loadings below this absolute value (after scaling) are set
#'   to zero; use 0 to keep all.
#' @param m Number of leading factors to report (default: posterior median of m).
#' @return A list with `Lambda` (\eqn{q \times m}) and `B` (\eqn{p \times m})
#'   posterior means and `n_draws`, the number of draws each factor was present.
#' @export
fmgpt_loadings <- function(fit, unit_scale = TRUE, threshold = 0.1, m = NULL) {
  stopifnot(inherits(fit, "fmgpt"))
  if (n_chains_of(fit) > 1L) {
    warning("Factor labels are not comparable across chains; fmgpt_loadings() averages them by ",
            "label. Use align_factors() for multi-chain fits.", call. = FALSE)
  }
  L <- fit$draws$Lambda
  B <- fit$draws$B
  S <- dim(L)[1]
  if (is.null(m)) m <- max(1L, as.integer(round(stats::median(fit$draws$m))))
  m <- min(m, dim(L)[3])
  ref <- L[S, , seq_len(m), drop = FALSE][1, , ]
  ref <- matrix(ref, dim(L)[2], m)
  L_sum <- matrix(0, dim(L)[2], m)
  B_sum <- matrix(0, dim(B)[2], m)
  n <- integer(m)
  for (s in seq_len(S)) {
    for (l in seq_len(m)) {
      lam <- L[s, , l]
      if (anyNA(lam)) next
      bl <- B[s, , l]
      if (unit_scale) {
        nr <- sqrt(sum(lam^2))
        if (nr > 0) {
          lam <- lam / nr
          bl <- bl * nr
        }
      }
      if (!anyNA(ref[, l]) && sum(lam * ref[, l]) < 0) {
        lam <- -lam
        bl <- -bl
      }
      lam[abs(lam) < threshold] <- 0
      L_sum[, l] <- L_sum[, l] + lam
      B_sum[, l] <- B_sum[, l] + bl
      n[l] <- n[l] + 1L
    }
  }
  den <- rep(pmax(n, 1L), each = nrow(L_sum))
  Lm <- L_sum / den
  Bm <- B_sum / rep(pmax(n, 1L), each = nrow(B_sum))
  dimnames(Lm) <- list(fit$phenotype_names, paste0("factor", seq_len(m)))
  dimnames(Bm) <- list(fit$gene_names, paste0("factor", seq_len(m)))
  list(Lambda = Lm, B = Bm, n_draws = n)
}

#' @export
print.fmgpt <- function(x, ...) {
  S <- length(x$draws$m)
  cat("FM-GPT fit (", x$mode, " GReX mode)\n", sep = "")
  cat("  phenotypes:", length(x$response_types),
      paste0("(", paste(names(table(x$response_types)), table(x$response_types),
                        sep = ": ", collapse = ", "), ")"), "\n")
  nc <- n_chains_of(x)
  cat("  genes:", length(x$gene_names), "  retained draws:", S,
      if (nc > 1L) sprintf("(%d chains)", nc),
      "  runtime:", sprintf("%.1fs", x$settings$runtime), "\n")
  tab <- table(x$draws$m)
  if (is_spike_slab_fit(x)) {
    cat("  loading prior: spike-and-slab (MGP slab, ",
        switch(x$settings$rho_prior %||% "per_factor", hierarchical = "hierarchical",
               common = "common", "per-factor"), " rho",
        if (is_cusp_fit(x)) ", CUSP column inclusion", ")\n", sep = "")
  }
  cat("  number of factors (posterior):", paste(names(tab), tab, sep = ": ", collapse = ", "), "\n")
  p <- sort(pip(x), decreasing = TRUE)
  cat("  top gene PIPs:\n")
  print(round(utils::head(p, 5), 3))
  invisible(x)
}

#' Summarise an FM-GPT fit
#'
#' @param object An `fmgpt` object.
#' @param alpha BFDR level used to flag genes within this region. For genome-
#'   or phenome-wide control, pool PIPs across regions and use [bfdr()].
#' @param coverage,min_purity Settings of the gene credible sets, see
#'   [credible_sets()].
#' @param delta Minimum standardized effect size of the gene-by-trait claims
#'   behind the `traits` column (see [trait_claims()]).
#' @param max_lfsr Largest lfsr (for `traits_rule = "pip"`, largest
#'   `1 - pip`) of a listed trait; see [trait_claims()].
#' @param traits_rule Rule behind the `traits` column. `"lfsr"` (default):
#'   the claims selected by [trait_claims()] on \eqn{lfsr_\delta}, listed with
#'   their direction. `"pip"` (spike-and-slab fits only): the gene-by-trait
#'   pairs whose inclusion probability \eqn{P(\beta_{jk} \neq 0)} passes
#'   [bfdr()] at `alpha` (`trait_claims()$pip_selected`), without direction:
#'   the gene reaches the trait through at least one active path, whatever the
#'   size or sign of its net effect. In simulations the PIP rule had the same
#'   power as the lfsr rule but far more false claims (17% against 0.4% at
#'   `alpha = 0.1`), mostly zero or negligible effects of a gene on the
#'   traits of the axis it does not act on.
#' @param ... Unused.
#' @return An object of class `summary.fmgpt` with a gene table (PIP, BFDR
#'   selection and the credible set of each gene, if any; for selected genes,
#'   `traits` lists the traits the gene affects with its direction, e.g.
#'   `"afib+, bmi-"`: the gene-by-trait claims selected by [trait_claims()] at
#'   BFDR `alpha` and minimum effect `delta`, whose full table is kept in
#'   `trait_claims`;
#'   for multi-chain fits also the range of the chain PIPs and the
#'   `unstable` flag of [convergence()]), `credible_sets` (see
#'   [credible_sets()]; `NULL` for fits made before 0.5.0), `ppc` (counts of
#'   extreme posterior predictive p-values, for fits with `ppc = TRUE`; see
#'   [ppc()]), `n_chains`, the
#'   posterior distribution of the truncation level \eqn{m},
#'   and `factor_variance`, the eigenvalue shares of the posterior mean of
#'   \eqn{\Lambda\Lambda^\top}. The truncation level can exceed the number of
#'   factors carrying appreciable variance: a column is kept while at least
#'   `min_loadings` of its loadings (standardized by default, see the
#'   `truncation` argument of [fmgpt()]) reach `epsilon`, and the retained draws
#'   may mix over several values of \eqn{m}. `factor_variance` does not depend
#'   on the rotation or labelling of the factors, so it is the better guide to
#'   the effective number of factors.
#' @export
summary.fmgpt <- function(object, alpha = 0.1, coverage = 0.95, min_purity = 0.5,
                          delta = default_delta, traits_rule = c("lfsr", "pip"),
                          max_lfsr = default_max_lfsr, ...) {
  traits_rule <- match.arg(traits_rule)
  if (traits_rule == "pip" && !is_spike_slab_fit(object)) {
    stop("traits_rule = \"pip\" needs a fit with loading_prior = \"spike_slab\": ",
         "MGP loadings are never exactly zero, so there is no gene-by-trait PIP.", call. = FALSE)
  }
  p <- pip(object)
  thr <- bfdr(p, alpha)
  genes <- data.frame(gene = names(p), pip = p, selected = p >= thr, row.names = NULL)
  tc <- NULL
  if (!is.null(object$draws$latent_sd) && !anyNA(object$draws$latent_sd)) {
    tc <- trait_claims(object, alpha = alpha, delta = delta, max_lfsr = max_lfsr)
    sel <- if (traits_rule == "pip") tc$pip_selected else tc$selected
    genes$traits <- vapply(genes$gene, function(g) {
      x <- tc[tc$gene == g & sel, , drop = FALSE]
      if (!nrow(x)) return(if (g %in% tc$gene) "(none)" else "")
      if (traits_rule == "pip") return(paste(x$trait[order(-x$pip)], collapse = ", "))
      x <- x[order(x$lfsr), , drop = FALSE]
      paste0(x$trait, x$direction, collapse = ", ")
    }, "")
  }
  cs <- if (!is.null(object$grex_cor)) credible_sets(object, coverage, min_purity)
  if (!is.null(cs)) {
    genes$credible_set <- NA_character_
    for (nm in names(cs$members)) genes$credible_set[genes$gene %in% cs$members[[nm]]] <- nm
  }
  nc <- n_chains_of(object)
  if (nc > 1L) {
    gc <- gene_convergence(object, alpha)$table
    genes$chain_range <- gc$range[match(genes$gene, gc$gene)]
    genes$unstable <- gc$unstable[match(genes$gene, gc$gene)]
  }
  if (!is.null(genes$traits)) genes <- genes[c(setdiff(names(genes), "traits"), "traits")]
  ss <- if (is_spike_slab_fit(object)) loading_inclusion_summary(object)
  out <- list(genes = genes[order(-genes$pip), ], threshold = thr, alpha = alpha, n_chains = nc,
              credible_sets = cs, trait_claims = tc, delta = delta, traits_rule = traits_rule,
              max_lfsr = max_lfsr,
              m = table(object$draws$m), factor_variance = factor_variance(object),
              mode = object$mode, runtime = object$settings$runtime,
              variational = inherits(object, "fmgptvb"),
              loading_prior = object$settings$loading_prior %||% "mgp", spike_slab = ss)
  if (object$mode == "joint") out$pip_snp <- object$pip_snp
  if (!is.null(object$ppc) && nrow(object$ppc$cond_stats)) {
    pc <- ppc(object)
    out$ppc <- c(extreme = sum(pc$statistics$extreme), statistics = nrow(pc$statistics),
                 extreme_correlations = sum(pc$correlation$extreme), correlations = nrow(pc$correlation))
  }
  structure(out, class = "summary.fmgpt")
}

#' @export
print.summary.fmgpt <- function(x, ...) {
  cat("FM-GPT summary (", x$mode, " mode", if (isTRUE(x$n_chains > 1)) sprintf(", %d chains", x$n_chains),
      if (isTRUE(x$variational)) ", variational fit: effects from pseudo-draws of q", ")\n", sep = "")
  cat("Posterior of the truncation level m:\n")
  print(x$m)
  if (!is.null(x$spike_slab)) {
    ss <- x$spike_slab
    cat(sprintf("Spike-and-slab loadings: %.1f nonzero loadings per draw (95%% interval %g-%g)\n",
                ss$total["mean"], ss$total["lower"], ss$total["upper"]))
    cat("By factor label (labels can switch; see align_factors()):\n")
    print(ss$factors, row.names = FALSE, digits = 2)
    if (!is.null(ss$rho_mu)) {
      cat(sprintf("Hierarchical rho: common mean mu %.2f (95%% interval %.2f-%.2f), kappa = %g\n",
                  ss$rho_mu["mean"], ss$rho_mu["lower"], ss$rho_mu["upper"], ss$rho_kappa))
    }
    if (!is.null(ss$n_active)) {
      cat("Column-level inclusion (CUSP): posterior of the number of active factors\n")
      cat("(loading counts above are of active factors; m includes inactive ones):\n")
      print(ss$n_active)
    }
  }
  fv <- utils::head(x$factor_variance, 6)
  cat("Share of loading variance by eigen-direction of E[Lambda Lambda']:",
      paste(sprintf("%.2f", fv), collapse = " "), "\n")
  cat(sprintf("\nGenes (BFDR %.2f threshold on PIP = %.3f):\n", x$alpha, x$threshold))
  print(x$genes, row.names = FALSE, digits = 3)
  if (!is.null(x$trait_claims) && identical(x$traits_rule, "pip")) {
    cat(sprintf(paste0("traits: gene x trait inclusion probabilities P(beta != 0) selected at BFDR %.2f ",
                       "over the pairs of the selected genes; no direction or minimum size ",
                       "(see trait_claims(); the default lfsr rule makes fewer false claims)\n"),
                x$alpha))
  } else if (!is.null(x$trait_claims)) {
    cat(sprintf(paste0("traits: effects of at least %g latent SD per SD of GReX, selected at BFDR %.2f ",
                       "over the gene x trait claims of the selected genes, each with lfsr <= %g ",
                       "(see trait_claims())\n"),
                x$delta, x$alpha, x$max_lfsr %||% 1))
  }
  if (!is.null(x$credible_sets)) {
    cat("\n")
    print(x$credible_sets)
  }
  if (!is.null(x$ppc)) {
    cat(sprintf("Posterior predictive checks: %d of %d statistics and %d of %d trait correlations extreme (see ppc())\n",
                x$ppc[["extreme"]], x$ppc[["statistics"]], x$ppc[["extreme_correlations"]],
                x$ppc[["correlations"]]))
  }
  if (isTRUE(x$n_chains > 1)) {
    nu <- sum(x$genes$unstable)
    cat(sprintf("Unstable genes (chain PIPs on both sides of the threshold): %d%s\n", nu,
                if (nu) paste0(" (", paste(x$genes$gene[x$genes$unstable], collapse = ", "), ")") else ""))
  }
  invisible(x)
}

# Spike-and-slab: posterior number of nonzero loadings (total per draw, and
# per factor label while the factor exists) and the inclusion probabilities rho.
loading_inclusion_summary <- function(fit) {
  L <- active_lambda_draws(fit)
  nz <- apply(!is.na(L) & L != 0, c(1, 3), sum)
  nz <- matrix(nz, dim(L)[1])
  present <- matrix(!is.na(L[, 1, ]), dim(L)[1])
  tot <- rowSums(nz)
  keep <- which(colMeans(present) > 0)
  rho <- fit$draws$rho
  fac <- data.frame(factor = keep, present = colMeans(present)[keep],
                    nonzero = vapply(keep, function(l) mean(nz[present[, l], l]), 0),
                    rho = if (!is.null(rho)) vapply(keep, function(l) mean(rho[present[, l], l]), 0) else NA)
  qs <- stats::quantile(tot, c(0.025, 0.975), names = FALSE)
  out <- list(total = c(mean = mean(tot), lower = qs[1], upper = qs[2]), factors = fac)
  mu <- fit$draws$rho_mu
  if (!is.null(mu) && !anyNA(mu)) {
    qm <- stats::quantile(mu, c(0.025, 0.975), names = FALSE)
    out$rho_mu <- c(mean = mean(mu), lower = qm[1], upper = qm[2])
    out$rho_kappa <- fit$settings$priors$rho_kappa %||% length(fit$phenotype_names)
  }
  if (!is.null(fit$draws$n_active)) out$n_active <- table(fit$draws$n_active)
  out
}

# Eigenvalue shares of the posterior mean of Lambda Lambda' (rotation invariant).
factor_variance <- function(fit) {
  L <- fit$draws$Lambda
  q <- dim(L)[2]
  LL <- matrix(0, q, q)
  for (s in seq_len(dim(L)[1])) {
    l <- L[s, , ]
    l <- matrix(l, q)[, colSums(is.na(matrix(l, q))) == 0, drop = FALSE]
    LL <- LL + tcrossprod(l)
  }
  ev <- pmax(eigen(LL / dim(L)[1], symmetric = TRUE, only.values = TRUE)$values, 0)
  ev / sum(ev)
}

#' Gene-by-phenotype effects
#'
#' Summarises \eqn{B\Lambda^\top}, the effect of each gene's GReX on each
#' phenotype's linear predictor, transmitted through the latent factors. Unlike
#' \eqn{B} and \eqn{\Lambda} separately, this product does not depend on the
#' sign, order or rotation of the factors, so it can be compared directly
#' across fits or with a simulation truth.
#'
#' Scales: with `scale = "latent"` (default) GReX are standardized (plug-in
#' mode) or on the standardized-genotype scale (joint mode); continuous
#' phenotypes are standardized; binary and count phenotypes are on the logit
#' scale. With `scale = "standardized"` every draw of an effect is divided by
#' the trait's latent standard deviation in that draw,
#' \eqn{\beta^*_{jk} = \beta_{jk} / \sqrt{Var(\theta_k) + v_k}}, where
#' \eqn{v_k} is \eqn{\tau_k^2} (continuous), \eqn{\pi^2/3} (binary) or the
#' trigamma term of a count trait (the denominator of the standardized
#' loadings, see `truncation` in [fmgpt()]). \eqn{\beta^*} is the change in
#' the trait's latent variable, in standard deviations, per standard deviation
#' of GReX, so it is comparable across trait types and does not depend on the
#' units of a continuous trait. Covariates are not included in the effects.
#'
#' Sign probabilities: `prob_pos` \eqn{= P(\beta_{jk} > \delta)}, `prob_neg`
#' \eqn{= P(\beta_{jk} < -\delta)} and the local false sign rate
#' `lfsr` \eqn{= 1 - \max(}`prob_pos`, `prob_neg`\eqn{)}, on the chosen
#' scale. With `delta = 0` this is the usual lfsr (Stephens, 2017); draws in
#' which the gene is excluded give an exact 0, which counts against both
#' signs, so `lfsr` is at least \eqn{1 - PIP_j}. A positive `delta` asks for
#' an effect of at least `delta` in the claimed direction. Under the default
#' loading prior no loading is exactly zero, so every gene on a factor has a
#' small, confidently signed effect on every trait that factor touches; `delta`
#' keeps those out of the claims (see [trait_claims()]).
#'
#' @param fit An `fmgpt` object.
#' @param probs Quantiles for the credible interval.
#' @param delta Minimum effect size for `prob_pos`, `prob_neg` and `lfsr`, on
#'   the scale given by `scale`. The default 0 gives the plain lfsr.
#' @param scale `"latent"` (default) or `"standardized"`, see Details. The
#'   standardized scale needs `fit$draws$latent_sd`, stored by FMGPT 0.6.0 and
#'   later.
#' Spike-and-slab fits (`loading_prior = "spike_slab"`) also get `pip`, the
#' gene-by-trait inclusion probability
#' \eqn{P(\beta_{jk} \neq 0) = P(\exists l: B_{jl} \neq 0, \lambda_{kl} \neq 0)}:
#' the probability that at least one gene -> factor -> trait path is active.
#' It needs no alignment of the factors. It says nothing about the size or
#' sign of the effect: paths through two factors can cancel.
#'
#' @return A list of \eqn{p \times q} matrices (genes in rows, phenotypes in
#'   columns): `mean`, `lower`, `upper`, `prob_pos`, `prob_neg`, `lfsr` and,
#'   for spike-and-slab fits, `pip`.
#' @references Stephens M (2017). False discovery rates: a new deal.
#'   Biostatistics 18(2), 275-294.
#' @seealso [trait_claims()], [pleiotropy()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' round(gene_trait_effects(fit)$mean, 2)
#' round(gene_trait_effects(fit, delta = 0.05, scale = "standardized")$lfsr, 2)
#' @export
gene_trait_effects <- function(fit, probs = c(0.025, 0.975), delta = 0,
                               scale = c("latent", "standardized")) {
  stopifnot(inherits(fit, "fmgpt"))
  scale <- match.arg(scale)
  check_delta(delta)
  draws <- effect_draws(fit, scale)
  dn <- list(fit$gene_names, fit$phenotype_names)
  out <- list(mean = apply(draws, c(2, 3), mean),
              lower = apply(draws, c(2, 3), stats::quantile, probs[1]),
              upper = apply(draws, c(2, 3), stats::quantile, probs[2]))
  out <- c(out, sign_probs(draws, delta))
  if (is_spike_slab_fit(fit)) out$pip <- gene_trait_pip(fit)
  lapply(out, function(x) { x <- matrix(x, length(dn[[1]])); dimnames(x) <- dn; x })
}

# Loading draws with the columns of inactive factors (column_prior = "cusp")
# set to zero: inclusion probabilities count active columns only.
active_lambda_draws <- function(fit, L = fit$draws$Lambda) {
  act <- fit$draws$active
  if (is.null(act)) return(L)
  off <- !is.na(act) & !act
  if (any(off)) {
    for (s in which(rowSums(off) > 0)) L[s, , off[s, ]] <- 0
  }
  L
}

# P(beta_jk != 0): share of draws with an active path gene j -> factor -> trait k.
gene_trait_pip <- function(fit) {
  B <- fit$draws$B
  L <- active_lambda_draws(fit)
  p <- dim(B)[2]
  q <- dim(L)[2]
  out <- matrix(0, p, q)
  for (s in seq_len(dim(B)[1])) {
    ms <- seq_len(fit$draws$m[s])
    out <- out + (tcrossprod(matrix(B[s, , ms] != 0, p), matrix(L[s, , ms] != 0, q)) > 0)
  }
  out / dim(B)[1]
}

# S x p x q draws of B Lambda', on the latent scale or divided by each trait's
# latent SD in the same draw (beta*).
effect_draws <- function(fit, scale = "latent") {
  draws <- gte_array(fit)
  if (scale == "standardized") draws <- sweep(draws, c(1, 3), latent_sd_draws(fit), `/`)
  draws
}

latent_sd_draws <- function(fit) {
  sd <- fit$draws$latent_sd
  if (is.null(sd) || anyNA(sd)) {
    stop("This fit has no (or incomplete) latent SD draws (`draws$latent_sd`, stored since ",
         "FMGPT 0.6.0), so effects cannot be put on the standardized scale. Refit with the ",
         "current version, or use scale = \"latent\" (delta is then on the latent scale).",
         call. = FALSE)
  }
  sd
}

# prob_pos, prob_neg and lfsr (p x q) from S x p x q draws.
sign_probs <- function(draws, delta) {
  pp <- colMeans(draws > delta, dims = 1)
  pn <- colMeans(draws < -delta, dims = 1)
  list(prob_pos = pp, prob_neg = pn, lfsr = 1 - pmax(pp, pn))
}

check_max_lfsr <- function(max_lfsr) {
  if (!is.numeric(max_lfsr) || length(max_lfsr) != 1L || is.na(max_lfsr) || max_lfsr <= 0 || max_lfsr > 1) {
    stop("`max_lfsr` must be a single number in (0, 1].", call. = FALSE)
  }
  invisible(TRUE)
}

check_delta <- function(delta) {
  if (!is.numeric(delta) || length(delta) != 1L || is.na(delta) || delta < 0) {
    stop("`delta` must be a single non-negative number.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Covariate-by-phenotype effects
#'
#' Summarises the effect of each covariate on each phenotype's linear
#' predictor. With `covariate_level = "factor"` this is \eqn{\alpha\Lambda^\top}
#' (transmitted through the factors, rotation invariant); with
#' `covariate_level = "trait"` it is the direct trait-level coefficient.
#' Covariates are standardized internally, so effects are per standard
#' deviation of the covariate; phenotype scales are as in
#' [gene_trait_effects()].
#'
#' @param fit An `fmgpt` object fitted with `covariates`.
#' @param probs Quantiles for the credible interval.
#' @return A list with `mean`, `lower` and `upper`, each a \eqn{d \times q}
#'   matrix (covariates in rows, phenotypes in columns).
#' @export
covariate_trait_effects <- function(fit, probs = c(0.025, 0.975)) {
  stopifnot(inherits(fit, "fmgpt"))
  A <- fit$draws$alpha
  if (is.null(A)) stop("This fit has no covariates.", call. = FALSE)
  L <- fit$draws$Lambda
  S <- dim(L)[1]
  q <- dim(L)[2]
  factor_level <- identical(fit$covariate_level, "factor")
  d <- if (factor_level) dim(A)[2] else dim(A)[3]
  draws <- array(NA_real_, c(S, d, q))
  for (s in seq_len(S)) {
    if (factor_level) {
      m <- fit$draws$m[s]
      draws[s, , ] <- matrix(A[s, , seq_len(m)], d, m) %*% t(matrix(L[s, , seq_len(m)], q, m))
    } else {
      draws[s, , ] <- t(matrix(A[s, , ], q, d))
    }
  }
  dn <- list(fit$covariate_names %||% paste0("cov", seq_len(d)), fit$phenotype_names)
  out <- list(mean = apply(draws, c(2, 3), mean),
              lower = apply(draws, c(2, 3), stats::quantile, probs[1]),
              upper = apply(draws, c(2, 3), stats::quantile, probs[2]))
  lapply(out, function(x) { x <- matrix(x, d, q); dimnames(x) <- dn; x })
}
