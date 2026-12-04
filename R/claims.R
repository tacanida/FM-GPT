# Gene-by-trait claims (lfsr with a minimum effect size) and pleiotropy claims.

# Default minimum effect size on the standardized scale (latent SD of the trait
# per SD of GReX), chosen from the verification simulation of FMGPT 0.6.0.
default_delta <- 0.05

# Default cap on the lfsr of a selected claim (see trait_claims()).
default_max_lfsr <- 0.5

#' Which traits does each gene affect?
#'
#' Turns the posterior draws of the gene-by-trait effects
#' \eqn{\beta_{jk} = (B\Lambda^\top)_{jk}} into claims "gene \eqn{j} changes
#' trait \eqn{k} by at least `delta` in direction +/-", each with its error
#' probability, the local false sign rate
#' \eqn{lfsr_\delta = 1 - \max\{P(\beta^*_{jk} > \delta), P(\beta^*_{jk} < -\delta)\}}
#' (see [gene_trait_effects()]), and selects a set of claims with Bayesian
#' FDR at most `alpha`.
#'
#' By default the family is hierarchical: genes are first selected by
#' [bfdr()] on their PIPs at level `alpha` (pooled over regions when `fit` is
#' a list), and the gene-by-trait claims of those genes form the family. The
#' claims are then selected like genes: the largest set whose mean error
#' probability is at most `alpha`, i.e. [bfdr()] applied to `1 - lfsr`,
#' keeping only claims with `lfsr <= max_lfsr`. Without the cap, when most
#' claims are near-certain the set can include a few claims that are probably
#' wrong (lfsr near 1) while its mean error stays below `alpha`. In
#' simulations nearly all false claims at the default `delta` were of this
#' kind: the default cap of 0.5 (a claim must be more likely right than wrong)
#' lowered the false sign rate from about 10% to under 1% and lost one of 280
#' true effects. `max_lfsr = alpha` holds every claim to `alpha`; the BFDR step
#' then no longer binds, and power fell for larger `delta`.
#'
#' Effects are on the standardized scale by default: \eqn{\beta^*_{jk}} is the
#' change in trait \eqn{k}'s latent variable, in standard deviations, per
#' standard deviation of GReX, so one `delta` serves continuous, binary and
#' count traits. The default `delta = 0.05` means "at least 0.05 latent SD per
#' SD of GReX". It was chosen by simulation: without a minimum effect size
#' (`delta = 0`) the claims are badly over-called, because loadings under the
#' default prior are never exactly zero and every gene on a factor then has a
#' small but confidently signed effect on every trait the factor touches.
#'
#' @param fit An `fmgpt` object, or a list of them (one per region; the family
#'   and the selection are pooled over regions).
#' @param alpha Bayesian FDR level, used both for the genes and for the claims.
#' @param delta Minimum effect size (on the scale given by `scale`).
#' @param max_lfsr Largest lfsr of a selected claim (default 0.5); 1 gives the
#'   plain BFDR selection of earlier versions. For `pip_selected` the cap
#'   applies to `1 - pip`.
#' @param genes Genes whose claims form the family (names). Overrides `family`.
#' @param family `"selected"` (default): the genes selected by [bfdr()] on the
#'   PIPs at `alpha`; `"all"`: every gene.
#' @param scale `"standardized"` (default) or `"latent"`; see
#'   [gene_trait_effects()]. Fits made before FMGPT 0.6.0 only allow
#'   `"latent"`.
#' @param probs Quantiles for the credible intervals.
#' @return A data frame with one row per gene and trait of the family:
#'   `region` (when `fit` is a list), `gene`, `gene_pip`, `trait`, `type`,
#'   `estimate`, `lower`, `upper` (latent scale), `estimate_std`, `lower_std`,
#'   `upper_std` (standardized scale; `NA` for old fits), `prob_pos`,
#'   `prob_neg`, `lfsr`, `direction` (`"+"`, `"-"`, or `NA` when neither
#'   direction has any posterior mass beyond `delta`), `pip` (gene-by-trait
#'   inclusion probability \eqn{P(\beta_{jk} \neq 0)} for spike-and-slab fits,
#'   `NA` otherwise; see [gene_trait_effects()]), `selected` and
#'   `pip_selected`. `pip_selected` applies [bfdr()] at `alpha` to `pip`
#'   over the same family (spike-and-slab fits only, `NA` otherwise): the
#'   alternative rule of `summary(traits_rule = "pip")`. It has no direction
#'   or minimum size; in simulations 17% of its claims were false, against
#'   0.4% for `selected`, the recommended rule. The
#'   attributes `alpha`, `delta`, `max_lfsr`, `scale`, `threshold` (the cutoff
#'   on `1 - lfsr`) and `pip_threshold` record the settings.
#' @seealso [gene_trait_effects()], [pleiotropy()], [bfdr()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' tc <- trait_claims(fit, family = "all")
#' tc[tc$selected, c("gene", "trait", "direction", "lfsr")]
#' @export
trait_claims <- function(fit, alpha = 0.1, delta = default_delta, genes = NULL,
                         family = c("selected", "all"), scale = c("standardized", "latent"),
                         probs = c(0.025, 0.975), max_lfsr = default_max_lfsr) {
  family <- match.arg(family)
  scale <- match.arg(scale)
  check_delta(delta)
  check_max_lfsr(max_lfsr)
  fits <- as_region_list(fit)
  fam <- family_genes(fits, alpha, genes, family)
  rows <- lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    g <- fam[[i]]
    if (!length(g)) return(NULL)
    claim_rows(f, g, delta, scale, probs, region = if (is_region_list(fit)) names(fits)[i])
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) out <- empty_claims(is_region_list(fit))
  thr <- if (nrow(out)) bfdr(1 - out$lfsr, alpha) else 1 + .Machine$double.eps
  out$selected <- (1 - out$lfsr) >= thr & !is.na(out$direction) & out$lfsr <= max_lfsr
  pthr <- NA_real_
  out$pip_selected <- rep(NA, nrow(out))
  if (nrow(out) && !anyNA(out$pip)) {
    pthr <- bfdr(out$pip, alpha)
    out$pip_selected <- out$pip >= pthr & (1 - out$pip) <= max_lfsr
  }
  rownames(out) <- NULL
  structure(out, alpha = alpha, delta = delta, max_lfsr = max_lfsr, scale = scale, threshold = thr,
            pip_threshold = pthr)
}

# One data frame of claims for the genes `g` of one fit.
claim_rows <- function(f, g, delta, scale, probs, region = NULL) {
  lat <- gene_trait_effects(f, probs, delta = if (scale == "latent") delta else 0, scale = "latent")
  has_sd <- !is.null(f$draws$latent_sd) && !anyNA(f$draws$latent_sd)
  std <- if (has_sd) gene_trait_effects(f, probs, delta = delta, scale = "standardized")
  sp <- if (scale == "standardized") {
    if (!has_sd) latent_sd_draws(f)  # informative error
    std
  } else {
    lat
  }
  q <- length(f$phenotype_names)
  gi <- match(g, f$gene_names)
  idx <- cbind(rep(gi, each = q), rep(seq_len(q), times = length(gi)))
  pick <- function(M) if (is.null(M)) rep(NA_real_, nrow(idx)) else M[idx]
  pp <- sp$prob_pos[idx]
  pn <- sp$prob_neg[idx]
  dir <- ifelse(pp >= pn, "+", "-")
  dir[pmax(pp, pn) == 0] <- NA_character_
  gp <- pip(f)
  out <- data.frame(gene = f$gene_names[idx[, 1]], gene_pip = unname(gp[idx[, 1]]),
                    trait = f$phenotype_names[idx[, 2]], type = f$response_types[idx[, 2]],
                    estimate = lat$mean[idx], lower = lat$lower[idx], upper = lat$upper[idx],
                    estimate_std = pick(std$mean), lower_std = pick(std$lower),
                    upper_std = pick(std$upper),
                    prob_pos = pp, prob_neg = pn, lfsr = sp$lfsr[idx], direction = dir,
                    pip = pick(lat$pip), stringsAsFactors = FALSE)
  if (!is.null(region)) out <- cbind(region = region, out, stringsAsFactors = FALSE)
  out
}

empty_claims <- function(with_region) {
  out <- data.frame(gene = character(), gene_pip = numeric(), trait = character(),
                    type = character(), estimate = numeric(), lower = numeric(),
                    upper = numeric(), estimate_std = numeric(), lower_std = numeric(),
                    upper_std = numeric(), prob_pos = numeric(), prob_neg = numeric(),
                    lfsr = numeric(), direction = character(), pip = numeric(),
                    stringsAsFactors = FALSE)
  out$pip_selected <- logical()
  if (with_region) out <- cbind(region = character(), out, stringsAsFactors = FALSE)
  out
}

is_region_list <- function(fit) is.list(fit) && !inherits(fit, "fmgpt")

# A fit or a list of fits, as a named list of fits.
as_region_list <- function(fit) {
  if (!is_region_list(fit)) {
    stopifnot(inherits(fit, "fmgpt"))
    return(list(fit))
  }
  if (!length(fit) || !all(vapply(fit, inherits, TRUE, "fmgpt"))) {
    stop("`fit` must be an fmgpt object or a list of them.", call. = FALSE)
  }
  if (is.null(names(fit)) || any(names(fit) == "")) names(fit) <- paste0("region", seq_along(fit))
  fit
}

# Genes of each region that form the family of claims.
family_genes <- function(fits, alpha, genes, family) {
  if (!is.null(genes)) {
    all_genes <- unlist(lapply(fits, `[[`, "gene_names"))
    bad <- setdiff(genes, all_genes)
    if (length(bad)) stop("Unknown genes: ", paste(bad, collapse = ", "), call. = FALSE)
    return(lapply(fits, function(f) intersect(f$gene_names, genes)))
  }
  if (family == "all") return(lapply(fits, `[[`, "gene_names"))
  pips <- lapply(fits, pip)
  thr <- bfdr(unlist(pips, use.names = FALSE), alpha)
  lapply(pips, function(p) names(p)[p >= thr])
}

#' Pleiotropy claims: does a gene affect several groups of traits?
#'
#' For each gene and user-given groups of traits \eqn{G_1, \dots, G_r},
#' computes from the joint posterior draws the probability that the gene
#' changes at least one trait of every group by more than `delta`:
#' \deqn{P\left(\bigcap_g \bigcup_{k \in G_g} \{|\beta^*_{jk}| > \delta\} \mid data\right).}
#' With `signs`, a group counts only when the effect beyond `delta` has the
#' given sign (e.g. "raises group 1 and lowers group 2"). The probability is
#' computed per draw, so it accounts for the dependence between the effects
#' (it is not a product of marginal probabilities).
#'
#' `1 - p_all` is the error probability of the claim "gene affects all
#' groups"; the `selected` column applies [bfdr()] to `p_all` over the genes
#' shown, so the claims can be selected at a Bayesian FDR like genes and
#' gene-by-trait claims (the third level of the hierarchy genes, traits,
#' pleiotropy). As in [trait_claims()], a claim is selected only if its error
#' probability `1 - p_all` is also at most `max_lfsr`.
#'
#' @param fit An `fmgpt` object, or a list of them (one per region).
#' @param groups Named list of character vectors of trait names (or indices),
#'   e.g. the traits that load on each aligned factor, or groups set by the
#'   user.
#' @param delta Minimum effect size (standardized scale by default).
#' @param signs Optional vector, one entry per group: `"+"`, `"-"` or `NA`
#'   (either sign).
#' @param genes Genes to report (names). By default the genes selected by
#'   [bfdr()] on the PIPs at `alpha`.
#' @param alpha BFDR level for the default genes and the `selected` column.
#' @param scale `"standardized"` (default) or `"latent"`, as in
#'   [trait_claims()].
#' @param max_lfsr Largest error probability `1 - p_all` of a selected claim
#'   (default 0.5); 1 gives the plain BFDR selection. See [trait_claims()].
#' @return A data frame with one row per gene: `region` (for a list of fits),
#'   `gene`, `gene_pip`, one column `p_<group>` per group (probability of
#'   affecting that group), `p_all`, `p_exactly_one` and `selected`.
#' @seealso [trait_claims()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 2)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' pleiotropy(fit, groups = list(a = 1:3, b = 4:6), genes = fit$gene_names)
#' @export
pleiotropy <- function(fit, groups, delta = default_delta, signs = NULL, genes = NULL,
                       alpha = 0.1, scale = c("standardized", "latent"),
                       max_lfsr = default_max_lfsr) {
  scale <- match.arg(scale)
  check_delta(delta)
  check_max_lfsr(max_lfsr)
  fits <- as_region_list(fit)
  if (!is.list(groups) || !length(groups)) stop("`groups` must be a non-empty list.", call. = FALSE)
  if (is.null(names(groups)) || any(names(groups) == "")) {
    names(groups) <- paste0("group", seq_along(groups))
  }
  if (!is.null(signs)) {
    signs <- as.character(signs)
    if (length(signs) != length(groups) || !all(signs %in% c("+", "-", NA))) {
      stop("`signs` must have one entry per group, each \"+\", \"-\" or NA.", call. = FALSE)
    }
  } else {
    signs <- rep(NA_character_, length(groups))
  }
  fam <- family_genes(fits, alpha, genes, "selected")
  rows <- lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    g <- fam[[i]]
    if (!length(g)) return(NULL)
    grp <- lapply(groups, function(x) {
      if (is.numeric(x)) x <- f$phenotype_names[x]
      bad <- setdiff(x, f$phenotype_names)
      if (length(bad) || !length(x)) {
        stop("Unknown or empty trait group: ", paste(bad, collapse = ", "), call. = FALSE)
      }
      match(x, f$phenotype_names)
    })
    D <- effect_draws(f, scale)
    res <- t(vapply(match(g, f$gene_names), function(j) {
      hit <- vapply(seq_along(grp), function(h) {
        d <- D[, j, grp[[h]], drop = FALSE]
        d <- matrix(d, dim(D)[1])
        x <- if (is.na(signs[h])) abs(d) > delta else if (signs[h] == "+") d > delta else d < -delta
        rowSums(x) > 0
      }, logical(dim(D)[1]))
      hit <- matrix(hit, dim(D)[1])
      n_hit <- rowSums(hit)
      c(colMeans(hit), mean(n_hit == length(grp)), mean(n_hit == 1L))
    }, numeric(length(grp) + 2L)))
    res <- matrix(res, length(g))
    colnames(res) <- c(paste0("p_", names(groups)), "p_all", "p_exactly_one")
    out <- data.frame(gene = g, gene_pip = unname(pip(f)[g]), res, check.names = FALSE,
                      stringsAsFactors = FALSE)
    if (is_region_list(fit)) out <- cbind(region = names(fits)[i], out, stringsAsFactors = FALSE)
    out
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(structure(data.frame(gene = character(), gene_pip = numeric(), p_all = numeric(),
                                p_exactly_one = numeric(), selected = logical()),
                     delta = delta, groups = groups, signs = signs, max_lfsr = max_lfsr))
  }
  out$selected <- out$p_all >= bfdr(out$p_all, alpha) & (1 - out$p_all) <= max_lfsr
  rownames(out) <- NULL
  structure(out, delta = delta, groups = groups, signs = signs, scale = scale, max_lfsr = max_lfsr)
}
