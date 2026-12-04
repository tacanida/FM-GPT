#' Co-inclusion of genes across posterior draws
#'
#' When the GReX of several genes are correlated, the model often includes one
#' of them in a draw and another in the next, so the PIP is split between them.
#' The joint draws show this directly.
#'
#' @param fit An `fmgpt` object.
#' @return A list of \eqn{p \times p} matrices:
#'   \item{joint}{\eqn{P(\textrm{gene } j \textrm{ and gene } k \textrm{ both included} \mid data)};
#'     its diagonal is [pip()].}
#'   \item{phi}{Correlation of the inclusion indicators across draws (the
#'     \eqn{\phi} coefficient). Strongly negative values mean the genes
#'     substitute for each other: one is included when the other is not. `NA`
#'     for genes included in every draw or in none.}
#'   \item{grex_cor}{Correlation of the genes' GReX (see [credible_sets()]).}
#' @seealso [credible_sets()]
#' @export
coinclusion <- function(fit) {
  stopifnot(inherits(fit, "fmgpt"))
  Z <- inclusion_draws(fit) * 1
  joint <- crossprod(Z) / nrow(Z)
  phi <- suppressWarnings(stats::cor(Z))
  dimnames(joint) <- dimnames(phi) <- list(fit$gene_names, fit$gene_names)
  list(joint = joint, phi = phi, grex_cor = fit$grex_cor)
}

#' Credible sets of genes
#'
#' With correlated GReX, the posterior probability that a gene is causal can be
#' split between several genes, so each may fall below the Bayesian FDR
#' threshold of [bfdr()] even though it is nearly certain that one of them is
#' causal. A credible set is a small group of correlated genes that contains
#' at least one gene in the model with posterior probability `coverage`, as in
#' SuSiE (Wang et al., 2020) and FOCUS. Because FM-GPT samples all genes
#' jointly, that probability is computed exactly from the draws: it is the
#' share of draws in which at least one gene of the set has a nonzero effect.
#'
#' Sets are built greedily:
#' 1. The gene with the largest PIP that is not yet in a set seeds a new set.
#' 2. Genes not yet in a set join it one at a time. At each step the gene that
#'    most increases the set's coverage joins, among genes whose absolute GReX
#'    correlation with *every* member of the set is at least `min_purity`.
#' 3. The set is kept when its coverage reaches `coverage`; otherwise it is
#'    discarded and the next gene in order of PIP is tried as a seed.
#'
#' Sets are therefore disjoint, and their purity (the smallest absolute GReX
#' correlation between two members, as in SuSiE) is at least `min_purity`. A
#' gene whose PIP alone reaches `coverage` forms a set of size one.
#'
#' The GReX correlation is `cor(X_hat)` in plug-in mode and the correlation of
#' the GReX at the posterior-mean cis-SNP weights in joint mode, stored in
#' `fit$grex_cor`. For fits made before FMGPT 0.5.0, pass it as `grex_cor`.
#'
#' @param fit An `fmgpt` object (several chains are pooled), or a list of them,
#'   one per region; sets never cross regions.
#' @param coverage Required posterior probability that the set contains at
#'   least one gene in the model.
#' @param min_purity Minimum absolute GReX correlation between any two genes
#'   of a set.
#' @param grex_cor Optional \eqn{p \times p} GReX correlation matrix (default
#'   `fit$grex_cor`).
#' @return An object of class `fmgpt_credible_sets`: `sets`, a data frame with
#'   one row per set (`set`, `region` for a list of fits, `genes`, `size`,
#'   `coverage`, `purity_min`, `purity_mean`, `purity_median`, `top_gene`,
#'   `top_pip`); `members`, a list of the genes of each set; `effects`, the
#'   posterior mean effects \eqn{B\Lambda^\top} of each set's top gene on the
#'   phenotypes ([gene_trait_effects()]); `coverage` and `min_purity`.
#' @references Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new
#'   approach to variable selection in regression, with application to genetic
#'   fine mapping. JRSS-B 82(5), 1273-1300.
#' @seealso [coinclusion()], [pip()], [bfdr()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1, rho_within = 0.9,
#'                       rho_between = 0.8)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' credible_sets(fit, coverage = 0.9)
#' @export
credible_sets <- function(fit, coverage = 0.95, min_purity = 0.5, grex_cor = NULL) {
  if (!is.numeric(coverage) || length(coverage) != 1L || !(coverage > 0 && coverage <= 1)) {
    stop("`coverage` must be in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(min_purity) || length(min_purity) != 1L || min_purity < 0 || min_purity > 1) {
    stop("`min_purity` must be in [0, 1].", call. = FALSE)
  }
  if (is.list(fit) && !inherits(fit, "fmgpt")) {
    if (!is.null(grex_cor)) stop("`grex_cor` cannot be given with a list of fits.", call. = FALSE)
    regions <- names(fit) %||% paste0("region", seq_along(fit))
    parts <- lapply(seq_along(fit), function(i) credible_sets(fit[[i]], coverage, min_purity))
    sets <- do.call(rbind, lapply(seq_along(parts), function(i) {
      s <- parts[[i]]$sets
      if (!nrow(s)) return(NULL)
      cbind(region = regions[i], s, stringsAsFactors = FALSE)
    }))
    if (is.null(sets)) sets <- cbind(region = character(0), parts[[1]]$sets)
    sets$set <- seq_len(nrow(sets))
    members <- unlist(lapply(parts, `[[`, "members"), recursive = FALSE)
    effects <- do.call(rbind, lapply(parts, `[[`, "effects"))
    if (length(members)) {
      names(members) <- paste0("CS", sets$set)
      rownames(effects) <- names(members)
    }
    return(structure(list(sets = sets, members = members, effects = effects,
                          coverage = coverage, min_purity = min_purity),
                     class = "fmgpt_credible_sets"))
  }
  stopifnot(inherits(fit, "fmgpt"))
  R <- grex_cor %||% fit$grex_cor
  if (is.null(R)) {
    stop("This fit has no GReX correlation (made before FMGPT 0.5.0): pass ",
         "`grex_cor = cor(X_hat)`.", call. = FALSE)
  }
  genes <- fit$gene_names
  R <- as.matrix(R)
  if (!all(dim(R) == length(genes))) stop("`grex_cor` must be p x p.", call. = FALSE)
  R <- abs(R)
  R[is.na(R)] <- 0
  diag(R) <- 1
  Z <- inclusion_draws(fit)
  p <- colMeans(Z)
  free <- rep(TRUE, length(genes))
  members <- list()
  for (seed in order(-p)) {
    if (!free[seed]) next
    set <- seed
    any_in <- Z[, seed]
    cov_now <- mean(any_in)
    repeat {
      if (cov_now >= coverage) break
      cand <- which(free & !(seq_along(genes) %in% set))
      cand <- cand[vapply(cand, function(j) all(R[j, set] >= min_purity), TRUE)]
      if (!length(cand)) break
      gain <- vapply(cand, function(j) mean(any_in | Z[, j]), 0)
      best <- cand[order(-gain, -p[cand])[1]]
      if (max(gain) <= cov_now) break
      set <- c(set, best)
      any_in <- any_in | Z[, best]
      cov_now <- mean(any_in)
    }
    if (cov_now >= coverage) {
      free[set] <- FALSE
      members[[length(members) + 1L]] <- genes[set]
    }
  }
  eff <- gene_trait_effects(fit)$mean
  rows <- lapply(seq_along(members), function(i) {
    g <- members[[i]]
    idx <- match(g, genes)
    pr <- if (length(idx) > 1L) R[idx, idx][upper.tri(diag(length(idx)))] else 1
    data.frame(set = i, genes = paste(g, collapse = ", "), size = length(g),
               coverage = mean(apply(Z[, idx, drop = FALSE], 1, any)),
               purity_min = min(pr), purity_mean = mean(pr), purity_median = stats::median(pr),
               top_gene = g[1], top_pip = unname(p[idx[1]]), stringsAsFactors = FALSE)
  })
  sets <- if (length(rows)) do.call(rbind, rows) else
    data.frame(set = integer(0), genes = character(0), size = integer(0), coverage = numeric(0),
               purity_min = numeric(0), purity_mean = numeric(0), purity_median = numeric(0),
               top_gene = character(0), top_pip = numeric(0), stringsAsFactors = FALSE)
  effects <- eff[vapply(members, `[`, "", 1), , drop = FALSE]
  if (length(members)) {
    names(members) <- rownames(effects) <- paste0("CS", seq_along(members))
  }
  structure(list(sets = sets, members = members, effects = effects, coverage = coverage,
                 min_purity = min_purity), class = "fmgpt_credible_sets")
}

#' @export
print.fmgpt_credible_sets <- function(x, ...) {
  cat(sprintf("FM-GPT credible sets (coverage %.2f, min purity %.2f): %d set%s\n",
              x$coverage, x$min_purity, nrow(x$sets), if (nrow(x$sets) == 1L) "" else "s"))
  if (nrow(x$sets)) {
    s <- x$sets
    s$set <- paste0("CS", s$set)
    print(s[, intersect(c("set", "region", "genes", "size", "coverage", "purity_min", "top_gene",
                          "top_pip"), names(s))], row.names = FALSE, digits = 3)
  }
  invisible(x)
}
