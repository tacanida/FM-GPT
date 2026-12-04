# Posterior predictive checks.
#
# fmgpt(ppc = TRUE) simulates, at every ppc_every-th retained draw, two
# replicate data sets and stores summary statistics of each:
#   conditional  Y_rep | theta at the current state (F, u and every parameter);
#                checks the observation model (residual variance, prevalence,
#                negative binomial dispersion and zeros).
#   marginal     F_rep ~ N(X_hat B + C alpha, I) and, for overdispersed counts,
#                u_rep ~ N(0, u_var), then Y_rep; checks the factor structure,
#                e.g. whether the model reproduces the correlations between
#                phenotypes.
# The replicates use their own random-number stream (st$ppc_rng), swapped in
# and out around each simulation, so the posterior draws are unchanged.

ppc_draw_names <- c("cond_stats", "marg_stats", "cond_cor", "marg_cor", "cond_bins",
                    "marg_bins", "chain")

# Statistics per response type, and their labels.
ppc_stat_sets <- list(continuous = c("mean", "var", "skewness", "min", "max"),
                      binary = "mean",
                      count = c("mean", "var", "var/mean", "zeros", "max"))

# Seed a separate stream for the replicates without disturbing the session's
# (or the chain's) stream: its state is put back afterwards.
init_ppc_rng <- function(ppc_seed = NULL) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) main <- get(".Random.seed", envir = globalenv())
  if (is.null(ppc_seed)) ppc_seed <- sample.int(.Machine$integer.max, 1L)
  set.seed(ppc_seed)
  out <- get(".Random.seed", envir = globalenv())
  if (had) {
    assign(".Random.seed", main, envir = globalenv())
  } else {
    rm(".Random.seed", envir = globalenv())
  }
  out
}

# Everything about the checks that depends only on the data: statistic names,
# histogram bins and the observed values.
ppc_spec <- function(dat) {
  pn <- dat$phen_names %||% paste0("y", seq_len(dat$q))
  types <- dat$response_types
  stat_trait <- rep(seq_len(dat$q), vapply(types, function(t) length(ppc_stat_sets[[t]]), 1L))
  stat_name <- unlist(lapply(types, function(t) ppc_stat_sets[[t]]), use.names = FALSE)
  breaks <- labels <- vector("list", dat$q)
  for (k in seq_len(dat$q)) {
    y <- dat$Y[, k]
    if (types[k] == "continuous") {
      b <- unique(stats::quantile(y, c(0.01, 0.99), names = FALSE))
      inner <- seq(b[1], b[length(b)], length.out = 14)
      breaks[[k]] <- c(-Inf, inner, Inf)
      mid <- dat$y_center[k] + dat$y_scale[k] * c(inner[1], (inner[-1] + inner[-14]) / 2, inner[14])
      labels[[k]] <- trimws(formatC(mid, digits = 3, format = "g"))
      labels[[k]][1] <- paste0("<", labels[[k]][1])
      labels[[k]][15] <- paste0(">", labels[[k]][15])
    } else if (types[k] == "binary") {
      breaks[[k]] <- c(-Inf, 0.5, Inf)
      labels[[k]] <- c("0", "1")
    } else {
      mx <- max(y)
      if (mx <= 15) {
        v <- 0:mx
      } else {
        v <- unique(round(stats::quantile(y, seq(0, 0.99, length.out = 15), names = FALSE)))
      }
      breaks[[k]] <- c(-Inf, v + 0.5, Inf)
      lo <- c(0, v[-length(v)] + 1)
      labels[[k]] <- c(ifelse(lo == v, as.character(v), paste0(lo, "-", v)), paste0(">", v[length(v)]))
    }
  }
  spec <- list(q = dat$q, phen_names = pn, types = types, stat_trait = stat_trait,
               stat_name = stat_name, breaks = breaks, bin_labels = labels,
               bin_trait = rep(seq_len(dat$q), lengths(labels)),
               idx_disc = dat$idx_disc, n = dat$n2)
  spec$observed <- ppc_stats(dat$Y, spec)
  spec
}

ppc_stats <- function(Y, spec) {
  stats <- unlist(lapply(seq_len(spec$q), function(k) {
    y <- Y[, k]
    switch(spec$types[k],
      continuous = {
        m <- mean(y)
        v <- stats::var(y)
        c(m, v, if (v > 0) mean((y - m)^3) / v^1.5 else NA_real_, min(y), max(y))
      },
      binary = mean(y),
      count = {
        m <- mean(y)
        v <- stats::var(y)
        c(m, v, if (m > 0) v / m else NA_real_, mean(y == 0), max(y))
      })
  }), use.names = FALSE)
  Yt <- Y
  for (k in spec$idx_disc) Yt[, k] <- rank(Y[, k])
  R <- suppressWarnings(stats::cor(Yt))
  bins <- unlist(lapply(seq_len(spec$q), function(k) {
    nb <- length(spec$breaks[[k]]) - 1L
    tabulate(findInterval(Y[, k], spec$breaks[[k]]), nb) / nrow(Y)
  }), use.names = FALSE)
  list(stats = stats, cor = R[upper.tri(R)], bins = bins)
}

init_ppc_store <- function(spec, n) {
  K <- length(spec$stat_name)
  P <- spec$q * (spec$q - 1L) / 2
  B <- length(spec$bin_trait)
  list(cond_stats = matrix(NA_real_, n, K), marg_stats = matrix(NA_real_, n, K),
       cond_cor = matrix(NA_real_, n, P), marg_cor = matrix(NA_real_, n, P),
       cond_bins = matrix(NA_real_, n, B), marg_bins = matrix(NA_real_, n, B))
}

store_ppc <- function(ppc, i, res) {
  ppc$cond_stats[i, ] <- res$cond$stats
  ppc$marg_stats[i, ] <- res$marg$stats
  ppc$cond_cor[i, ] <- res$cond$cor
  ppc$marg_cor[i, ] <- res$marg$cor
  ppc$cond_bins[i, ] <- res$cond$bins
  ppc$marg_bins[i, ] <- res$marg$bins
  ppc
}

# Simulate both replicates from the PPC stream; the main stream is restored.
ppc_draw <- function(st, dat, spec) {
  main <- get(".Random.seed", envir = globalenv())
  assign(".Random.seed", st$ppc_rng, envir = globalenv())
  on.exit(assign(".Random.seed", main, envir = globalenv()))
  cond <- ppc_stats(simulate_y(compute_theta(st, dat), st, dat), spec)
  Fr <- factor_prior_mean(st, dat) + matrix(stats::rnorm(dat$n2 * ncol(st$Lambda)), dat$n2)
  th <- tcrossprod(Fr, st$Lambda) + rep(st$mu, each = dat$n2)
  if (dat$has_cov && dat$cov_level == "trait") th <- th + tcrossprod(dat$C, st$alpha)
  if (dat$count_od) {
    for (k in dat$idx_count) th[, k] <- th[, k] + stats::rnorm(dat$n2, 0, sqrt(st$u_var[k]))
  }
  marg <- ppc_stats(simulate_y(th, st, dat), spec)
  list(cond = cond, marg = marg, rng = get(".Random.seed", envir = globalenv()))
}

# Phenotypes given the natural parameter theta (on the scale of dat$Y:
# continuous traits standardized).
simulate_y <- function(theta, st, dat) {
  n <- dat$n2
  Y <- matrix(0, n, dat$q)
  for (k in dat$idx_cont) Y[, k] <- theta[, k] + stats::rnorm(n, 0, sqrt(st$tau2[k]))
  for (k in dat$idx_bin) Y[, k] <- stats::rbinom(n, 1, stats::plogis(theta[, k]))
  for (k in dat$idx_count) Y[, k] <- stats::rnbinom(n, size = st$r[k], prob = stats::plogis(-theta[, k]))
  Y
}

finish_ppc <- function(ppc, dat, settings) {
  spec <- ppc_spec(dat)
  pn <- spec$phen_names
  sn <- paste0(pn[spec$stat_trait], ":", spec$stat_name)
  pairs <- which(upper.tri(diag(dat$q)), arr.ind = TRUE)
  cn <- paste0(pn[pairs[, 1]], "~", pn[pairs[, 2]])
  bn <- paste0(pn[spec$bin_trait], ":", unlist(spec$bin_labels))
  for (nm in c("cond_stats", "marg_stats")) colnames(ppc[[nm]]) <- sn
  for (nm in c("cond_cor", "marg_cor")) colnames(ppc[[nm]]) <- cn
  for (nm in c("cond_bins", "marg_bins")) colnames(ppc[[nm]]) <- bn
  spec$observed$stats <- stats::setNames(spec$observed$stats, sn)
  spec$observed$cor <- stats::setNames(spec$observed$cor, cn)
  spec$observed$bins <- stats::setNames(spec$observed$bins, bn)
  spec$pairs <- pairs
  spec$y_center <- dat$y_center
  spec$y_scale <- dat$y_scale
  spec$every <- settings$ppc_every
  c(ppc, list(spec = spec))
}

#' Posterior predictive checks
#'
#' Summarises the posterior predictive checks of a fit made with
#' `fmgpt(ppc = TRUE)`. Two kinds of replicate data are simulated during
#' sampling:
#'
#' * **conditional**: \eqn{Y^{rep}} given every parameter and the latent
#'   factor scores of the current draw. This checks the observation model:
#'   the residual variance of continuous traits, the prevalence of binary
#'   traits, and the dispersion and excess zeros of count traits.
#' * **marginal**: new factor scores \eqn{F^{rep} \sim N(\hat X B + C\alpha, I)}
#'   (and new overdispersion terms), then \eqn{Y^{rep}}. This checks the
#'   factor structure, above all whether the model reproduces the
#'   correlations between the phenotypes.
#'
#' For each statistic \eqn{T} the posterior predictive p-value is
#' \eqn{P(T(Y^{rep}) > T(Y)) + \frac12 P(T(Y^{rep}) = T(Y))} (the mid p-value,
#' which treats ties of discrete statistics symmetrically). Values near 0 or 1
#' (below 0.025 or above 0.975 by default) mean the observed statistic is in
#' the tail of what the model generates. Statistics: mean, variance, skewness,
#' minimum and maximum for continuous traits (reported in their original
#' units); prevalence (`mean`) for binary traits; mean, variance, variance to
#' mean ratio, share of zeros and maximum for counts; and the correlation of
#' every pair of traits (rank correlation when a trait is binary or a count).
#'
#' Posterior predictive p-values are conservative (they concentrate near 0.5
#' when the model fits), so an extreme value is a clear sign of misfit, while
#' a moderate one is no proof of fit. Statistics the model fits directly, such
#' as the mean of a binary trait, are rarely extreme. See [plot_ppc()] for the
#' graphical checks.
#'
#' @param fit An `fmgpt` object fitted with `ppc = TRUE`.
#' @param probs Central interval of the replicated statistics, and the
#'   p-values outside it that are flagged as extreme.
#' @return An object of class `fmgpt_ppc` with data frames `statistics` (one
#'   row per trait and statistic: `observed`, and for each check the mean and
#'   interval of the replicated statistic and its p-value) and `correlation`
#'   (one row per pair of traits), the number of replicates `n_rep` and
#'   `probs`.
#' @seealso [plot_ppc()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 4, m = 1,
#'                       response_types = c("continuous", "binary", "count", "count"))
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100, ppc = TRUE, ppc_every = 2)
#' ppc(fit)
#' @export
ppc <- function(fit, probs = c(0.025, 0.975)) {
  stopifnot(inherits(fit, "fmgpt"))
  pp <- fit$ppc
  if (is.null(pp)) stop("This fit has no posterior predictive checks: refit with ppc = TRUE.", call. = FALSE)
  spec <- pp$spec
  if (!nrow(pp$cond_stats)) stop("No posterior predictive replicates were stored: use a smaller `ppc_every`.",
                                 call. = FALSE)
  k <- spec$stat_trait
  conv <- ppc_units(spec)
  obs <- conv(spec$observed$stats, seq_along(k))
  st <- data.frame(trait = spec$phen_names[k], type = spec$types[k], statistic = spec$stat_name,
                   observed = obs, stringsAsFactors = FALSE)
  for (chk in c("conditional", "marginal")) {
    R <- pp[[if (chk == "conditional") "cond_stats" else "marg_stats"]]
    R <- vapply(seq_along(k), function(j) conv(R[, j], rep(j, nrow(R))), numeric(nrow(R)))
    R <- matrix(R, ncol = length(k))
    st <- cbind(st, ppc_columns(R, obs, probs, chk))
  }
  st$extreme <- ppc_extreme(st$p_conditional, probs) | ppc_extreme(st$p_marginal, probs)
  pr <- spec$pairs
  co <- data.frame(trait1 = spec$phen_names[pr[, 1]], trait2 = spec$phen_names[pr[, 2]],
                   observed = unname(spec$observed$cor), stringsAsFactors = FALSE)
  co <- cbind(co, ppc_columns(pp$cond_cor, co$observed, probs, "conditional"),
              ppc_columns(pp$marg_cor, co$observed, probs, "marginal"))
  co$extreme <- ppc_extreme(co$p_marginal, probs)
  structure(list(statistics = st, correlation = co, n_rep = nrow(pp$cond_stats), probs = probs),
            class = "fmgpt_ppc")
}

ppc_extreme <- function(p, probs) !is.na(p) & (p < probs[1] | p > probs[2])

ppc_columns <- function(R, obs, probs, chk) {
  R <- as.matrix(R)
  out <- data.frame(
    mean = colMeans(R, na.rm = TRUE),
    lower = apply(R, 2, stats::quantile, probs[1], na.rm = TRUE, names = FALSE),
    upper = apply(R, 2, stats::quantile, probs[2], na.rm = TRUE, names = FALSE),
    p = vapply(seq_along(obs), function(j) ppc_pvalue(R[, j], obs[j]), 0))
  names(out) <- paste0(c("mean_", "lower_", "upper_", "p_"), chk)
  rownames(out) <- NULL
  out
}

ppc_pvalue <- function(rep, obs) {
  rep <- rep[!is.na(rep)]
  if (!length(rep) || is.na(obs)) return(NA_real_)
  mean(rep > obs) + 0.5 * mean(rep == obs)
}

# Statistics of continuous traits back to the original units: the location
# statistics shift and scale, the variance scales, the skewness is unchanged.
ppc_units <- function(spec) {
  function(x, j) {
    k <- spec$stat_trait[j]
    nm <- spec$stat_name[j]
    cont <- spec$types[k] == "continuous"
    a <- ifelse(cont & nm %in% c("mean", "min", "max"), spec$y_center[k], 0)
    b <- ifelse(cont & nm %in% c("mean", "min", "max"), spec$y_scale[k],
                ifelse(cont & nm == "var", spec$y_scale[k]^2, 1))
    a + b * x
  }
}

#' @export
print.fmgpt_ppc <- function(x, ...) {
  cat(sprintf("FM-GPT posterior predictive checks (%d replicates per check)\n", x$n_rep))
  s <- x$statistics
  flag <- function(p) ifelse(ppc_extreme(p, x$probs), "*", "")
  tab <- data.frame(trait = s$trait, statistic = s$statistic,
                    observed = vapply(s$observed, function(v) format(signif(v, 3)), ""),
                    replicated = sprintf("%.3g [%.3g, %.3g]", s$mean_marginal, s$lower_marginal,
                                         s$upper_marginal),
                    p_conditional = paste0(sprintf("%.3f", s$p_conditional), flag(s$p_conditional)),
                    p_marginal = paste0(sprintf("%.3f", s$p_marginal), flag(s$p_marginal)))
  names(tab)[4] <- sprintf("marginal replicates [%g%%]", 100 * diff(x$probs))
  print(tab, row.names = FALSE, right = FALSE)
  co <- x$correlation
  cat(sprintf("\nTrait correlations (marginal replicates): %d of %d pairs outside the central %g%%",
              sum(co$extreme), nrow(co), 100 * diff(x$probs)))
  if (nrow(co)) cat(sprintf("; largest gap |observed - replicated mean| = %.3f",
                            max(abs(co$observed - co$mean_marginal), na.rm = TRUE)))
  cat("\n")
  if (any(co$extreme)) {
    bad <- co[co$extreme, ]
    bad <- bad[order(-abs(bad$observed - bad$mean_marginal)), ]
    print(utils::head(data.frame(pair = paste(bad$trait1, bad$trait2, sep = " ~ "),
                                 observed = round(bad$observed, 3),
                                 replicated = round(bad$mean_marginal, 3),
                                 p = round(bad$p_marginal, 3)), 8), row.names = FALSE)
  }
  cat(sprintf("* p-value outside [%g, %g]: the observed statistic is in the tail of the replicates.\n",
              x$probs[1], x$probs[2]))
  invisible(x)
}

#' Graphical posterior predictive checks
#'
#' Plots the posterior predictive checks of a fit made with
#' `fmgpt(ppc = TRUE)` against the observed data (see [ppc()] for the
#' replicates and p-values).
#'
#' * `what = "distribution"` (default): one panel per trait. Grey bars are the
#'   observed distribution (share of individuals per bin: every count value
#'   or a range of values, both outcomes of a binary trait, 15 bins of a
#'   continuous trait); blue points and lines are the median and central
#'   interval of the same shares in the replicated data sets. A systematic
#'   pattern of bars outside the blue intervals means the model does not
#'   reproduce the data, e.g. too few zeros for a count trait or a skewed
#'   continuous trait fitted with a normal residual. With 15 bins and a 90%
#'   interval, one or two bins outside it are expected by chance.
#' * `what = "statistics"`: one panel per trait and statistic: the histogram
#'   of the replicated statistic with the observed value as a red line and the
#'   p-value in the title.
#' * `what = "correlation"`: the observed correlation of every pair of traits
#'   against the mean of the replicated correlations, with central intervals.
#'   Points on the diagonal mean the factor model reproduces the correlation;
#'   red points lie outside their interval.
#' * `what = "pvalues"`: every p-value of [ppc()] on one axis, by trait, with
#'   the extreme regions shaded.
#'
#' @param fit An `fmgpt` object fitted with `ppc = TRUE`.
#' @param what Which display, see above.
#' @param traits Phenotypes to show (names or indices; default all).
#' @param statistics For `what = "statistics"`, the statistics to show
#'   (default: `var` and `skewness` for continuous traits, `mean` for binary
#'   traits, `var/mean` and `zeros` for counts).
#' @param check `"marginal"` (default) or `"conditional"` replicates (see
#'   [ppc()]).
#' @param probs Central interval drawn for the replicates.
#' @param layout If `TRUE`, arrange the panels in a grid (and restore the
#'   previous layout afterwards).
#' @return The [ppc()] summary, invisibly.
#' @seealso [ppc()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 4, m = 1,
#'                       response_types = c("continuous", "binary", "count", "count"))
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100, ppc = TRUE, ppc_every = 2)
#' plot_ppc(fit)
#' plot_ppc(fit, "correlation")
#' @export
plot_ppc <- function(fit, what = c("distribution", "statistics", "correlation", "pvalues"),
                     traits = NULL, statistics = NULL, check = c("marginal", "conditional"),
                     probs = c(0.05, 0.95), layout = TRUE) {
  what <- match.arg(what)
  check <- match.arg(check)
  sm <- ppc(fit)
  pp <- fit$ppc
  spec <- pp$spec
  traits <- .pick_traits(fit, traits)
  tk <- match(traits, spec$phen_names)
  pre <- if (check == "conditional") "cond_" else "marg_"
  lab_check <- sprintf("%s replicates", check)
  if (what == "distribution") {
    op <- if (layout) .fm_par(mfrow = grDevices::n2mfrow(length(tk)), mar = c(4, 4.4, 2.6, 0.8),
                              mgp = c(3, 0.5, 0), oma = c(0, 0, 1.6, 0)) else .fm_par()
    on.exit(graphics::par(op), add = TRUE)
    R <- pp[[paste0(pre, "bins")]]
    for (k in tk) {
      j <- which(spec$bin_trait == k)
      obs <- spec$observed$bins[j]
      med <- apply(R[, j, drop = FALSE], 2, stats::median, na.rm = TRUE)
      lo <- apply(R[, j, drop = FALSE], 2, stats::quantile, probs[1], na.rm = TRUE)
      hi <- apply(R[, j, drop = FALSE], 2, stats::quantile, probs[2], na.rm = TRUE)
      bp <- graphics::barplot(obs, names.arg = trimws(spec$bin_labels[[k]]), border = NA, col = .fm_col$grid,
                              ylim = c(0, max(hi, obs, na.rm = TRUE) * 1.12), las = 2,
                              cex.names = if (length(j) > 8) 0.65 else 0.8,
                              main = sprintf("%s (%s)", spec$phen_names[k], spec$types[k]),
                              ylab = "share of individuals")
      graphics::segments(bp, lo, bp, hi, col = .fm_col$series[1], lwd = 2)
      graphics::points(bp, med, pch = 19, cex = 0.7, col = .fm_col$series[1])
    }
    if (layout) {
      graphics::mtext(sprintf("Observed data (grey bars) vs %s (blue: median and %g%% interval)",
                              lab_check, 100 * diff(probs)),
                      side = 3, outer = TRUE, line = 0.3, cex = 0.8, col = .fm_col$ink2)
    }
  } else if (what == "statistics") {
    s <- sm$statistics
    default <- list(continuous = c("var", "skewness"), binary = "mean", count = c("var/mean", "zeros"))
    rows <- which(s$trait %in% traits & (if (is.null(statistics)) {
      mapply(function(t, st) st %in% default[[t]], s$type, s$statistic)
    } else s$statistic %in% statistics))
    if (!length(rows)) stop("No statistic to plot for these `traits` and `statistics`.", call. = FALSE)
    op <- if (layout) .fm_par(mfrow = grDevices::n2mfrow(length(rows)), mar = c(3.4, 3.2, 2.6, 0.8),
                              oma = c(0, 0, 1.6, 0)) else .fm_par()
    on.exit(graphics::par(op), add = TRUE)
    conv <- ppc_units(spec)
    R <- pp[[paste0(pre, "stats")]]
    for (i in rows) {
      x <- conv(R[, i], rep(i, nrow(R)))
      x <- x[is.finite(x)]
      obs <- s$observed[i]
      p <- s[[paste0("p_", check)]][i]
      rng <- range(c(x, obs), na.rm = TRUE)
      br <- if (length(unique(x)) > 1L) pretty(rng, 20) else c(rng[1] - 0.5, rng[1] + 0.5)
      graphics::hist(x, breaks = br, col = grDevices::adjustcolor(.fm_col$series[1], 0.45), border = .fm_col$surface,
                     main = sprintf("%s: %s  (p = %.2f)", s$trait[i], s$statistic[i], p),
                     xlab = "", ylab = "", yaxt = "n", xlim = range(br),
                     col.main = if (ppc_extreme(p, sm$probs)) .fm_col$pos else .fm_col$ink)
      graphics::abline(v = obs, col = .fm_col$pos, lwd = 2.5)
    }
    if (layout) {
      graphics::mtext(sprintf("Histograms: statistic in %s; red line: observed data", lab_check),
                      side = 3, outer = TRUE, line = 0.3, cex = 0.8, col = .fm_col$ink2)
    }
  } else if (what == "correlation") {
    co <- sm$correlation
    co <- co[co$trait1 %in% traits & co$trait2 %in% traits, ]
    if (!nrow(co)) stop("Need at least two traits.", call. = FALSE)
    R <- pp[[paste0(pre, "cor")]][, paste0(co$trait1, "~", co$trait2), drop = FALSE]
    m <- colMeans(R, na.rm = TRUE)
    lo <- apply(R, 2, stats::quantile, probs[1], na.rm = TRUE)
    hi <- apply(R, 2, stats::quantile, probs[2], na.rm = TRUE)
    out <- co$observed < lo | co$observed > hi
    op <- .fm_par(mar = c(4, 4.2, 4.6, 1))
    on.exit(graphics::par(op), add = TRUE)
    lim <- range(c(co$observed, lo, hi), na.rm = TRUE)
    lim <- lim + c(-1, 1) * 0.05 * diff(lim)
    graphics::plot(co$observed, m, type = "n", xlim = lim, ylim = lim, xlab = "observed correlation",
                   ylab = sprintf("replicated correlation (%s)", check),
)
    graphics::title("Correlations between phenotypes", line = 2.6)
    graphics::abline(0, 1, lty = 2, col = .fm_col$muted)
    graphics::segments(co$observed, lo, co$observed, hi,
                       col = ifelse(out, .fm_col$pos, grDevices::adjustcolor(.fm_col$series[1], 0.6)), lwd = 1.5)
    graphics::points(co$observed, m, pch = 21, cex = 1.1, col = .fm_col$surface,
                     bg = ifelse(out, .fm_col$pos, .fm_col$series[1]))
    if (any(out)) {
      lab <- paste(co$trait1, co$trait2, sep = "~")[out]
      x0 <- co$observed[out] + graphics::strwidth("m", cex = 0.65)
      w <- graphics::strwidth(lab, cex = 0.65)
      h <- graphics::strheight("M", cex = 0.65)
      graphics::rect(x0 - 0.2 * h, m[out] - 0.9 * h, x0 + w + 0.2 * h, m[out] + 0.9 * h, border = NA,
                     col = grDevices::adjustcolor(.fm_col$surface, 0.85))
      graphics::text(x0, m[out], lab, adj = c(0, 0.5), cex = 0.65, col = .fm_col$ink)
    }
    graphics::mtext(c(sprintf("Points: mean of the replicates; lines: %g%% interval; red: observed outside it.",
                              100 * diff(probs)),
                      "Rank correlation when a trait is binary or a count."),
                    side = 3, line = c(1.2, 0.3), cex = 0.7, col = .fm_col$ink2)
  } else {
    s <- sm$statistics
    s <- s[s$trait %in% traits, ]
    op <- .fm_par(mar = c(4, 7, 3, 1))
    on.exit(graphics::par(op), add = TRUE)
    lab <- paste0(s$trait, ": ", s$statistic)
    y <- rev(seq_along(lab))
    graphics::plot(c(0, 1), range(y) + c(-0.5, 0.5), type = "n", yaxt = "n", ylab = "",
                   xlab = "posterior predictive p-value", main = "Posterior predictive p-values")
    graphics::rect(c(0, sm$probs[2]), -1e3, c(sm$probs[1], 1), 1e3, border = NA,
                   col = grDevices::adjustcolor(.fm_col$pos, 0.12))
    graphics::abline(v = 0.5, lty = 3, col = .fm_col$muted)
    graphics::axis(2, y, lab, cex.axis = if (length(lab) > 20) 0.6 else 0.75, tick = FALSE)
    graphics::points(s$p_conditional, y, pch = 1, col = .fm_col$series[2], cex = 1.1, lwd = 1.5)
    graphics::points(s$p_marginal, y, pch = 19, col = .fm_col$series[1], cex = 0.9)
    graphics::legend("bottomright", c("marginal", "conditional"), pch = c(19, 1),
                     col = .fm_col$series[1:2], bty = "n", cex = 0.8, text.col = .fm_col$ink2)
  }
  invisible(sm)
}
