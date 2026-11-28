# Sensitivity of FM-GPT to the factor-dropping cut-off epsilon: old vs new rule.
#
# The number of factors adapts as in Bhattacharya & Dunson (2011, section 3.2).
# With a decaying probability, redundant columns of Lambda are dropped; if none
# is redundant, a column is added. This script refits the bundled example
# dataset (2 true factors; 2 continuous, 2 binary and 2 count traits) over a grid
# of epsilon values, with 4 chains each, under two rules:
#
#   old (the original BD rule, used by earlier versions of the package):
#     truncation = "raw", min_loadings = 1, add_init = "prior"
#     A column is dropped when ALL |lambda_kl| < epsilon, where lambda_kl is on
#     the scale of the standardized continuous traits and on the logit scale for
#     binary and count traits. New columns get loadings drawn from the prior.
#   new (defaults):
#     truncation = "standardized", min_loadings = 2, add_init = "zero"
#     A column is dropped when fewer than 2 standardized loadings reach epsilon.
#     The standardized loading is
#       lambda*_kl = lambda_kl sd(F_l) / sqrt(sum_h lambda_kh^2 Var(F_h) + v_k),
#     so epsilon^2 is a share of latent variance on every trait type.
#     New columns start at zero loadings.
#
# Recorded per run:
#   - the truncation level m and its trace;
#   - the number of effective factors (eigen-directions of E[Lambda Lambda']
#     carrying >= 5% of the loading variance);
#   - gene PIPs and the RMSE of the gene -> phenotype effects B Lambda';
#   - the largest |loading| on a binary/count trait (median over draws);
#   - the largest binary-trait communality (median over draws). A value near 1
#     means a factor has become a per-person random effect for one binary
#     trait (quasi-separation).
#
# A second part times one iteration against a fixed m, for the example data and
# for a larger mixed-type problem (q = 30).
#
# Writes epsilon_sensitivity.pdf and epsilon_sensitivity_summary.csv to
# example/output/ (or to the working directory). Takes about 5 minutes on 20+
# cores, because the fits run in parallel.
library(FMGPT)

path <- system.file("extdata", "fmgpt_example.rds", package = "FMGPT")
if (path == "") path <- "inst/extdata/fmgpt_example.rds"
out_dir <- if (dir.exists("example/output")) "example/output" else "."
ex <- readRDS(path)
d <- ex$data
truth <- ex$truth

rules <- list(
  old = list(truncation = "raw", min_loadings = 1, add_init = "prior",
             eps = c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2)),
  new = list(truncation = "standardized", min_loadings = 2, add_init = "zero",
             eps = c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8)))
chains <- 1:4
n_iter <- 3000
burnin <- 1000
runs <- do.call(rbind, lapply(names(rules), function(r) {
  expand.grid(rule = r, epsilon = rules[[r]]$eps, chain = chains, stringsAsFactors = FALSE)
}))
n_cores <- max(1L, min(nrow(runs), parallel::detectCores() - 1L))
disc <- d$response_types != "continuous"
bin <- d$response_types == "binary"

fit_one <- function(i) {
  r <- runs[i, ]
  ru <- rules[[r$rule]]
  set.seed(100 * r$chain + round(100 * r$epsilon))  # same seed for both rules
  warn <- character()
  fit <- withCallingHandlers(
    fmgpt(d$Y, d$response_types, X_hat = d$X_hat, covariates = d$covariates,
          epsilon = r$epsilon, truncation = ru$truncation, min_loadings = ru$min_loadings,
          add_init = ru$add_init, n_iter = n_iter, burnin = burnin),
    warning = function(w) {
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  pips <- pip(fit)
  gte <- gene_trait_effects(fit)$mean
  fv <- summary(fit)$factor_variance
  max_disc <- apply(fit$draws$Lambda[, disc, , drop = FALSE], 1, function(x) max(abs(x), na.rm = TRUE))
  h2_bin <- apply(fit$draws$communality[, bin, drop = FALSE], 1, max)
  list(rule = r$rule, epsilon = r$epsilon, chain = r$chain, m = fit$draws$m,
       summary = data.frame(
         rule = r$rule, epsilon = r$epsilon, chain = r$chain,
         m_mean = mean(fit$draws$m),
         m_q05 = unname(quantile(fit$draws$m, 0.05)), m_q95 = unname(quantile(fit$draws$m, 0.95)),
         effective_factors = sum(fv >= 0.05),
         pip_gene2 = pips[["gene2"]], pip_gene5 = pips[["gene5"]],
         max_null_pip = max(pips[!truth$causal]),
         gte_rmse = sqrt(mean((gte - truth$gene_trait)^2)),
         max_loading_discrete = median(max_disc),
         communality_binary = median(h2_bin),
         separation_warning = any(grepl("quasi-separation", warn)),
         ms_per_iter = 1000 * fit$settings$runtime / n_iter))
}

res <- parallel::mclapply(seq_len(nrow(runs)), fit_one, mc.cores = n_cores)
tab <- do.call(rbind, lapply(res, `[[`, "summary"))
tab <- tab[order(tab$rule != "old", tab$epsilon, tab$chain), ]
write.csv(tab, file.path(out_dir, "epsilon_sensitivity_summary.csv"), row.names = FALSE)

# Two failure modes:
#   blow-up:     a discrete-trait loading above 3 on the logit scale (truth 1.2)
#                or a binary communality above 0.9 (truth about 0.43);
#   factor lost: fewer effective factors than the truth (epsilon above the real
#                factors' loadings drops them).
tab$blown_up <- tab$max_loading_discrete > 3 | tab$communality_binary > 0.9
tab$factor_lost <- tab$effective_factors < truth$n_factors
agg <- do.call(rbind, lapply(split(tab, list(tab$rule, tab$epsilon), drop = TRUE), function(x) {
  data.frame(rule = x$rule[1], epsilon = x$epsilon[1], m_mean = mean(x$m_mean),
             effective = paste(sort(unique(x$effective_factors)), collapse = "/"),
             min_pip_causal = min(x$pip_gene2, x$pip_gene5),
             rmse_median = median(x$gte_rmse), rmse_max = max(x$gte_rmse),
             max_loading_disc = max(x$max_loading_discrete),
             chains_blown_up = sum(x$blown_up), chains_factor_lost = sum(x$factor_lost),
             warned = sum(x$separation_warning),
             ms_per_iter = mean(x$ms_per_iter))
}))
agg <- agg[order(agg$rule != "old", agg$epsilon), ]
old_width <- options(width = 200)
cat("\nPer-run results:\n")
print(tab, digits = 3, row.names = FALSE)
cat("\nOld vs new rule, aggregated over", length(chains), "chains:\n")
print(agg, digits = 3, row.names = FALSE)
options(old_width)

# --- time per iteration vs m (sequential, so timings are not contended) -------
time_fit <- function(Y, types, X, m, iters, cov = NULL) {
  fit <- fmgpt(Y, types, X_hat = X, covariates = cov, m_fixed = m, m_max = max(m, ncol(Y)),
               n_iter = iters, burnin = iters / 2)
  1000 * fit$settings$runtime / iters
}
m_grid <- c(1, 2, 3, 4, 6, 8, 12)
set.seed(1)
timing <- data.frame(problem = "example (q = 6, n2 = 1000)", m = m_grid,
                     ms = vapply(m_grid, function(m) time_fit(d$Y, d$response_types, d$X_hat, m,
                                                              400, d$covariates), 0))
set.seed(2)
big <- simulate_fmgpt(n1 = 200, n2 = 1000, n_regions = 1, genes_per_region = 6, snps_per_gene = 5,
                      q = 30, m = 3,
                      response_types = rep(c("continuous", "binary", "count"), each = 10))
m_grid2 <- c(1, 3, 5, 10, 15, 20, 30)
timing <- rbind(timing, data.frame(
  problem = "mixed q = 30 (10/10/10), n2 = 1000", m = m_grid2,
  ms = vapply(m_grid2, function(m) time_fit(big$Y, big$response_types, big$grex_gwas, m, 200), 0)))
cat("\nMilliseconds per iteration at fixed m:\n")
print(timing, digits = 3, row.names = FALSE)
for (pb in unique(timing$problem)) {
  cf <- coef(lm(ms ~ m, timing[timing$problem == pb, ]))
  cat(sprintf("%s: %.1f ms + %.2f ms per factor\n", pb, cf[1], cf[2]))
}

# --- plots -------------------------------------------------------------------
ink <- "#0b0b0b"; ink2 <- "#52514e"; surface <- "#fcfcfb"
col_old <- "#eb6834"; col_new <- "#2a78d6"
chain_cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#8a5cd1")
set_par <- function(...) {
  par(bg = surface, fg = ink2, col.axis = ink2, col.lab = ink2, col.main = ink,
      font.main = 1, cex.main = 1, las = 1, tcl = -0.2, mgp = c(2, 0.5, 0), bty = "n", ...)
}
pdf(file.path(out_dir, "epsilon_sensitivity.pdf"), width = 11, height = 8.5)
m_max <- ncol(d$Y)

# Pages 1-2: trace of m for each epsilon, one page per rule
for (rl in names(rules)) {
  set_par(mfrow = c(2, 4), mar = c(3.2, 3.2, 2.4, 0.8), oma = c(2, 0, 2.5, 0))
  for (eps in rules[[rl]]$eps) {
    r <- Filter(function(x) x$rule == rl && x$epsilon == eps, res)
    plot(r[[1]]$m, type = "n", ylim = c(1, m_max), xlab = "retained draw", ylab = "",
         main = bquote(epsilon == .(eps)), yaxt = "n")
    for (j in seq_along(r)) lines(r[[j]]$m, type = "s", col = chain_cols[j])
    axis(2, at = seq_len(m_max))
    abline(h = truth$n_factors, lty = 2, col = ink2)
  }
  if (length(rules[[rl]]$eps) < 8) plot.new()
  ttl <- if (rl == "old") {
    "Old rule (raw |lambda| < epsilon for all traits; new columns drawn from the prior)"
  } else {
    "New rule (< 2 standardized |lambda*| >= epsilon; new columns start at zero)"
  }
  mtext(paste0(ttl, ": trace of m"), outer = TRUE, line = 1, col = ink)
  mtext("dashed = true number of factors (2); colours = 4 chains", outer = TRUE, line = 0,
        col = ink2, cex = 0.8)
}

# Page 3: summaries against epsilon, old vs new
set_par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.6, 1))
xlim <- range(tab$epsilon)
panel <- function(var, ylab, main, log = "x", ylim = NULL, ref = NULL, pos = "topleft") {
  ylim <- ylim %||% range(tab[[var]], ref)
  plot(tab$epsilon, tab[[var]], log = log, type = "n", xlim = xlim, ylim = ylim,
       xlab = expression("cut-off " * epsilon), ylab = ylab, main = main)
  if (!is.null(ref)) abline(h = ref, lty = 2, col = ink2)
  for (rl in names(rules)) {
    sub <- tab[tab$rule == rl, ]
    cl <- if (rl == "old") col_old else col_new
    points(jitter(sub$epsilon, 0.3), sub[[var]], pch = 16, col = adjustcolor(cl, 0.45), cex = 0.9)
    med <- tapply(sub[[var]], sub$epsilon, median)
    lines(as.numeric(names(med)), med, col = cl, lwd = 2)
  }
  legend(pos, c("old rule", "new rule", "dots = chains, line = median"),
         col = c(col_old, col_new, NA), lwd = c(2, 2, NA), bty = "n", text.col = ink2, cex = 0.85)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
panel("m_mean", "posterior mean of m", "Truncation level m", ylim = c(0, m_max), ref = truth$n_factors,
      pos = "bottomleft")
panel("gte_rmse", "RMSE (log scale)", "Error of gene -> phenotype effects B Lambda'", log = "xy")
panel("max_loading_discrete", "median over draws (log scale)",
      "Largest |loading| on a binary/count trait", log = "xy",
      ref = max(abs(truth$Lambda[disc, ])))
panel("communality_binary", "median over draws", "Largest binary-trait communality h^2",
      ylim = c(0, 1), ref = 0.9, pos = "bottomleft")

# Page 4: time per iteration vs m
set_par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.6, 1))
for (pb in unique(timing$problem)) {
  sub <- timing[timing$problem == pb, ]
  plot(sub$m, sub$ms, type = "b", pch = 21, bg = col_new, col = col_new, lwd = 2,
       ylim = c(0, max(sub$ms)), xlab = "number of factors m (fixed)", ylab = "ms per iteration",
       main = pb)
}
dev.off()
cat("\nWritten:", normalizePath(file.path(out_dir, "epsilon_sensitivity.pdf")), "and",
    normalizePath(file.path(out_dir, "epsilon_sensitivity_summary.csv")), "\n")
