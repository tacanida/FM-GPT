# Fit FM-GPT to the bundled example dataset and compare every output with the
# known ground truth. Takes about a minute.
#
# Ground truth (see inst/extdata/make_fmgpt_example.R):
#   causal genes: gene2 -> factor 1;  gene5 -> factors 1 and 2
#   factor 1 loads y1 (continuous), y3 (binary), y5 (count)
#   factor 2 loads y2 (continuous), y4 (binary, negative loading), y6 (count)
#   covariates: age -> factor 1, sex -> factor 2
library(FMGPT)
set.seed(1)

path <- system.file("extdata", "fmgpt_example.rds", package = "FMGPT")
if (path == "") path <- "inst/extdata/fmgpt_example.rds"   # running from the source tree
ex <- readRDS(path)
d <- ex$data
truth <- ex$truth
cat(ex$description, "\n\n")

# Aligned factors are identified only up to order and sign. To compare them
# with the truth, match each true factor to the aligned column with the
# largest |inner product| of loadings.
match_to_truth <- function(est, true) {
  ip <- crossprod(true, est)                 # true x estimated
  cols <- apply(abs(ip), 1, which.max)
  list(cols = cols, signs = sign(ip[cbind(seq_along(cols), cols)]))
}

# ---------------------------------------------------------------------------
# Part 1: plug-in mode with the true GReX, adjusting for covariates
# ---------------------------------------------------------------------------
fit <- fmgpt(d$Y, d$response_types, X_hat = d$X_hat, covariates = d$covariates,
             n_iter = 3000, burnin = 1000)
print(fit)

cat("\n== 1. Gene PIPs (truth: gene2 and gene5 causal) ==\n")
pips <- pip(fit)
print(data.frame(pip = round(pips, 3), causal = truth$causal))
cat("Selected at Bayesian FDR 0.1:", names(pips)[pips >= bfdr(pips, 0.1)], "\n")

cat("\n== 2. Number of factors (truth: 2) ==\n")
fit_summary <- summary(fit)
cat("Share of loading variance by eigen-direction:",
    round(head(fit_summary$factor_variance, 4), 3), "\n")

cat("\n== 3. Gene-by-phenotype effects B Lambda' (rotation invariant) ==\n")
gte <- gene_trait_effects(fit)
cat("Estimate (causal genes):\n"); print(round(gte$mean[truth$causal, ], 2))
cat("Truth:\n"); print(round(truth$gene_trait[truth$causal, ], 2))
cat("Correlation over all genes x phenotypes:",
    round(cor(as.vector(gte$mean), as.vector(truth$gene_trait)), 3), "\n")
cat("Share of the 36 true values inside the 95% credible intervals:",
    round(mean(truth$gene_trait >= gte$lower & truth$gene_trait <= gte$upper), 3), "\n")

cat("\n== 4. Loadings and gene effects per factor ==\n")
# align_factors() rotates every draw onto a common varimax reference (no truth
# needed); here the aligned columns are then matched to the true factors.
af <- align_factors(fit)
print(af)
al <- match_to_truth(af$Lambda$mean, truth$Lambda)
L_hat <- sweep(af$Lambda$mean[, al$cols, drop = FALSE], 2, al$signs, `*`)
B_hat <- sweep(af$B$mean[, al$cols, drop = FALSE], 2, al$signs, `*`)
colnames(L_hat) <- colnames(B_hat) <- paste0(colnames(truth$Lambda), "_est")
print(cbind(round(L_hat, 2), round(truth$Lambda, 2)))
print(cbind(round(B_hat, 2), truth$B))

cat("\n== 5. Covariate-by-phenotype effects alpha Lambda' (rotation invariant) ==\n")
cte <- covariate_trait_effects(fit)
cat("Estimate:\n"); print(round(cte$mean, 2))
cat("Truth:\n"); print(round(truth$alpha %*% t(truth$Lambda), 2))

cat("\n== 6. Phenotype-level parameters: posterior mean [95% CI] vs truth ==\n")
ci <- function(x) sprintf("%6.2f [%5.2f, %5.2f]", mean(x), quantile(x, 0.025), quantile(x, 0.975))
tab <- rbind(
  data.frame(parameter = paste0("mu_", names(truth$mu)),
             estimate = apply(fit$draws$mu, 2, ci), truth = round(truth$mu, 2)),
  data.frame(parameter = paste0("r_", names(truth$r)),
             estimate = apply(fit$draws$r[, 5:6], 2, ci), truth = truth$r),
  data.frame(parameter = paste0("tau2_", names(truth$tau2)),
             estimate = apply(fit$draws$tau2[, 1:2], 2, ci), truth = round(truth$tau2, 2)))
print(tab, row.names = FALSE)
cat("For counts, mu and r trade off against each other; their combination, the\n",
    "mean count r * exp(mu + ...), is well determined.\n")

# ---------------------------------------------------------------------------
# Part 2: joint mode -- estimate the cis-SNP weights from the reference panel
# ---------------------------------------------------------------------------
fit_joint <- fmgpt(d$Y, d$response_types, Z_ref = d$Z_ref, X_ref = d$X_ref,
                   Z_gwas = d$Z_gwas, snp_gene = d$snp_gene, covariates = d$covariates,
                   n_iter = 3000, burnin = 1000)
cat("\n== 7. Joint mode ==\n")
print(data.frame(pip_joint = round(pip(fit_joint), 3), causal = truth$causal))
cat("Correlation of estimated with true GReX, per gene:\n")
print(round(diag(cor(fit_joint$X_hat, truth$grex_gwas)), 3))
cat("Correlation of estimated with true cis-SNP weights:",
    round(cor(fit_joint$gamma, truth$gamma), 3), "\n")

# Two-stage comparison: weights from the reference panel only
w <- fit_grex_weights(d$Z_ref, d$X_ref, d$snp_gene, d$Z_gwas, n_iter = 2000)
cat("Two-stage GReX correlation, per gene:\n")
print(round(diag(cor(w$X_hat, truth$grex_gwas)), 3))

# ---------------------------------------------------------------------------
# Part 3: graphics, written to fmgpt_example_plots.pdf
# ---------------------------------------------------------------------------
# Figures 1-5 use the package's plotting functions and need no ground truth;
# figures 6-7 compare with the truth and are specific to this example.
# The number of factors at each retained (post-burn-in) draw is fit$draws$m:
#   plot(fit$draws$m, type = "s")      # or plot_trace(fit, which = "m")
pdf_file <- "fmgpt_example_plots.pdf"
pdf(pdf_file, width = 11, height = 8.5)

# Figure 1: trace plots, including B Lambda' for the two largest effects and the
# running gene PIPs
plot_trace(fit)

# Figure 2: gene PIPs with the BFDR cut-off; how many factors?
plot_pip(fit, alpha = 0.1)
plot_factors(fit)

# Figure 3: rotation-invariant effects of genes and covariates on phenotypes
op <- par(mfrow = c(1, 2))
plot_effects(fit, genes = fit$gene_names)        # all 6 genes
plot_effects(fit, type = "covariate")
par(op)

# Figure 4: gene -> factor -> phenotype paths for the BFDR-selected genes; edges
# whose 95% credible interval includes zero are hidden. The second version shows
# all genes and the covariates, with non-significant edges dashed.
plot_paths(fit, aligned = af)
plot_paths(fit, aligned = af, genes = fit$gene_names, covariates = TRUE,
           hide_nonsignificant = FALSE)

# Figure 5: per-factor loadings, gene effects and covariate effects (aligned)
plot_loadings(fit, aligned = af)

# --- comparisons with the truth (example-specific) --------------------------
ink2 <- "#52514e"; grid_col <- "#e1e0d9"; surface <- "#fcfcfb"
col_blue <- "#2a78d6"; col_orange <- "#eb6834"; col_null <- "#b8b7b1"
set_par <- function(...) {
  par(bg = surface, fg = ink2, col.axis = ink2, col.lab = ink2, font.main = 1,
      cex.main = 1, las = 1, tcl = -0.2, mgp = c(2, 0.5, 0), bty = "n", ...)
}

# Figure 6: B Lambda' estimate vs truth with 95% credible intervals
op <- set_par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3, 1))
tv <- as.vector(truth$gene_trait); ev <- as.vector(gte$mean)
lo95 <- as.vector(gte$lower); hi95 <- as.vector(gte$upper)
causal_cell <- rep(truth$causal, times = ncol(gte$mean))
lim <- range(c(tv, lo95, hi95))
plot(tv, ev, type = "n", xlim = lim, ylim = lim, xlab = "true effect", ylab = "posterior mean (95% CrI)",
     main = "Gene -> phenotype effects B Lambda': estimate vs truth (36 gene-phenotype pairs)")
abline(0, 1, col = grid_col, lwd = 2); abline(h = 0, v = 0, col = grid_col)
segments(tv, lo95, tv, hi95, col = ifelse(causal_cell, col_blue, col_null), lwd = 2)
points(tv, ev, pch = 21, cex = 1.4, bg = ifelse(causal_cell, col_blue, col_null), col = surface, lwd = 2)
big <- abs(tv) >= 0.5        # label only the largest effects to avoid collisions
text(tv[big], ev[big], paste(rep(rownames(gte$mean), 6), rep(colnames(gte$mean), each = 6), sep = "->")[big],
     pos = 4, cex = 0.75, col = ink2)
legend("topleft", c("causal gene (truth)", "null gene (truth)"), pch = 21, pt.bg = c(col_blue, col_null),
       col = surface, pt.cex = 1.4, bty = "n", text.col = ink2)

# Figure 7: joint vs two-stage GReX
set_par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
acc <- rbind(joint = diag(cor(fit_joint$X_hat, truth$grex_gwas)),
             two_stage = diag(cor(w$X_hat, truth$grex_gwas)))
barplot(acc, beside = TRUE, col = c(col_blue, col_orange), border = NA, ylim = c(0, 1.1),
        main = "GReX accuracy: cor(estimate, truth)", ylab = "correlation")
legend("top", c("joint", "two-stage"), fill = c(col_blue, col_orange), border = NA, bty = "n",
       horiz = TRUE, text.col = ink2)
gcausal <- truth$causal[d$snp_gene]
plot(truth$gamma, fit_joint$gamma, pch = 21, cex = 1.3, bg = ifelse(gcausal, col_blue, col_null),
     col = surface, xlab = "true cis-SNP weight", ylab = "posterior mean (joint)",
     main = "cis-SNP weights gamma (standardized scale)")
abline(0, 1, col = grid_col, lwd = 2)
legend("topleft", c("SNP of a causal gene", "SNP of a null gene"), pch = 21,
       pt.bg = c(col_blue, col_null), col = surface, bty = "n", text.col = ink2)
plot(truth$grex_gwas[, "gene5"], fit_joint$X_hat[, "gene5"], pch = 16, cex = 0.5,
     col = adjustcolor(col_blue, 0.4), xlab = "true GReX", ylab = "estimated GReX (joint)",
     main = sprintf("gene5 GReX in the GWAS sample (r = %.3f)", acc["joint", "gene5"]))
par(op)
dev.off()
cat("\nPlots written to", normalizePath(pdf_file), "\n")
