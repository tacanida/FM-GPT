# Example: one replicate of a simulation similar to Scenario 1 of the FM-GPT
# paper (continuous outcomes, one latent factor), using the 0.2 interface.
library(FMGPT)
library(pROC)
set.seed(1)

n_regions <- 10
sim <- simulate_fmgpt(n1 = 250, n2 = 5000, n_regions = n_regions, genes_per_region = 10,
                      snps_per_gene = 10, q = 50, m = 1, n_causal_per_region = 1,
                      h2_expr = 0.1, h2_factor = 0.05)

# Stage 1: impute GReX from the reference panel with cis-SNPs only
w <- fit_grex_weights(sim$Z_ref, sim$X_ref, sim$snp_gene, sim$Z_gwas, n_iter = 3000)

# Stage 2: fine-map each region separately
fits <- lapply(seq_len(n_regions), function(r) {
  genes <- which(sim$gene_region == r)
  fmgpt(sim$Y, sim$response_types, X_hat = w$X_hat[, genes], n_iter = 3000, burnin = 1000)
})
# Alternatively, the joint model for region r:
# genes <- which(sim$gene_region == r); snps <- which(sim$snp_region == r)
# fmgpt(sim$Y, sim$response_types, Z_ref = sim$Z_ref[, snps], X_ref = sim$X_ref[, genes],
#       Z_gwas = sim$Z_gwas[, snps], snp_gene = match(sim$snp_gene[snps], genes))

pips <- pip(fits)                     # pooled over regions
auc(roc(as.numeric(sim$causal), pips))

selected <- pips >= bfdr(pips, 0.1)
c(power = sum(selected & sim$causal) / sum(sim$causal),
  fdr = if (any(selected)) sum(selected & !sim$causal) / sum(selected) else 0)
