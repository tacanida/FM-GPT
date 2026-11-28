# Creates inst/extdata/fmgpt_example.rds: a small dataset with a hand-picked,
# easy-to-read ground truth for checking FM-GPT output.
#
#   Region: 6 genes x 5 cis-SNPs, n1 = 150 reference samples, n2 = 1000 GWAS samples
#   Phenotypes: y1, y2 continuous | y3, y4 binary | y5, y6 negative-binomial counts
#   Factors: factor 1 -> y1, y3, y5;  factor 2 -> y2, y4, y6
#   Causal genes: gene2 -> factor 1 only;  gene5 -> factors 1 and 2 (pleiotropic)
#   Covariates: age -> factor 1, sex -> factor 2 (not subject to selection)
#
# Run from the package root:  Rscript inst/extdata/make_fmgpt_example.R
library(FMGPT)
set.seed(2026)

# 1. Genotypes, cis-SNP weights and expression (Equation 1) -------------------
geno <- simulate_fmgpt(n1 = 150, n2 = 1000, n_regions = 1, genes_per_region = 6,
                       snps_per_gene = 5, rho_within = 0.6, rho_between = 0.3,
                       h2_expr = 0.3, q = 2, m = 1)
Z_ref <- geno$Z_ref; Z_gwas <- geno$Z_gwas; X_ref <- geno$X_ref
snp_gene <- geno$snp_gene
grex <- geno$grex_gwas                       # true GReX in the GWAS sample
n2 <- nrow(Z_gwas); p <- ncol(X_ref)
colnames(Z_ref) <- colnames(Z_gwas) <- paste0("snp", seq_len(ncol(Z_ref)), "_gene", snp_gene)

# 2. Gene effects on factors (Equation 2), on the standardized-GReX scale ------
B <- matrix(0, p, 2, dimnames = list(colnames(X_ref), c("factor1", "factor2")))
B["gene2", "factor1"] <- 0.50
B["gene5", ] <- c(0.35, 0.50)

# Covariates: standardized age and sex (0/1); effects on the factors
age <- rnorm(n2, 55, 8)
sex <- rbinom(n2, 1, 0.5)
covariates <- cbind(age = age, sex = sex)
C_std <- scale(covariates)
alpha <- rbind(age = c(0.40, 0), sex = c(0, -0.50))   # per SD of each covariate
colnames(alpha) <- colnames(B)

X_std <- scale(grex)
F_mat <- X_std %*% B + C_std %*% alpha + matrix(rnorm(n2 * 2), n2, 2)   # residual covariance I

# 3. Loadings, intercepts and phenotypes (Equations 3-4) ----------------------
types <- c("continuous", "continuous", "binary", "binary", "count", "count")
Lambda <- matrix(0, 6, 2, dimnames = list(paste0("y", 1:6), colnames(B)))
Lambda[c("y1", "y3", "y5"), "factor1"] <- c(1.0, 1.2, 0.8)
Lambda[c("y2", "y4", "y6"), "factor2"] <- c(1.0, -1.2, 0.8)
r <- c(y5 = 8, y6 = 8)
mu <- c(y1 = 0, y2 = 0, y3 = qlogis(0.3), y4 = qlogis(0.2), y5 = log(4 / 8), y6 = log(6 / 8))
tau2 <- c(y1 = 0.5, y2 = 0.5)

theta <- tcrossprod(F_mat, Lambda) + rep(mu, each = n2)
Y <- cbind(
  y1 = theta[, 1] + rnorm(n2, 0, sqrt(tau2[1])),
  y2 = theta[, 2] + rnorm(n2, 0, sqrt(tau2[2])),
  y3 = rbinom(n2, 1, plogis(theta[, 3])),
  y4 = rbinom(n2, 1, plogis(theta[, 4])),
  y5 = rnbinom(n2, size = r[1], prob = 1 - plogis(theta[, 5])),
  y6 = rnbinom(n2, size = r[2], prob = 1 - plogis(theta[, 6])))

# 4. Truth on the scale FM-GPT reports ----------------------------------------
# fmgpt() standardizes continuous phenotypes, GReX (plug-in mode), covariates,
# and, in joint mode, genotypes and reference expression. Values below are
# converted to those scales so they can be compared with output directly.
sd_y <- apply(Y, 2, sd)
cont <- types == "continuous"
Lambda_model <- Lambda
Lambda_model[cont, ] <- Lambda[cont, ] / sd_y[cont]
mu_model <- mu
mu_model[cont] <- (mu[cont] - colMeans(Y)[cont]) / sd_y[cont]
gamma_model <- geno$gamma * apply(Z_ref, 2, sd) / apply(X_ref, 2, sd)[snp_gene]

truth <- list(
  causal = setNames(rowSums(B != 0) > 0, rownames(B)),
  B = B, Lambda = Lambda_model, Lambda_raw = Lambda,
  gene_trait = B %*% t(Lambda_model),          # rotation-invariant B Lambda'
  mu = mu_model, r = r,
  tau2 = tau2 / sd_y[cont]^2,                  # standardized-phenotype scale
  alpha = alpha, n_factors = 2,
  gamma = gamma_model,                          # standardized Z and X_ref scale
  grex_gwas = grex, F_mat = F_mat)

fmgpt_example <- list(
  data = list(Y = Y, response_types = types, X_hat = grex, Z_ref = Z_ref, X_ref = X_ref,
              Z_gwas = Z_gwas, snp_gene = snp_gene, covariates = covariates),
  truth = truth,
  description = paste(
    "FM-GPT example: 1 region, 6 genes x 5 cis-SNPs, n1 = 150, n2 = 1000, q = 6",
    "(2 continuous, 2 binary, 2 count), 2 factors. gene2 -> factor 1;",
    "gene5 -> factors 1 and 2; factor 1 loads y1, y3, y5; factor 2 loads y2, y4, y6;",
    "age -> factor 1, sex -> factor 2. Created by inst/extdata/make_fmgpt_example.R."))

saveRDS(fmgpt_example, "inst/extdata/fmgpt_example.rds")
cat("Saved inst/extdata/fmgpt_example.rds\n")
cat("Binary prevalence:", round(colMeans(Y[, 3:4]), 2), " count means:", round(colMeans(Y[, 5:6]), 1), "\n")
