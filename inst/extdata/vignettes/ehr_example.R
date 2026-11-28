# The simulated EHR + TWAS study used by the FMGPT tutorial and vignettes:
#   make_ehr_example()  simulates genotypes, expression, phenotypes and the truth
#   predixcan_grex()    trains elastic-net expression weights and imputes GReX
#   twas_scan()         runs the univariate TWAS of every gene x phenotype
# make_ehr_example() needs FMGPT; predixcan_grex() needs glmnet; twas_scan()
# needs MASS for count phenotypes.

# 4 TWAS loci (A-D) of 8 genes with 8 cis-SNPs each, strong LD, a reference
# panel of n1 = 300 and an EHR cohort of n2 = 3000 with 12 phenotypes driven by
# a cardio-inflammatory and a metabolic axis. Causal genes: A3 (both axes,
# opposite signs), B6 (cardio-inflammatory), C2 (metabolic), C5
# (cardio-inflammatory); locus D is null.
make_ehr_example <- function(seed = 2026, n1 = 300, n2 = 3000, genes_per_locus = 8,
                             snps_per_gene = 8, h2_expr = 0.2, effect = 1) {
  set.seed(seed)
  loci <- c("A", "B", "C", "D")
  geno <- simulate_fmgpt(n1 = n1, n2 = n2, n_regions = length(loci),
                         genes_per_region = genes_per_locus, snps_per_gene = snps_per_gene,
                         rho_within = 0.7, rho_between = 0.5, h2_expr = h2_expr, q = 2, m = 1)
  genes <- paste0(rep(loci, each = genes_per_locus), seq_len(genes_per_locus))
  colnames(geno$X_ref) <- colnames(geno$grex_gwas) <- genes
  snp_gene <- genes[geno$snp_gene]
  colnames(geno$Z_ref) <- colnames(geno$Z_gwas) <- sprintf("rs%04d", seq_along(snp_gene))

  types <- c(afib = "binary", mi = "binary", ulcerative_colitis = "binary",
             crp = "continuous", cardiology_visits = "count",
             bmi = "continuous", hba1c = "continuous", hypothyroidism = "binary",
             gallstones = "binary", prescriptions = "count",
             hypertension = "binary", migraine = "binary")
  traits <- names(types)
  Lambda <- matrix(0, length(traits), 2, dimnames = list(traits, c("cardio_inflam", "metabolic")))
  Lambda[c("afib", "mi", "ulcerative_colitis", "crp", "cardiology_visits", "hypertension"), 1] <-
    c(1.0, 1.1, 0.8, 0.9, 0.6, 0.7)
  Lambda[c("bmi", "hba1c", "hypothyroidism", "gallstones", "prescriptions", "hypertension"), 2] <-
    c(0.9, 0.8, 1.0, 0.9, 0.5, 0.6)
  B <- matrix(0, length(genes), 2, dimnames = list(genes, colnames(Lambda)))
  B["A3", ] <- c(0.30, -0.30)
  B["B6", 1] <- 0.35
  B["C2", 2] <- 0.35
  B["C5", 1] <- 0.25
  B <- B * effect
  covariates <- cbind(age = rnorm(n2, 58, 8), sex = rbinom(n2, 1, 0.5))
  alpha <- rbind(age = c(0.4, 0.1), sex = c(0.2, -0.3))
  F_mat <- scale(geno$grex_gwas) %*% B + scale(covariates) %*% alpha +
    matrix(rnorm(n2 * 2), n2, 2)
  prev <- c(afib = 0.12, mi = 0.10, ulcerative_colitis = 0.08, hypothyroidism = 0.12,
            gallstones = 0.10, hypertension = 0.30, migraine = 0.15)
  r <- c(cardiology_visits = 2, prescriptions = 4)
  mu <- setNames(numeric(length(traits)), traits)
  mu[names(prev)] <- qlogis(prev)
  mu[names(r)] <- log(c(1.5, 6) / r)
  theta <- tcrossprod(F_mat, Lambda) + rep(mu, each = n2)
  Y <- sapply(traits, function(k) switch(types[[k]],
    continuous = theta[, k] + rnorm(n2, 0, sqrt(0.6)),
    binary = rbinom(n2, 1, plogis(theta[, k])),
    count = rnbinom(n2, size = r[[k]], prob = 1 - plogis(theta[, k]))))

  # Truth on the scale fmgpt() reports: continuous phenotypes are standardized,
  # binary and count phenotypes stay on the logit scale.
  Lambda_model <- Lambda
  cont <- types == "continuous"
  Lambda_model[cont, ] <- Lambda[cont, ] / apply(Y[, cont], 2, sd)
  list(Y = Y, response_types = unname(types), covariates = covariates,
       Z_ref = geno$Z_ref, X_ref = geno$X_ref, Z_gwas = geno$Z_gwas, snp_gene = snp_gene,
       locus = setNames(rep(loci, each = genes_per_locus), genes),
       truth = list(B = B, Lambda = Lambda, Lambda_model = Lambda_model,
                    gene_trait = B %*% t(Lambda_model), causal = rowSums(B != 0) > 0,
                    grex_gwas = geno$grex_gwas, F_mat = F_mat, r = r, mu = mu))
}

# Elastic-net expression weights (PredictDB-style) trained in the reference
# panel, then GReX imputed in the EHR cohort
predixcan_grex <- function(Z_ref, X_ref, Z_gwas, snp_gene, seed = 1) {
  set.seed(seed)
  Zr <- scale(Z_ref)
  Zg <- scale(Z_gwas, center = attr(Zr, "scaled:center"), scale = attr(Zr, "scaled:scale"))
  sapply(setNames(colnames(X_ref), colnames(X_ref)), function(g) {
    S <- which(snp_gene == g)
    cv <- cv.glmnet(Zr[, S], X_ref[, g], alpha = 0.5, nfolds = 10)
    drop(predict(cv, Zg[, S], s = "lambda.min"))
  })
}

# Univariate TWAS: every gene against every phenotype, adjusted for covariates
twas_scan <- function(Y, types, X, covariates) {
  P <- sapply(seq_len(ncol(Y)), function(k) apply(X, 2, function(x) {
    if (sd(x) < 1e-8) return(NA)
    d <- data.frame(y = Y[, k], x = as.vector(scale(x)), covariates)
    f <- switch(types[k],
                continuous = lm(y ~ ., d),
                binary = glm(y ~ ., binomial, d),
                count = MASS::glm.nb(y ~ ., d))
    summary(f)$coefficients["x", 4]
  }))
  dimnames(P) <- list(colnames(X), colnames(Y))
  P
}
