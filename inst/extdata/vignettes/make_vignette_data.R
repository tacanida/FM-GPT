# Creates the pre-computed results that the FMGPT vignettes read, so the
# vignettes (and R CMD check) never run an MCMC chain:
#
#   ehr_example.rds   the simulated EHR + TWAS study (see ehr_example.R): phenotypes, covariates,
#                     elastic-net GReX, univariate TWAS p-values and the truth
#   fit_A.rds ...     the FM-GPT fits of loci A-D (default settings, plug-in
#   fit_D.rds         GReX, with posterior predictive checks), thinned to 1000
#                     draws and trimmed to the factor columns the chain used;
#                     the sampler state is dropped
#   summaries.rds     compact summaries of every other fit (three chains, a
#                     locus with two near-collinear genes,
#                     GReX modes, truncation rules, fixed m, covariates,
#                     Polya-Gamma sampler, priors)
#   replicates.rds    the replicate study: per-dataset PIPs, TWAS p-values,
#                     aligned factor summaries and the truth on each fit's scale
#
# Run from the package root, with FMGPT installed:
#   Rscript inst/extdata/vignettes/make_vignette_data.R
# Needs glmnet and MASS. It makes about 50 fits of 3000 iterations (about
# 5 minutes on 20+ cores; parallel workers are forked, so 1 core on Windows).
# Set FMGPT_VIGNETTE_CACHE to a directory to keep the full fits between runs;
# existing fits there are reused. Re-run after any change that alters the
# sampler's output, then rebuild the package.

suppressPackageStartupMessages({
  library(FMGPT)
  library(glmnet)   # PrediXcan-style expression weights
  library(MASS)     # negative binomial GLM for the univariate TWAS of counts
  library(parallel)
})
out_dir <- file.path("inst", "extdata", "vignettes")
stopifnot(dir.exists(out_dir))
source(file.path(out_dir, "truth.R"))

n_iter <- 3000
burnin <- 1000
n_reps <- 10
n_cores <- if (.Platform$OS.type == "windows") 1L else max(1L, detectCores() - 1L)
cache_dir <- Sys.getenv("FMGPT_VIGNETTE_CACHE", file.path(tempdir(), "fmgpt-vignette-fits"))
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# Run a named list of jobs in parallel; each result is cached as <name>.rds.
# Each job sets its own seed, so results do not depend on the number of cores.
run_jobs <- function(jobs) {
  path <- file.path(cache_dir, paste0(names(jobs), ".rds"))
  todo <- which(!file.exists(path))
  if (length(todo)) {
    message("Fitting ", length(todo), " model(s) on ", n_cores, " core(s)")
    res <- mclapply(jobs[todo], function(f) f(), mc.cores = n_cores, mc.preschedule = FALSE)
    for (i in seq_along(todo)) {
      if (inherits(res[[i]], "try-error")) stop("Job ", names(jobs)[todo[i]], " failed: ", res[[i]])
      saveRDS(res[[i]], path[todo[i]])
    }
  }
  setNames(lapply(path, readRDS), names(jobs))
}

# ---- The simulated study ------------------------------------------------------
source(file.path(out_dir, "ehr_example.R"))   # make_ehr_example(), predixcan_grex(), twas_scan()

ehr <- make_ehr_example()
Y <- ehr$Y
types <- ehr$response_types
loci <- unique(ehr$locus)
X_en <- predixcan_grex(ehr$Z_ref, ehr$X_ref, ehr$Z_gwas, ehr$snp_gene)
P_twas <- twas_scan(Y, types, X_en, ehr$covariates)
fisher_p <- apply(P_twas, 1, function(p) pchisq(-2 * sum(log(p), na.rm = TRUE),
                                                 2 * sum(!is.na(p)), lower.tail = FALSE))

# ---- Fits ---------------------------------------------------------------------
locus_genes <- function(L, X = X_en) {   # genes of a locus with an expression model
  g <- names(ehr$locus)[ehr$locus == L]
  g[apply(X[, g, drop = FALSE], 2, sd) > 1e-8]
}
fit_locus <- function(L, X = X_en, seed = 1, ...) function() {
  set.seed(seed)
  fmgpt(Y, types, X_hat = X[, locus_genes(L, X), drop = FALSE],
        covariates = ehr$covariates, n_iter = n_iter, burnin = burnin, ...)
}
gx <- function(L) {   # joint-mode inputs for a locus
  g <- names(ehr$locus)[ehr$locus == L]
  s <- ehr$snp_gene %in% g
  list(Z_ref = ehr$Z_ref[, s], X_ref = ehr$X_ref[, g], Z_gwas = ehr$Z_gwas[, s],
       snp_gene = ehr$snp_gene[s])
}
fit_joint <- function(L, seed = 1, ...) function() {
  set.seed(seed)
  d <- gx(L)
  fmgpt(Y, types, Z_ref = d$Z_ref, X_ref = d$X_ref, Z_gwas = d$Z_gwas,
        snp_gene = d$snp_gene, covariates = ehr$covariates,
        n_iter = n_iter, burnin = burnin, ...)
}
fit_two_stage <- function(L, seed = 1) function() {
  set.seed(seed)
  d <- gx(L)
  w <- fit_grex_weights(d$Z_ref, d$X_ref, d$snp_gene, Z_gwas = d$Z_gwas, n_iter = 2000)
  fit <- fmgpt(Y, types, X_hat = w$X_hat, covariates = ehr$covariates,
               n_iter = n_iter, burnin = burnin)
  fit$X_hat <- w$X_hat
  fit
}
trunc_grid <- list(   # (truncation, epsilon, min_loadings, add_init)
  std_0.1      = list(truncation = "standardized", epsilon = 0.1, min_loadings = 2, add_init = "zero"),
  std_0.3      = list(truncation = "standardized", epsilon = 0.3, min_loadings = 2, add_init = "zero"),
  raw_0.1      = list(truncation = "raw", epsilon = 0.1, min_loadings = 2, add_init = "zero"),
  raw_0.5      = list(truncation = "raw", epsilon = 0.5, min_loadings = 2, add_init = "zero"),
  original_0.4 = list(truncation = "raw", epsilon = 0.4, min_loadings = 1, add_init = "prior"))
trunc_jobs <- unlist(lapply(names(trunc_grid), function(nm) lapply(1:2, function(ch) {
  a <- trunc_grid[[nm]]
  function() {
    warned <- FALSE   # record (and silence) the quasi-separation warning
    f <- withCallingHandlers(
      fit_locus("A", seed = 10 + ch, truncation = a$truncation, epsilon = a$epsilon,
                min_loadings = a$min_loadings, add_init = a$add_init)(),
      warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
    f$separation_warning <- warned
    f
  }
})), recursive = FALSE)
names(trunc_jobs) <- paste0("trunc_", rep(names(trunc_grid), each = 2), "_chain", 1:2)

# Locus C with C2b, a gene whose GReX correlates 0.9995 with C2's, as for two
# genes whose expression models rest on the same eQTLs (vignette 3, credible sets).
fit_proxy_C <- function() {
  set.seed(77)
  x <- drop(scale(X_en[, "C2"]))
  X <- cbind(X_en[, locus_genes("C")], C2b = x + rnorm(length(x), 0, sqrt(1 / 0.9995^2 - 1)))
  set.seed(1)
  fmgpt(Y, types, X_hat = X, covariates = ehr$covariates, n_iter = n_iter, burnin = burnin)
}

fits <- run_jobs(setNames(lapply(loci, function(L) fit_locus(L, ppc = TRUE)), paste0("main_", loci)))
names(fits) <- loci
sfits <- run_jobs(c(
  list(chains_C = fit_locus("C", n_chains = 3), proxy_C = fit_proxy_C),
  setNames(lapply(loci, fit_joint), paste0("joint_", loci)),
  setNames(lapply(loci, fit_two_stage), paste0("twostage_", loci)),
  setNames(lapply(loci, function(L) fit_locus(L, X = ehr$truth$grex_gwas)), paste0("oracle_", loci)),
  trunc_jobs,
  list(mfixed2_A = fit_locus("A", m_fixed = 2),
       mfixed4_A = fit_locus("A", m_fixed = 4),
       minit1_A  = fit_locus("A", m_init = 1),
       covnone_A = function() { set.seed(1)
         fmgpt(Y, types, X_hat = X_en[, locus_genes("A")], n_iter = n_iter, burnin = burnin) },
       covtrait_A = fit_locus("A", covariate_level = "trait"),
       hybrid_A = fit_locus("A", pg_sampler = "hybrid"),
       sparse_C = fit_locus("C", priors = fmgpt_priors(pi1_beta = c(1, 7))))))

# ---- Replicate study ------------------------------------------------------------
# The whole pipeline on new datasets with the same design. Only what the
# vignette needs is kept: PIPs, TWAS p-values, aligned factor summaries (no
# draws) and each dataset's truth on the fit's scale.
rep_job <- function(rep) function() {
  d <- make_ehr_example(seed = 5000 + rep)
  Xr <- predixcan_grex(d$Z_ref, d$X_ref, d$Z_gwas, d$snp_gene, seed = rep)
  P <- twas_scan(d$Y, d$response_types, Xr, d$covariates)
  per_locus <- lapply(setNames(unique(d$locus), unique(d$locus)), function(L) {
    g <- names(d$locus)[d$locus == L]
    g <- g[apply(Xr[, g, drop = FALSE], 2, sd) > 1e-8]
    set.seed(rep)
    f <- fmgpt(d$Y, d$response_types, X_hat = Xr[, g], covariates = d$covariates,
               n_iter = n_iter, burnin = burnin)
    af <- align_factors(f, k = 2)
    list(pip = pip(f), af = list(Lambda = af$Lambda, B = af$B),
         target = target_truth(d$truth, d$covariates, Xr, g))
  })
  pp <- unlist(lapply(unname(per_locus), `[[`, "pip"))
  p_all <- setNames(numeric(nrow(P)), rownames(P))
  p_all[names(pp)] <- pp
  list(pip = p_all, min_p = apply(P, 1, min, na.rm = TRUE), n_tests = sum(!is.na(P)),
       causal = d$truth$causal, loci = per_locus)
}
reps <- if (n_reps > 0) run_jobs(setNames(lapply(seq_len(n_reps), rep_job),
                                          paste0("replicate_", seq_len(n_reps)))) else list()

# ---- Save -----------------------------------------------------------------------
# A fit for the vignettes: every 2nd retained draw, factor columns trimmed to
# the largest truncation level the chain reached, no sampler state.
trim_fit <- function(f, every = 2) {
  keep <- seq(1, length(f$draws$m), by = every)
  m_used <- max(f$draws$m)
  f$draws <- lapply(f$draws, function(x) {
    if (is.null(dim(x))) return(if (length(x) == length(f$draws$m)) x[keep] else x)
    idx <- rep(list(TRUE), length(dim(x)))
    idx[[1]] <- keep
    if (length(dim(x)) == 3) idx[[3]] <- seq_len(min(m_used, dim(x)[3]))
    do.call(`[`, c(list(x), idx, drop = FALSE))
  })
  f$state <- NULL
  f$settings$thin <- f$settings$thin * every
  f
}

# A compact summary of a fit: what the vignettes compare between settings
fit_summary <- function(f) {
  bin <- f$response_types == "binary"
  disc <- f$response_types != "continuous"
  cnt <- f$response_types == "count"
  af <- align_factors(f, k = 2)
  causal_g <- intersect(names(which(ehr$truth$causal)), f$gene_names)
  list(gene_names = f$gene_names, mode = f$mode,
       settings = f$settings,
       pip = pip(f),
       m = as.integer(f$draws$m),
       factor_variance = summary(f)$factor_variance,
       gene_trait = gene_trait_effects(f)[c("mean", "lower", "upper")],
       aligned = af[c("Lambda", "B", "share")],
       max_binary_h2 = apply(f$draws$communality[, bin, drop = FALSE], 1, max),
       max_discrete_loading = apply(f$draws$Lambda[, disc, , drop = FALSE], 1,
                                    function(x) max(abs(x), na.rm = TRUE)),
       r = colMeans(f$draws$r[, cnt, drop = FALSE]),
       separation_warning = isTRUE(f$separation_warning),
       credible_sets = credible_sets(f),
       coinclusion = coinclusion(f),
       chains = if (isTRUE(f$settings$n_chains > 1)) list(
         convergence = convergence(f),
         gene_trait = lapply(split(seq_along(f$draws$m), f$draws$chain), function(i) {
           g <- f
           g$draws <- FMGPT:::subset_draws(f$draws, i)
           g$draws$chain <- NULL
           gene_trait_effects(g)$mean
         })),
       X_hat = if (!is.null(f$X_hat)) list(
         sd = apply(f$X_hat, 2, sd),
         cor_true = diag(cor(f$X_hat, ehr$truth$grex_gwas[, colnames(f$X_hat)])),
         causal = f$X_hat[, causal_g, drop = FALSE]))
}

ehr_out <- list(
  Y = Y, response_types = types, covariates = ehr$covariates, locus = ehr$locus,
  snp_gene = ehr$snp_gene,
  dims = sapply(ehr[c("Y", "Z_ref", "X_ref", "Z_gwas", "covariates")], dim),
  X_en = X_en, P_twas = P_twas, fisher_p = fisher_p, truth = ehr$truth,
  settings = list(n_iter = n_iter, burnin = burnin, n_reps = n_reps,
                  FMGPT_version = as.character(packageVersion("FMGPT"))))
saveRDS(ehr_out, file.path(out_dir, "ehr_example.rds"), compress = "xz")
for (L in loci) saveRDS(trim_fit(fits[[L]]), file.path(out_dir, paste0("fit_", L, ".rds")),
                        compress = "xz")
saveRDS(lapply(sfits, fit_summary), file.path(out_dir, "summaries.rds"), compress = "xz")
saveRDS(reps, file.path(out_dir, "replicates.rds"), compress = "xz")
message("Saved to ", out_dir, ":")
print(data.frame(MB = round(file.size(list.files(out_dir, "\\.rds$", full.names = TRUE)) / 1e6, 2),
                 row.names = list.files(out_dir, "\\.rds$")))
