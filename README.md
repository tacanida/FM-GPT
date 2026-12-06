# FM-GPT

**FM-GPT** (**F**ine-**M**apping of causal **G**enes for **P**henome-wide **T**ranscriptome-wide association studies) is a Bayesian fine-mapping method that prioritizes putatively causal genes for many correlated phenotypes at once (Canida et al., *PLoS Genetics* 2026, [doi:10.1371/journal.pgen.1012126](https://doi.org/10.1371/journal.pgen.1012126)).

Within each genomic region, FM-GPT:

- regresses a small number of latent phenotype factors on the genetically regulated expression (GReX) of the genes in the region, with gene-level and gene-by-factor selection;
- links the factors to the phenotypes through sparse loadings, using a multiplicative gamma process shrinkage prior (or, optionally, a spike-and-slab prior that gives each loading an inclusion probability) with an adaptively chosen number of factors;
- handles continuous, binary and count phenotypes jointly through Pólya–Gamma data augmentation.

GReX can be supplied directly, or estimated jointly from an eQTL reference panel.

![Figure 1](docs/Picture1.jpg)

## Installation

```r
install.packages(c("remotes", "knitr", "rmarkdown"))   # knitr and rmarkdown build the vignettes
remotes::install_github("tacanida/fm-gpt", build_vignettes = TRUE)
```

Building the vignettes also needs pandoc, which comes with RStudio; outside
RStudio, install pandoc or skip the vignettes with
`remotes::install_github("tacanida/fm-gpt")`.

## Usage

```r
library(FMGPT)
sim <- simulate_fmgpt(n2 = 1500, n_regions = 1, q = 10,
                      response_types = rep(c("continuous", "binary", "count"), c(4, 3, 3)))

# plug-in mode: pre-computed GReX (e.g. from PredictDB weights)
fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
             n_iter = 3000, burnin = 1000)

# joint mode: estimate the cis-SNP weights from a reference panel at the same time
fit_joint <- fmgpt(sim$Y, sim$response_types, Z_ref = sim$Z_ref, X_ref = sim$X_ref,
                   Z_gwas = sim$Z_gwas, snp_gene = sim$snp_gene,
                   n_iter = 3000, burnin = 1000)

pips <- pip(fit)                 # gene posterior inclusion probabilities
pips[pips >= bfdr(pips, 0.1)]    # genes selected at Bayesian FDR 0.1 (pool regions first)
summary(fit)
trait_claims(fit)                # which traits each selected gene affects, with direction and lfsr
fmgpt_loadings(fit)              # unit-scaled loadings and gene effects

# graphics (base R)
plot_trace(fit)                  # traces, incl. number of factors and running PIPs
plot_pip(fit)                    # PIPs with the BFDR cut-off
plot_factors(fit)                # posterior of m and effective number of factors
plot_effects(fit)                # gene -> phenotype effects B Lambda' (heatmap)
plot_paths(fit)                  # selected genes -> factors -> phenotypes
plot_loadings(fit)               # aligned loadings and gene effects
```

### Convergence and credible sets

Run several chains in one call and compare them, and continue a run that has not
settled instead of refitting. When genes with correlated GReX split the signal
between them, a credible set reports them as one finding:

```r
fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
             n_iter = 3000, burnin = 1000, n_chains = 3, cores = 3)
convergence(fit)                 # PIP per chain, unstable genes, R-hat and ESS
fit <- fmgpt_extend(fit, 2000, Y = sim$Y, X_hat = sim$grex_gwas)   # 2000 more iterations
credible_sets(fit)               # groups of correlated genes with >= 95% chance of a causal gene
plot_pip(fit, sets = TRUE)
```

### Model checking and prediction

```r
fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
             n_iter = 3000, burnin = 1000, ppc = TRUE)
ppc(fit)                         # posterior predictive p-values per trait and statistic
plot_ppc(fit)                    # observed vs replicated distribution of every trait
plot_ppc(fit, "correlation")     # does the factor model reproduce the trait correlations?
predict(fit, newdata_X_hat = new_grex, type = "response")   # expected phenotypes
```

With `ppc = TRUE` the sampler also simulates replicate phenotypes, on a separate random-number stream so the posterior draws are unchanged. `plot_ppc()` shows whether the observed data look like the replicates: trait distributions, chosen statistics and trait correlations. `predict()` gives expected phenotypes or latent factors for new GReX or genotypes, with credible intervals.

Covariates such as age, sex and genetic PCs can be passed through `covariates`. By default they enter the factor model; set `covariate_level = "trait"` to adjust each phenotype instead. They are never subject to selection. All hyperparameters are set with `fmgpt_priors()`.

## Documentation

| Resource | Contents |
|---|---|
| [`tutorial/FMGPT_tutorial.Rmd`](tutorial/FMGPT_tutorial.Rmd) | **Start here.** The workflow from start to finish on a simulated EHR + TWAS study with known truth: univariate TWAS, fine-mapping each locus, convergence, Bayesian FDR selection, the disease axes and each gene's effects, with default settings. Rendered copies are in `tutorial/FMGPT_tutorial.html` and `tutorial/FMGPT_tutorial.pdf`. The step vignettes below give the details. |
| `vignette("fmgpt")` | Short walk-through: two-stage and joint GReX, PIPs and BFDR, factors and graphics. |
| `vignette("fmgpt-1-inputs")` | Step 1: preparing the phenotypes, covariates and loci, and choosing plug-in, two-stage or joint GReX. |
| `vignette("fmgpt-2-fitting")` | Step 2: fitting, convergence checks and every setting of `fmgpt()` (number of factors, `pg_sampler`, priors). |
| `vignette("fmgpt-3-selection")` | Step 3: from univariate TWAS hits to PIPs and Bayesian FDR gene selection; borderline genes. |
| `vignette("fmgpt-4-interpretation")` | Step 4: naming the disease axes, gene → factor → phenotype paths, effects as odds or rate ratios. |
| `vignette("fmgpt-5-accuracy")` | Step 5: recovery of the true loadings Λ and gene effects B, GReX modes, and a replicate study. |
| [`docs/vb_gibbs_comparison.pdf`](docs/vb_gibbs_comparison.pdf) | The variational Bayes fit `fmgptvb()` (experimental) against the Gibbs sampler `fmgpt()`: two simulated studies, continuous and mixed phenotypes, analysed from start to end with both, with run times, where the results differ and what each does better. |

The five step vignettes share one simulated EHR + TWAS study. Their models are fitted in advance and stored in `inst/extdata/vignettes/`, so they build in seconds; `inst/extdata/vignettes/make_vignette_data.R` refits them.
| [`NEWS.md`](NEWS.md) | Changes since version 0.1.0. |
| [`example/run_fmgpt_example.R`](example/run_fmgpt_example.R) | Fits the bundled example dataset, `inst/extdata/fmgpt_example.rds`, and checks every output against the known truth. |

The 0.1 interface used by the original tutorial is still available as the deprecated `FMGPT()`; new code should use `fmgpt()` (see `tutorial/FMGPT_tutorial.Rmd`).
