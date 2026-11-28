# FM-GPT

**FM-GPT** (**F**ine-**M**apping of causal **G**enes for **P**henome-wide **T**ranscriptome-wide association studies) is a Bayesian fine-mapping method that prioritizes putatively causal genes for many correlated phenotypes at once (Canida et al., *PLoS Genetics* 2026, [doi:10.1371/journal.pgen.1012126](https://doi.org/10.1371/journal.pgen.1012126)).

Within each genomic region, FM-GPT:

- regresses a small number of latent phenotype factors on the genetically regulated expression (GReX) of the genes in the region, with gene-level and gene-by-factor selection;
- links the factors to the phenotypes through sparse loadings, using a multiplicative gamma process shrinkage prior with an adaptively chosen number of factors;
- handles continuous, binary and count phenotypes jointly through Pólya–Gamma data augmentation.

GReX can be supplied directly, or estimated jointly from an eQTL reference panel.

![Figure 1](docs/Picture1.jpg)

## Installation

```r
# install.packages("remotes")
remotes::install_github("tacanida/fm-gpt", build_vignettes = TRUE)
```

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
fmgpt_loadings(fit)              # unit-scaled loadings and gene effects

# graphics (base R)
plot_trace(fit)                  # traces, incl. number of factors and running PIPs
plot_pip(fit)                    # PIPs with the BFDR cut-off
plot_factors(fit)                # posterior of m and effective number of factors
plot_effects(fit)                # gene -> phenotype effects B Lambda' (heatmap)
plot_paths(fit)                  # selected genes -> factors -> phenotypes
plot_loadings(fit)               # aligned loadings and gene effects
```

Covariates such as age, sex and genetic PCs can be passed through `covariates`. By default they enter the factor model; set `covariate_level = "trait"` to adjust each phenotype instead. They are never subject to selection. All hyperparameters are set with `fmgpt_priors()`.

## Documentation

| Resource | Contents |
|---|---|
| [`tutorial/FMGPT_tutorial.Rmd`](tutorial/FMGPT_tutorial.Rmd) | **Start here.** Start-to-finish tutorial on a simulated EHR + TWAS study with known truth: univariate TWAS, fine-mapping, convergence, BFDR selection, interpreting the disease axes and gene effects, entry-by-entry recovery of the true loadings Λ and gene effects B, a comparison of every major setting (plug-in vs joint GReX, standardized vs raw truncation, `epsilon`, fixed vs adaptive factors, covariates, `Omega`, priors) and a replicate accuracy study. Rendered copies are in `tutorial/FMGPT_tutorial.html` and `tutorial/FMGPT_tutorial.pdf`. |
| `vignette("fmgpt")` | Short walk-through: two-stage and joint GReX, PIPs and BFDR, factors and graphics. |
| [`docs/derivations.md`](docs/derivations.md) | The model, every full conditional of the Gibbs sampler, and the corrections to the published supplement. |
| [`NEWS.md`](NEWS.md) | Changes since version 0.1.0. |
| [`example/run_fmgpt_example.R`](example/run_fmgpt_example.R) | Fits the bundled example dataset, `inst/extdata/fmgpt_example.rds`, and checks every output against the known truth. |
| [`inst/sim/`](inst/sim) | Simulations: FM-GPT compared with mvSuSIE and GIFT (accuracy and run time, report in `compare_methods.html`), and a validation of oracle, PrediXcan-style, two-stage and joint GReX. |

The original tutorial ([example/FM_GPT_Tutorial.pdf](example/FM_GPT_Tutorial.pdf)) uses the 0.1 interface, which is still available as the deprecated `FMGPT()`. It is superseded by `tutorial/FMGPT_tutorial.Rmd`.
