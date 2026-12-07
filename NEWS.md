# FMGPT (development version)

## Genetic variance and genetic correlation of the factors (experimental)

* New `factor_genetic()`: the factor-level counterpart of `genetic_cor()`.
  Every gene effect on the traits passes through the factors, so the trait
  genetic covariance is $G = \Lambda K \Lambda^\top$ with
  $K = B^\top \Sigma_x B$, the genetic covariance of the factors; with many
  phenotypes $K$ summarises the $q \times q$ matrix of `genetic_cor()` in a
  few numbers. On aligned factors (by default each draw varimax-rotated on
  its own and matched to a varimax reference, see below) it returns each factor's
  `h2` through GReX ($K_{ll}/(K_{ll}+1)$), the genetic correlation `rg` of the
  factors, each gene's share of each factor's variance, and the share of the
  genetic variance kept by the alignment (`captured`). It also returns the
  **genetic axes**, which need no alignment: the spectrum of the standardized
  trait genetic covariance, with its effective number `n_eff` (how many
  independent directions the genes move the phenome in) and the traits
  loading on each axis. Gene effects on factors without signal are left out
  by default (`factors = "active"`, as in `pip()`).
* A list of fits (one per region) is aligned to one reference built from all
  regions, so a factor is the same in every region. The regions' $K$ are put
  on the scale of their own factor variance before they are added, because
  each regional fit scales its factors by the genetic variance the other
  regions leave in its residual; the regions' factor `h2` then add up.
  This is exact when the regions' factors are genetically uncorrelated and
  approximate otherwise (see the simulations below).
* New `plot_factor_genetic()` (and `print()`/`plot()` methods): factor `h2`
  with intervals, factor `rg`, gene shares and the genetic axes.
* `align_factors()` gains `reference`, a $q \times k$ matrix of loadings to
  align to as given (e.g. the `reference` of another fit or result, or a
  target pattern), and returns `draws$resid_var`, the residual variance of
  each aligned factor. New `rotation = "varimax_match"`: each draw's own
  leading `k` directions are varimax-rotated and then matched to the
  reference by permutation and sign (as in MatchAlign), instead of being
  rotated onto the reference by Procrustes. Procrustes pulls every draw onto
  the reference, which hides the posterior uncertainty about where the
  varimax factors lie; `"varimax_match"` keeps it. It is the default of
  `factor_genetic()` under the MGP prior; the default of `align_factors()`
  is unchanged.
* Simulations (40 traits, 3 factors, 3000 GWAS samples, 10 data sets per
  design, 2 chains), with the default per-draw varimax alignment:
  * With sparse true loadings varimax recovered all true factors
    (|correlation of loadings| at least 0.9: 120 of 120 in four single-region
    designs: mixed or continuous traits, one to three causal genes, factor
    `h2` 0.03 or 0.1). Factor `h2` was within 0.006-0.011 of the truth on
    average, with 96-100% coverage of 95% intervals. Factor `rg` correlated
    0.99-1.00 with the truth, covered it in 84-100% of pairs, and never had
    the wrong sign when its interval excluded 0. With several causal genes,
    gene shares correlated 0.85-0.97 with the truth; non-causal genes had
    shares of at most 0.003. Factors without genetic signal were flagged
    negligible in 25 of 26 cases.
  * Procrustes alignment onto the reference (`rotation = "varimax"`) gave the
    same estimates but intervals 7-14% narrower that covered factor `h2` in
    only 81-89% of cases, against 91-95% for the trait `h2` of
    `genetic_cor()` on the same fits: the shortfall came from the alignment.
  * The effective number of genetic axes and the leading axis's share
    matched the truth in every design (correlation 0.95-1.00 over data sets
    where it varied; 90-100% coverage).
  * With dense loadings (each factor on 60% of the traits) varimax recovered
    only 16 of 30 true factors. Against the truth expressed in the estimated
    (varimax) factors, coverage was 93% for `h2` and 96% for `rg`: the
    estimates are right for the factors returned, which may not be the
    generating ones.
  * Four regions with independent signal (one causal gene each, factor `h2`
    0.15 in all): 29 of 30 factors recovered, pooled factor `h2` bias
    -0.002 with 93% coverage, `rg` coverage 100%. Without the rescaling of
    each region's $K$ the pooled `h2` was biased upward (+0.009).
  * Four regions with strong signal on several factors at once (factor `h2`
    0.3): pooled `h2` bias -0.002 with 93% coverage (67% with Procrustes),
    but `rg` intervals covered the truth in only 80% of pairs (60% with
    Procrustes), because each region's factors mix differently. Projecting
    each region's trait genetic covariance on the reference loadings instead
    was more biased (-0.033, and -0.008 with independent signal), so it was
    not kept.
  * Interpretation shrinks from about 110-620 trait pairs with signal to 3
    factor pairs. `factor_genetic()` took about 2 s per fit of 4000 draws
    (`genetic_cor()` 2.4 s) and under 10 s for four regions.

## PIPs count only factors that carry signal (changes reported PIPs)

* `pip()` has a new argument `factors`, default `"active"`: a gene counts as
  included in a draw only if it acts on a factor that carries signal, i.e. one
  the adaptation step would keep (at least `min_loadings` standardized
  loadings of at least `epsilon` under the MGP prior; that many nonzero
  loadings under spike-and-slab; the active columns under CUSP). With an
  adaptive number of factors the sampler usually carries a spare factor with
  negligible loadings, on which a gene can be included at about its prior
  rate without affecting any phenotype. `factors = "all"` gives the previous
  definition. `convergence()`, `coinclusion()`, `credible_sets()`,
  `plot_running_pip()` and everything built on `pip()` use the new default.
  The draws are unchanged.
* In simulations (12 designs: continuous, binary and mixed traits, two signal
  levels, two levels of GReX correlation; 10 data sets each) the mean PIP of
  null genes fell from 0.091 to 0.077 (0.066 with `m` fixed at the true
  value), lower in every design, while the PIPs of causal genes, power and
  the genes selected at a Bayesian FDR of 0.05 or 0.1 were essentially
  unchanged; the ranking of genes (AUC) was the same or better in 11 of 12
  designs.
* Variational fits (`fmgptvb()`) keep their exact PIPs over all factors.
  Fits without standardized loadings (made before they were stored) fall back
  to all factors with a warning. `draws$pip_rb` remains inclusion on any
  factor.

## Genetic variance and genetic correlation through GReX (experimental)

* New `genetic_cor()`: for each posterior draw, the genetic covariance of the
  latent traits carried by the region's GReX, $G = \beta^\top\Sigma_x\beta$
  with $\beta = B\Lambda^\top$. It returns each trait's regional
  expression-mediated heritability `h2` (share of its covariate-adjusted
  latent variance), the genetic correlation `rg` between traits, the latent
  correlation of the traits for comparison, and per-gene shares `h2_gene`.
  All are rotation invariant (no factor alignment needed). A list of fits (one
  per region) pools regions by adding their genetic covariances draw by draw.
  Traits with negligible `h2` (below `h2_rel_min = 0.05` of the largest) are
  flagged, since their `rg` is noise.
* New `plot_genetic_cor()` (and `plot()` on the result): heatmaps of `rg` and
  of the latent correlation, and `h2` with credible intervals.
* In simulations (40 data sets, continuous and mixed traits) the posterior
  means tracked the truth (correlation 0.90-0.93 for `h2`, 0.97-0.99 for
  `rg`); coverage of 95% intervals was 0.93-0.96 for `h2` and 0.90-0.91 for
  `rg`; an `rg` whose interval excluded 0 had the wrong sign in 0-0.7% of
  pairs, and a pair involving a trait without genetic signal had an interval
  excluding 0 in 0-0.4%. With one causal gene `rg` is $\pm 1$ by
  construction; pool regions for genome-wide patterns. In joint mode
  $\Sigma_x$ is taken at the posterior-mean weights.

## Collapsed gene update (new default; changes default fits)

* New `gene_update` argument of `fmgpt()`, default `"collapsed"`: each gene's
  `(b_j, I_j, U_j)` is drawn jointly from its full conditional, with `b_j` and
  `U_j` integrated out of the gene indicator draw (closed form, same cost per
  iteration). The previous update (`b_j`, then the indicator given `b_j`, so a
  gene out of the model re-entered only when a prior draw of `b_j` happened to
  fit) is `gene_update = "conditional"`.
* **Default fits change.** With the same seed and data, `fmgpt()` no longer
  gives the draws of 0.6.0; use `gene_update = "conditional"` to reproduce
  them. `fmgpt_extend()` continues a fit with the update it was made with.
* Both updates are exact Gibbs samplers of the same posterior (Geweke tests,
  exact enumeration, and long runs with fixed `m`). In simulations (24 data
  sets: continuous, binary and mixed traits, moderate and high GReX
  correlation, 6 chains each) the collapsed update had 1.6 times the effective
  sample size of the gene indicators and of `pi1` at the same run time, and
  the between-chain spread of the PIPs was 0.83 times as large.
* Collapsed fits store Rao-Blackwellized gene inclusion probabilities per
  draw in `draws$pip_rb` (their mean estimates the PIP with slightly less
  Monte Carlo error; `pip()` still uses the indicators).
* The collapsed update also draws `pi2` and `s2` from the included entries
  only. The gene-by-factor indicators of excluded genes and the effects of
  excluded entries are not in the likelihood; they are redrawn from their
  priors after `pi2` and `s2` (an exact block draw). Before, `pi2` and `s2`
  were drawn given all $p \times m$ values, most of them prior draws, and moved
  in small steps. In simulations (24 data sets, 4 chains each) the effective
  sample size per draw rose 3.7-9.5 times for `s2`, 2.1-2.3 times for `pi2`
  and 1.1-1.9 times for `pi1`, at the same run time; the gene indicators and
  gene-to-trait effects gained less (about 1.0-1.5 times). With `m` fixed,
  PIPs and hyperparameter means agreed with the previous draws.

## Variational Bayes fit (experimental)

* New `fmgptvb()` fits the FM-GPT model by coordinate-ascent variational
  inference. It is a separate code path; `fmgpt()` is unchanged. The loadings
  keep the MGP prior. Gene effects use the paired spike-and-slab family of
  varbvs, extended to the gene-level and gene-by-factor indicators, and the
  inclusion probabilities get Beta variational posteriors (see `pi_method`). Binary and count phenotypes use the Polya-Gamma
  variational bound, with the negative binomial dispersion as a point
  estimate; covariates enter at factor or trait level as in `fmgpt()`. It
  supports plug-in GReX (`X_hat`) and the joint mode (`Z_ref`, `X_ref`,
  `Z_gwas`, `snp_gene`), in which the cis-SNP weights get the paired
  spike-and-slab family and are informed by both the reference panel and the
  phenotypes; it does not support `count_overdispersion`. Grid points can be fitted in parallel (`cores`).
* With `m = NULL` (the default) `fmgptvb()` chooses the number of factors: it
  starts from `m_max` factors, drops those failing the standardized-loading
  rule of `fmgpt()` (`epsilon`, `min_loadings`), then removes or adds one factor
  at a time while the ELBO-based evidence goes up. The values tried are
  returned as `m_selection`.
* `fmgptvb()` is about twice as fast: the main updates run in C++, and the
  first pass now starts from one grid point (`pass1 = "center"`, the new
  default; `"subgrid"` and `"full"` remain).
* When `fmgptvb()` chooses `m`, the fit has `q_m`, a variational posterior over
  the number of effective factors from the evidence of the fits made during
  the choice (no extra cost), printed with the fit. It is nearly always close
  to 1 at the chosen `m`, also when that choice is wrong (simulations), so a
  low value marks a close choice but a high one does not confirm it.
* `fmgptvb()` has a new `pi_method`. The default `"mean_field"` gives the
  gene-level and gene-by-factor inclusion probabilities Beta variational
  posteriors updated in each sweep (conjugate), so one fit replaces the grid.
  `"adaptive"` refits at a 3 by 3 Gauss-Hermite grid placed by the mean-field
  fit, and `"grid"` is the previous varbvs-style grid. In simulations the
  mean-field fit gave nearly the same gene PIPs as the grid (null-gene PIPs
  slightly smaller) and was a median 7.5 times faster at fixed `m`, 1.4 times
  with `m` chosen (the choice of `m` dominates the run time).
* The choice of `m` in `fmgptvb()` is about 3 times faster. A candidate number
  of factors whose forecast evidence shows it cannot be chosen is stopped
  early (new `early_reject = TRUE`; `FALSE` fits every candidate to
  convergence), and the ELBO is computed only once the cheaper convergence
  criterion holds. In simulations (204 data sets) the same `m` was chosen in
  203 (in the other the true `m`, which the full search missed), with gene
  PIPs within 0.05. `m_selection` has a new column `stopped_early`.
* The default grid of `pi_method = "grid"` is now 5 by 3 values of the gene-level and
  gene-by-factor inclusion probabilities (was 9 by 5): in a calibration study the
  gene PIPs were calibrated as well as with the finer grids, and as well as
  those of `fmgpt()` (Bayesian FDR control included), at a fraction of the cost.
* New `n_starts` in `fmgptvb()`: fits from randomly rotated starts, averaged by
  their ELBO weights; `pip_starts` shows how much intermediate PIPs depend on
  the start.
* In joint mode the SNP PIPs of `fmgptvb()` are overconfident under LD (SNP-level
  Bayesian FDR 10% gave 13% false discoveries in simulations); the help page and
  `print()` say so. Gene PIPs are not affected.
* `fmgptvb()` stores `n_draws` (default 1000) pseudo-draws from the variational
  posterior in `fit$draws`, in the format of `fmgpt()`, and the fit then also has
  class `fmgpt`: `summary()`, `gene_trait_effects()`, `trait_claims()`,
  `credible_sets()`, `predict()` and the plots work on it, while `pip()` returns
  the exact variational PIPs. `convergence()`, `fmgpt_extend()`, `plot_trace()`
  and `plot_running_pip()` refuse a variational fit.
* As with any mean-field spike-and-slab approximation, PIPs can be
  overconfident when GReX are strongly correlated; compare with `fmgpt()`.

# FMGPT 0.6.0

Default fits are unchanged: with the same seed and data, `fmgpt()` gives
exactly the posterior draws of 0.5.0 (one draw element, `latent_sd`, is new),
and the new spike-and-slab option below does not alter them.

## Which traits does a gene affect? (gene x trait lfsr)

* `gene_trait_effects()` gains `delta` and `scale`, and returns the sign
  probabilities `prob_pos` $P(\beta_{jk} > \delta)$, `prob_neg` and the local
  false sign rate `lfsr` = 1 - max(`prob_pos`, `prob_neg`). With the
  default `delta = 0` this is the usual lfsr; draws in which the gene is out
  of the model count against both signs, so `lfsr >= 1 - PIP`. Existing
  elements (`mean`, `lower`, `upper`) are unchanged.
* `scale = "standardized"` puts each draw of an effect on the latent SD scale
  of its trait, $\beta^*_{jk} = \beta_{jk}/\sqrt{Var(\theta_k) + v_k}$
  (the denominator of the standardized loadings), so one effect size means the
  same for continuous, binary and count traits and does not depend on units.
  Fits store the latent SD per draw in `draws$latent_sd`; fits made before
  0.6.0 lack it and allow only `scale = "latent"` (extending such a fit pads
  the old draws with `NA`).
* New `trait_claims()`: one row per gene and trait with the estimate on both
  scales, credible interval, `prob_pos`, `prob_neg`, `lfsr`, `direction` and
  `selected`. Claims are "gene j changes trait k by at least `delta` latent SD
  in a direction", selected at Bayesian FDR `alpha` with a hierarchical
  family by default: genes selected on their PIPs, then the claims of those
  genes. Works on a list of regions (pooled family) and on multi-chain fits.
* The default minimum effect size is `delta = 0.05` (latent SD per SD of
  GReX), chosen by simulation on the EHR example (10 data sets, loci A-C, two
  chains each). Without it the claims are badly over-called, because loadings
  under the MGP prior are never exactly zero and every gene on a factor has
  a small, confidently signed effect on every trait the factor touches:

  | delta | claims | wrong sign or true zero | expected | migraine (negative control) claims |
  |------:|-------:|------------------------:|---------:|-----------------------------------:|
  | 0     | 475    | 188 (40%)               | 41       | 38 (in 10 of 10 data sets)         |
  | 0.02  | 346    | 62 (18%)                | 31       | 5                                  |
  | 0.05  | 309    | 28 (9.1%)               | 27       | 1                                  |
  | 0.1   | 249    | 0                       | 22       | 0                                  |

  At `delta = 0.05` the realized false sign rate (9.1%, SE 1.7%) matches the
  nominal 10% and the model's expected count, and every true effect larger
  than 0.05 was found with the right sign. These numbers are for the plain
  BFDR selection; the per-claim cap added below (`max_lfsr = 0.5`) gives 279
  claims with no false sign at `delta = 0.05`.
* New `pleiotropy()`: for each gene and named groups of traits, the posterior
  probability of an effect beyond `delta` on at least one trait of every
  group (optionally with signs), computed from the joint draws, with a
  `selected` column from `bfdr()`.
* `bfdr()` is documented for any posterior probabilities of claims (gene PIPs,
  `1 - lfsr`, pleiotropy probabilities); new `bfdr_select()` returns the
  selection as a logical vector.
* `summary()` adds a `traits` column for the selected genes (e.g.
  `"afib+, mi+, bmi-"`, from `trait_claims()` at the summary's `alpha` and
  `delta`) and keeps the full claims table in `$trait_claims`.
* `plot_effects()` marks the claims selected by `trait_claims()` by default
  (`mark = "lfsr"`); `mark = "ci"` gives the credible-interval marks of
  earlier versions (and is used for covariates and old fits).
  `values = "prob"` prints `1 - lfsr` in the cells.
* Vignette 4 explains the lfsr, the minimum effect size (with the migraine
  negative control) and pleiotropy claims; vignette 3 describes the
  hierarchical FDR (genes, then traits, then pleiotropy).

## Spike-and-slab prior on the loadings (`loading_prior = "spike_slab"`)

* `fmgpt(loading_prior = "spike_slab")` keeps the MGP prior as the slab and
  adds an inclusion indicator to each loading: $\lambda_{kl} =
  z_{kl}\tilde\lambda_{kl}$, $z_{kl} \sim$ Bernoulli($\rho_l$), with a
  per-factor $\rho_l \sim$ Beta(`rho_beta`) (new in `fmgpt_priors()`,
  default `c(1, 1)`). Loadings can then be exactly zero. The sampler stays exact
  Gibbs with nothing to tune: each indicator is drawn with its slab value
  integrated out, followed by a joint draw of a trait's included loadings.
  A Geweke test covers the complete sweep. The default
  `loading_prior = "mgp"` is unchanged.
* With `column_prior = "mgp"` (the CUSP default is described below), the
  number of factors adapts as before, but a factor is
  dropped when fewer than `min_loadings` of its indicators are on; `epsilon`
  and `truncation` are not used (setting them warns). Spike-and-slab chains
  start from the varimax rotation of the spectral initialization.
* New outputs for spike-and-slab fits:
  * `draws$rho`;
  * `align_factors(rotation = "match")`, the default for these fits, which
    matches each draw's factors to the reference by permutation and sign only
    (Hungarian algorithm), so the zeros are kept. It returns
    `$inclusion$Lambda` ($P(\lambda_{kl} \ne 0)$) and `$inclusion$B`;
  * a `pip` column in `gene_trait_effects()` and `trait_claims()` (the
    probability of at least one active gene → factor → trait path);
  * edge PIPs in `plot_paths()` (`edge_rule = "pip"`) and `mark = "pip"` in
    `plot_effects()`;
  * inclusion stars in `plot_loadings()`;
  * `"rho"` and `"n_loadings"` traces in `plot_trace()`;
  * `n_loadings` in `convergence()`;
  * a spike-and-slab section in `summary()`.
* Simulation on the EHR example (10 data sets, loci A-C, two chains, against
  the MGP fits):
  * every true loading had inclusion probability above 0.9; 20 of 360 true
    zeros were above 0.5 (2 above 0.9);
  * hypertension's weaker loading was always kept;
  * the same 43 genes were selected, and the mean |PIP difference| was 0.015,
    about the difference between two chains. A few borderline non-causal
    genes had higher PIPs, confirmed with nine chains per prior (largest:
    0.52 under MGP, 0.77 under spike-and-slab);
  * trait claims at the default `delta` had a 10.5% false sign rate (MGP 9.4%);
  * the mean number of factors was 2.53 (MGP 2.52); run time was 1.03 times MGP.

  The gene × trait PIP is not a substitute for the lfsr with a minimum effect
  size: claims selected on it at BFDR 0.1 were 22% false. A gene acting on
  one axis keeps a small effect on the other axis in about half of the draws,
  and paths that cancel count as active. Vignettes 2 and 4 describe the
  prior and its outputs.

## Hierarchical inclusion probabilities (`rho_prior = "hierarchical"`)

* `fmgpt(loading_prior = "spike_slab", rho_prior = "hierarchical")` pools
  the per-factor inclusion probabilities:
  $\rho_l \sim$ Beta($\kappa\mu$, $\kappa(1-\mu)$), with a common mean
  $\mu \sim$ Beta(`rho_mu_beta`) and a fixed concentration $\kappa$
  (`rho_kappa`, default $q$). Both are new in `fmgpt_priors()`. $\mu$ is drawn
  by a slice sampler on the logit scale, with no tuning. Draws are in
  `draws$rho_mu`, and `summary()`, `plot_trace("rho_mu")` and `convergence()`
  report it. A Geweke test covers the sweep. The default
  `rho_prior = "per_factor"` gives exactly the draws of independent
  $\rho_l \sim$ Beta(`rho_beta`).
* Comparison with per-factor rho at $\kappa$ = 6, 12, 24, 48:
  * On the EHR example (10 data sets, loci A-C), hierarchical rho included
    fewer true-zero loadings with probability above 0.5 (20 of 360 for
    per-factor rho; 14, 13, 10 and 7 as $\kappa$ grows). It kept every true
    loading. Gene selections and trait claims were unchanged (false sign rate
    9.7-10.5%).
  * On a second truth with factors loading on 3, 8 and 5 of 12 traits,
    every true loading was kept in all arms, but the number of factors grew
    with $\kappa$: a mean $m$ of 5.4 for per-factor rho and 6.2, 8.3, 10.7
    and 11.3 hierarchically (truth 3). Pooling pulls the $\rho_l$ of nearly
    empty factors up to $\mu$, so their indicators stay on.
  * Per-factor rho therefore stays the default. If you use hierarchical rho,
    keep $\kappa \le q$.

## Column-level inclusion (`column_prior = "cusp"`)

* `fmgpt(loading_prior = "spike_slab", column_prior = "cusp")` adds an
  active/inactive state to every factor. It uses the cumulative shrinkage
  process of Legramanti, Durante and Dunson (2020): column $l$ is active when
  its indicator $c_l > l$, with stick-breaking weights from $v_h \sim$
  Beta(1, `cusp_alpha`). An active column's loading scale is
  $\theta_l \sim$ IG(`cusp_theta`), an inactive column's the small
  `cusp_theta_inf` (new in `fmgpt_priors()`, defaults 5, `c(2, 2)` and 0.05).
  The prior probability that a column is inactive increases with its index.
  Each column's state is drawn with $\theta_l$ and its excluded loadings
  integrated out (exact Gibbs, with nothing to tune), so the number of active
  factors (`draws$n_active`) is a posterior quantity. The adaptive step only
  removes inactive columns, keeping one inactive spare, or adds a column when
  all others are active; `min_loadings`, `epsilon` and `truncation` are not
  used. Under CUSP the loadings have no local Student-t scales, as in the
  original: with them, the spike could imitate the slab.
* Inclusion probabilities, gene × trait PIPs, `align_factors()`,
  `n_loadings` and `summary()` count active columns only; `draws$theta`,
  `draws$active` and `draws$n_active` are stored, and `plot_trace("n_active")`
  and `convergence()` report the number of active factors. A Geweke test
  covers the sweep.
* Simulation comparing factor-number control under spike-and-slab (F1's
  `min_loadings = 2`, `min_loadings = 3`, a rule allowing two-trait factors
  only on binary or count traits, and CUSP):
  * On the EHR example (truth 2 factors), all rules gave about 2.5 factors per
    draw. The extra column carried no substantive loading under any rule.
  * On all-continuous data (truth 2), the mean number of factors was 4.7 with
    `min_loadings = 2`, 3.0 with `min_loadings = 3` and 2.9 active with CUSP.
  * On a truth with factors on 3, 8 and 5 traits (truth 3), it was 5.4, 3.7
    and 3.4 active.
  * Counting only factors with at least two standardized loadings of 0.1 or
    more, CUSP matched the truth in at least 99.7% of draws on all three data
    sets (`min_loadings = 3`: 92-100%; `min_loadings = 2`: 67-100%).
  * No rule lost a true loading or the narrow 3-trait factor, and gene
    selections and trait claims were unchanged.
  * CUSP's remaining extra active columns have no or negligible loadings and
    follow the prior; `cusp_alpha = 2` lowered the EHR count to 2.3.
* `column_prior = "cusp"` is the default for spike-and-slab fits;
  `column_prior = "mgp"` gives exactly the draws of the F1 spike-and-slab
  sampler. MGP fits (`loading_prior = "mgp"`, the default) are unchanged.
* `cusp_alpha` stays at 5. `cusp_alpha = 2` gave the right number of factors
  more often on the three data sets above (EHR 2.3, all-continuous 2.6,
  density 3.2 active factors), but on a truth with 6 factors on 24 mixed
  traits it dropped a real factor in 37% of draws (23% for 5; in one data
  set 84% against 14%). With `min_loadings = 2` that truth gave 15.6 factors.

## Common inclusion probability (`rho_prior = "common"`)

* `rho_prior = "common"` shares one inclusion probability across all factors,
  $\rho_l = \rho \sim$ Beta(`rho_beta`), drawn from the indicators of every
  factor. A Geweke test covers it with CUSP.
* With CUSP it kept fewer false loadings on mixed-type data (EHR: 6 of 360
  true zeros above 0.5, against 17 with per-factor rho) and fewer extra
  factors. On all-continuous data, though, its chains sometimes merged or
  split factors: false loadings rose from 1 to 7 and one true loading fell
  below 0.5. With `column_prior = "mgp"` the number of factors grew to about
  12 (truth 2 or 3), as empty factors kept their indicators on. Per-factor rho
  stays the default.

## "Traits affected" in `summary()` under spike-and-slab (`traits_rule`)

* The `traits` column of `summary()` keeps the lfsr rule by default for every
  fit: claims selected by `trait_claims()` on $\text{lfsr}_\delta$, with
  direction.
* For spike-and-slab fits, `summary(traits_rule = "pip")` lists instead the
  traits whose gene × trait PIP passes `bfdr()` at `alpha`, without
  direction. `trait_claims()` gains the column `pip_selected` (and the
  attribute `pip_threshold`) for this rule, `NA` for MGP fits;
  `traits_rule = "pip"` on an MGP fit is an error.
* Comparison on the EHR simulation (30 spike-and-slab fits at the default
  settings, pairs of the 43 selected genes, `alpha = 0.1`, with the cap
  below): the lfsr rule made 280 claims with 0.4% false (wrong sign or true
  effect at most $\delta$) and found 279 of the 280 true effects larger than
  $\delta$; the PIP rule made 336 claims with 16.7% false and found all 280.
  Of the 56 claims made only by the PIP rule, 55 had true effects of at most
  $\delta$ (45 exactly zero). Migraine (no true effect) got 4 PIP claims and
  no lfsr claim. Without the cap the lfsr rule made 311 claims (10.0% false)
  and the PIP rule 367 (23.7%). The lfsr rule therefore stays the default.

## Per-claim cap on the lfsr (`max_lfsr`)

* `trait_claims()` and `summary()` gain `max_lfsr` (default 0.5): a claim is
  selected only if BFDR selects it *and* its lfsr is at most `max_lfsr` (for
  `pip_selected`, `1 - pip` at most `max_lfsr`). BFDR selects the largest set
  whose mean lfsr is at most `alpha`; when most claims are near-certain, that
  set can include a few with lfsr near 1, which are almost certainly wrong.
  `max_lfsr = 1` gives the plain BFDR selection.
* On the EHR simulation at `delta = 0.05` (30 fits each), 30 of the 31 false
  claims of the plain selection had lfsr above 0.5. With the cap the false
  sign rate fell from 9.1% to 0% (MGP fits) and from 9.7% to 0.4%
  (spike-and-slab), and 279 of 280 true effects were still found (280
  before). `max_lfsr = alpha` lost 2-3 true effects at `delta = 0.05` and
  cut power from 0.95 to 0.81 at `delta = 0.1`. At `delta = 0` the cap changes
  nothing (every lfsr is then at most 0.5), so the minimum effect size is
  still needed.
* `pleiotropy()` gains the same `max_lfsr` (default 0.5), applied to
  `1 - p_all`. On the EHR simulation its selections did not change (A3, the
  one pleiotropic gene, in all 10 data sets, nothing else).
* This changes the default trait claims of `trait_claims()`, `summary()` and
  `plot_effects()`; posterior draws and gene selections are unchanged.
* Fix: `bfdr()` returned its threshold as `1 - (1 - p)`, which can round
  above `p`, so `p >= bfdr(p)` could drop the boundary claim (e.g. 19
  certain claims and one with probability 0.05). It now returns the boundary
  value itself. Gene and lfsr-claim selections on the simulations were
  unchanged; 5 of 1548 gene x trait PIP-rule selections gained their
  boundary claim.

# FMGPT 0.5.0

Default fits are unchanged: with the same seed and data, `fmgpt()` gives
exactly the posterior draws of 0.4.0, and none of the new options below
(`ppc = TRUE`, `keep_data = TRUE`, extending a run) changes them. A test
compares the draws with ones saved from 0.4.0.

## New features

* `fmgpt_extend()` continues a run from its final state and appends the new
  draws, instead of refitting from scratch when the running PIPs have not
  settled. The iteration count and the thinning schedule continue, and by
  default the random-number state saved at the end of the run
  (`fit$state$rng`) is restored, so a run of 200 iterations extended by 100
  gives exactly the draws of a single run of 300. Pass the same data as to
  `fmgpt()`; a fingerprint stored in the fit (`fit$data_fingerprint`) catches
  different data. `discard_old = TRUE` keeps only the new draws.
* `fmgpt(keep_data = TRUE)` stores the prepared data in the fit, so
  `fmgpt_extend()` needs no data arguments.
* Multiple chains built in: `fmgpt(n_chains = 3, cores = 3)` runs independent
  chains (in parallel on Unix) and stacks their draws, with `draws$chain`
  giving each draw's chain. Each chain has its own L'Ecuyer-CMRG stream derived
  from one draw of the session's stream, so `set.seed()` makes the fit
  reproducible and results do not depend on `cores`. `pip()`,
  `gene_trait_effects()`, `summary()` and the plots pool the chains;
  `plot_trace()` and `plot_running_pip()` draw one line per chain;
  `fmgpt_extend()` extends every chain. `n_chains = 1` (the default) uses the
  session's stream exactly as before.
* `convergence()` compares chains: per-gene PIPs in each chain, their range,
  a Monte Carlo standard error and an `unstable` flag for genes whose chain
  PIPs straddle the pooled BFDR threshold; and the rank-normalized split
  R-hat and bulk ESS (Vehtari et al., 2021) of rotation-invariant quantities
  ($B\Lambda^\top$, communalities, intercepts, dispersions, hyperparameters,
  $m$). `summary()` reports the number of chains and the unstable genes.
* `pip()` of a list still means regions, never chains (now documented).
  `pip(by_factor = TRUE)` and `fmgpt_loadings()` warn on multi-chain fits,
  because factor labels are not comparable across chains.
* Gene credible sets: `credible_sets()` groups genes with correlated GReX
  into sets that contain at least one gene in the model with posterior
  probability `coverage` (0.95), computed exactly from the joint draws, with
  every pair in a set having absolute GReX correlation of at least
  `min_purity` (0.5). This finds the causal signal that correlated genes split
  between them, when each gene's PIP falls below the BFDR threshold.
  `coinclusion()` gives the joint inclusion probabilities and the correlation
  of the inclusion indicators. Fits store the GReX correlation in
  `fit$grex_cor`; `summary()` lists the credible sets and `plot_pip(sets =
  TRUE)` colours the bars by set. Vignette 3 has a new section on credible
  sets.
* Posterior predictive checks: `fmgpt(ppc = TRUE)` simulates replicate data
  sets at every `ppc_every`-th retained draw, both given the current factor
  scores (*conditional*: checks the observation model, i.e. residual variance,
  prevalence, negative binomial dispersion and zeros) and with new factor
  scores (*marginal*: checks the factor structure, e.g. the correlations
  between phenotypes). The replicates use their own random-number stream, so
  the posterior draws are exactly those of `ppc = FALSE`; `fmgpt_extend()`
  and multi-chain fits carry the checks on. `ppc()` gives posterior predictive
  p-values per trait and statistic (mean, variance, skewness, extremes,
  variance-to-mean ratio, share of zeros) and for every trait correlation.
  `plot_ppc()` is the graphical check: the observed distribution of each trait
  against the replicated distributions, histograms of replicated statistics
  with the observed value, observed against replicated trait correlations, and
  an overview of all p-values. `summary()` counts the extreme p-values.
* `predict()` method for fits: aligned latent factors (`type = "factor"`),
  linear predictors (`"link"`) or expected phenotypes (`"response"`: original
  units for continuous traits, probabilities for binary traits averaged over
  the factor residual by Gauss-Hermite quadrature, expected counts) for new
  GReX (plug-in) or genotypes (joint mode) and covariates, with credible
  intervals. Fits store the centring and scaling of their inputs
  (`fit$scaling`) for this.
* Vignette 2 has a new section on posterior predictive checks and vignette 4
  one on predicted risks with `predict()`; the main vignette fits are made
  with `ppc = TRUE`.
* `parallel` (part of R) is now imported.

# FMGPT 0.4.0

## Breaking changes

* The `Omega` argument of `fmgpt()` is removed: the factor residual covariance
  is always the identity. `Omega = "full"` (an inverse-Wishart covariance) added
  no flexibility. With $\Omega = LL^\top$, the loadings $\Lambda L$, gene
  effects $BL^{-\top}$ and covariate effects $\alpha L^{-\top}$ with an
  identity covariance give the same likelihood, so a correlation between
  factors cannot be learned separately from the loadings. It only changed the
  prior on the loadings and left the factor scale weakly identified, which made
  the per-factor summaries (`align_factors()`, the factor variance shares, the
  standardized loadings) inconsistent across draws.
* Also removed: `Omega_df_extra` in `fmgpt_priors()`, `fit$Omega` and
  `fit$draws$Omega`. `FMGPT()` ignores `Sigma.fit` (with a warning when it is
  given).
* Fits with the default settings are unchanged: same draws for a given seed.

# FMGPT 0.3.0

## Performance

* Count phenotypes: new default Pólya–Gamma sampler, `pg_sampler = "series"`.
  The first four terms of the gamma series are drawn exactly and the remainder
  is replaced by a gamma variable with its exact mean and variance. It costs
  the same at every shape and is 5–10 times faster per draw than the sampler of
  0.2.0, which stays available as `pg_sampler = "hybrid"`. Binary phenotypes
  still use the exact Devroye sampler.
* Factor scores with binary or count phenotypes: the continuous phenotypes'
  part of each precision matrix is formed once and the discrete phenotypes are
  added as rank-one terms. Same draws for a given seed, about 14 times faster.
* Negative binomial dispersion: the table count is drawn as one binomial per
  count level instead of one Bernoulli per unit of count. Same distribution;
  the cost no longer grows with the size of the counts.

## Sampler

* New joint move of (r_k, mu_k) along mu_k + log r_k = const for count
  phenotypes (slice sampling, no tuning). The dispersion and the intercept of
  a count phenotype used to mix very slowly (lag-1 autocorrelation of r_k
  above 0.99).
* Results for a given seed change for models with count phenotypes. Models
  with only continuous and binary phenotypes consume the random-number stream
  as before.

# FMGPT 0.2.0

## Breaking changes

* New main function `fmgpt()` with argument names following the manuscript
  (`X_hat`, `n_iter`, `m_fixed`, ...). `FMGPT()` and `twas_pip()` remain as
  deprecated wrappers.
* Loadings are stored as q x m (manuscript orientation). Draws are in
  `fit$draws`; use `pip()`, `fmgpt_loadings()` and `summary()`.
* The group-level indicator (`group`) and the eQTL-informed prior on pi_1 (`A`)
  were removed; they were not part of the published model.

## New features

* Joint mode: estimate the cis-SNP weights (Equation 1) jointly with the
  factor model from an eQTL reference panel (`Z_ref`, `X_ref`, `Z_gwas`,
  `snp_gene`).
* `fit_grex_weights()` for two-stage GReX imputation.
* Phenotype intercepts; covariates at the factor or trait level.
* `Omega = c("identity", "full")`; `count_overdispersion`.
* `gene_trait_effects()`: rotation-invariant gene-by-phenotype effects (B Lambda').
* `covariate_trait_effects()`: covariate-by-phenotype effects.
* `align_factors()`: aligns the factors across draws (Procrustes rotation onto a
  varimax reference built from E[Lambda Lambda']) for per-factor summaries of
  Lambda, B and alpha with credible intervals.
* Graphics: `plot_trace()` (including traces of B Lambda' and running gene
  PIPs), `plot_running_pip()`, `plot_pip()` (with the BFDR cut-off),
  `plot_factors()` (posterior of m and effective factors), `plot_effects()`
  (heatmaps), `plot_loadings()` (aligned loadings and gene effects),
  `plot_paths()` (gene -> factor -> phenotype diagram restricted to selected
  genes and credible edges) and a `plot()` method.
* Example dataset with a known truth (`inst/extdata/fmgpt_example.rds`) and
  `example/run_fmgpt_example.R`.
* `simulate_fmgpt()` with controlled expression and factor heritability.
* All hyperparameters exposed through `fmgpt_priors()`.

## Sampler corrections

* Exact conditional for b_j with a non-diagonal Omega (cross-factor covariance).
* Sequential (Gibbs) sweeps for b_j and for the multiplicative gamma process.
* s^2 and Omega updates use all b_j and only active factors.
* r_k drawn before the Pólya–Gamma weights; continuous residual variance
  estimated directly; indicator probabilities on the log-odds scale.
* Adaptive truncation drops the redundant factors themselves and draws new
  factors from the prior.
* No per-iteration re-centring of the factor scores.
* All random numbers come from R's RNG (`set.seed()` reproducibility).

## Performance

* Gene-effect and indicator updates use sufficient statistics; faster
  Pólya–Gamma sampling for count phenotypes; no per-iteration printing.
  About 14x faster than 0.1.0 on the tutorial example.

## Adaptive truncation (choice of the number of factors)

* `fmgpt()` gains `truncation = c("standardized", "raw")`, `min_loadings = 2`
  and `add_init = c("zero", "prior")`. A factor is now dropped when fewer than
  two of its *standardized* loadings
  λ*_kl = λ_kl sd(F_l) / sqrt(Σ_h λ_kh² Var F_h + v_k) reach `epsilon`. Here
  v_k = τ²_k, π²/3 (binary) or trigamma(1/(1/ȳ_k + 1/r_k)) (count), so `epsilon`
  means the same on every trait type: epsilon² is a share of latent variance.
  `epsilon` must now lie in (0, 1) unless `truncation = "raw"`.
* Added factors start with zero loadings instead of a prior draw. Prior draws
  could start a factor in a quasi-separated mode for a binary trait, with
  loadings of 20–170 on the logit scale and unreliable B Λ'. The old behaviour
  is `truncation = "raw", min_loadings = 1, add_init = "prior"`. See
  `example/epsilon_sensitivity.R`.
* With the new defaults the truncation level m stays close to the effective
  number of factors, so fits are somewhat faster.
* New draws `fit$draws$Lambda_std` (standardized loadings) and
  `fit$draws$communality` (latent-scale h² of each trait). `fmgpt()` warns of
  possible quasi-separation when a binary trait's communality exceeds 0.9 in
  more than 10% of draws.
* `fmgpt_priors(nu_discrete = )`: optional lighter-tailed local shrinkage for
  the loadings of binary and count traits (default unchanged).
* Draws are stored before the adaptive step, so a stored draw never contains a
  factor added at that iteration and not yet updated.
* `m_init` or `m_fixed` larger than the number of phenotypes no longer fails at
  initialisation.
