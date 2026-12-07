#' FM-GPT: Bayesian fine mapping for phenome-wide TWAS
#'
#' Fits the FM-GPT model of Canida et al. (2026) to one genomic region by Gibbs
#' sampling. Latent phenotype factors are regressed on the genetically
#' regulated expression (GReX) of the genes in the region, with gene-level and
#' gene-by-factor indicator selection; the factors load onto possibly
#' mixed-type phenotypes through a multiplicative gamma process shrinkage prior
#' (Bhattacharya and Dunson, 2011) with an adaptively chosen number of factors.
#'
#' @section Model:
#' For individual \eqn{i} in the GWAS sample (\eqn{i = 1, \dots, n_2}),
#' phenotype \eqn{k} (\eqn{k = 1, \dots, q}), gene \eqn{j} (\eqn{j = 1, \dots, p})
#' and factor \eqn{l} (\eqn{l = 1, \dots, m}):
#' \deqn{x_j = Z^R_j \gamma_j + \varepsilon_j \quad (1, \textrm{joint mode only})}
#' \deqn{F_i = B^\top \hat{x}_i + \alpha^\top c_i + \epsilon_i, \quad \epsilon_i \sim N_m(0, I_m) \quad (2)}
#' \deqn{\tilde{y}_{ik} = \mu_k + \lambda_k^\top F_i + e_{ik}, \quad e_{ik} \sim N(0, 1/\psi_{ik}) \quad (3)}
#' where \eqn{\tilde{y}_{ik}} is the observed value for continuous phenotypes
#' (\eqn{\psi_{ik} = 1/\tau_k^2}) and the Polya-Gamma augmented response
#' \eqn{(y_{ik} - \xi_{ik}/2)/\psi_{ik}} for binary (\eqn{\xi_{ik} = 1}) and
#' negative binomial count (\eqn{\xi_{ik} = y_{ik} + r_k}) phenotypes (4).
#' Gene effects are \eqn{\beta_{jl} = I^{(\beta)}_j U^{(\beta)}_{jl} b_{jl}} with
#' \eqn{b_j \sim N_m(0, s^2 I_m)}, \eqn{I^{(\beta)}_j \sim Ber(\pi^{(\beta)}_1)},
#' \eqn{U^{(\beta)}_{jl} \sim Ber(\pi^{(\beta)}_2)}. Loadings follow
#' \eqn{\lambda_{kl} \sim N(0, \phi_{kl}^{-1}\eta_l^{-1})},
#' \eqn{\eta_l = \prod_{h \le l} \vartheta_h}.
#'
#' The factor residual covariance is fixed at \eqn{I_m}, as in Bhattacharya and
#' Dunson (2011). This identifies the scale of the factors, so only the loadings
#' carry scale. Nothing is lost: per-factor variances \eqn{\omega_l^2} (as in
#' the manuscript) only rescale the columns of \eqn{\Lambda}, and with any
#' residual covariance \eqn{LL^\top} the parameters
#' \eqn{(\Lambda L, BL^{-\top}, \alpha L^{-\top})} with covariance \eqn{I_m}
#' give the same likelihood.
#'
#' @section Symbols and argument names:
#' \tabular{lll}{
#'   Manuscript \tab Code \tab Meaning \cr
#'   \eqn{\hat{X}} \tab `X_hat` \tab GReX in the GWAS sample (\eqn{n_2 \times p}) \cr
#'   \eqn{Z^R, Z^G, x_j} \tab `Z_ref`, `Z_gwas`, `X_ref` \tab genotypes and reference expression \cr
#'   \eqn{F} \tab `F_mat` \tab latent factor scores \cr
#'   \eqn{\Lambda} \tab `Lambda` \tab \eqn{q \times m} loadings \cr
#'   \eqn{B, b} \tab `B`, `b` \tab gene effects on factors \cr
#'   \eqn{I^{(\beta)}, U^{(\beta)}} \tab `I_beta`, `U_beta` \tab gene / gene-by-factor indicators \cr
#'   \eqn{s^2} \tab `s2` \tab gene-effect scale \cr
#'   \eqn{\tau_k^2} \tab `tau2` \tab residual variance of continuous phenotypes \cr
#'   \eqn{\psi, \xi, r_k} \tab `psi`, `xi`, `r` \tab Polya-Gamma weights, counts, NB dispersion \cr
#'   \eqn{\phi, \vartheta, \eta} \tab `phi`, `vartheta`, `eta` \tab loading shrinkage \cr
#'   \eqn{\gamma_j, I^{(\gamma)}} \tab `gamma`, `I_gamma` \tab cis-SNP weights and indicators \cr
#' }
#'
#' @param Y \eqn{n_2 \times q} matrix of phenotypes.
#' @param response_types Length-`q` character vector with entries
#'   `"continuous"`, `"binary"` (coded 0/1) or `"count"` (non-negative integers,
#'   negative binomial). Multinomial phenotypes are not implemented.
#' @param X_hat \eqn{n_2 \times p} matrix of pre-computed GReX for the genes in
#'   the region (plug-in mode). Columns are standardized internally.
#' @param Z_ref,X_ref,Z_gwas,snp_gene Joint mode: reference-panel genotypes
#'   (\eqn{n_1 \times G}), reference expression (\eqn{n_1 \times p}), GWAS
#'   genotypes (\eqn{n_2 \times G}, same columns as `Z_ref`), and the gene each
#'   SNP column belongs to. The cis-SNP weights \eqn{\gamma} are then sampled
#'   jointly with the rest of the model, conditioning on both the reference
#'   panel and the GWAS phenotypes. Supply either `X_hat` or all four of these.
#' @param covariates Optional \eqn{n_2 \times d} matrix of covariates (e.g. age,
#'   sex, genetic PCs); standardized internally and never subject to selection.
#' @param covariate_level Where covariates enter: `"factor"` (default; Equation 2,
#'   so gene effects are covariate-adjusted effects on the factors) or `"trait"`
#'   (each phenotype gets its own covariate effects in Equation 3).
#' @param count_overdispersion If `TRUE`, count phenotypes get an extra
#'   observation-level random effect \eqn{u_{ik} \sim N(0, }`u_var`\eqn{_k)}.
#' @param pg_sampler Sampler for the Polya-Gamma weights \eqn{PG(y_{ik} + r_k, \theta_{ik})}
#'   of count phenotypes. `"series"` (default) draws the first four terms of
#'   the gamma series exactly and replaces the remainder by a gamma variable
#'   with the remainder's exact mean and variance. It is not an exact
#'   Polya-Gamma draw, but it has the exact mean and variance and costs the
#'   same at every shape. `"hybrid"` is the sampler of version 0.2.0 (Devroye
#'   for the integer part of the shape, a 20-term series for the fractional
#'   part, saddle-point for shapes of 13 and above); it is 5 to 10 times slower
#'   per draw and is kept for cross-checks. Binary phenotypes always use the
#'   exact Devroye sampler.
#' @param gene_update How the gene effects and their indicators are drawn.
#'   `"collapsed"` (default since the development version after 0.6.0) draws
#'   each gene's \eqn{(b_j, I^{(\beta)}_j, U^{(\beta)}_{j\cdot})} jointly from
#'   its full conditional, integrating \eqn{b_j} and \eqn{U^{(\beta)}_j} out of
#'   the draw of \eqn{I^{(\beta)}_j} (closed form, same cost per iteration). It
#'   also stores the Rao-Blackwellized gene inclusion probabilities, given the
#'   rest of the state at each draw, in `draws$pip_rb` (inclusion on any
#'   factor, i.e. [pip()] with `factors = "all"`). `"conditional"` is the
#'   update of version 0.6.0 and earlier: \eqn{b_j}, then
#'   \eqn{I^{(\beta)}_j} given \eqn{b_j}, then each \eqn{U^{(\beta)}_{jl}}; a
#'   gene that is out of the model has \eqn{b_j} drawn from its prior and
#'   re-enters only when that draw happens to fit, so the indicators mix more
#'   slowly. Both are exact Gibbs samplers of the same posterior; in
#'   simulations the collapsed update gave about 1.6 times the effective sample
#'   size of the gene indicators and of \eqn{\pi^{(\beta)}_1}. Use
#'   `"conditional"` to reproduce fits of earlier versions.
#' @param m_init Initial number of factors (default \eqn{\lfloor 3\log q \rfloor}).
#' @param m_fixed If not `NULL`, the number of factors is fixed at this value.
#' @param m_max Maximum number of factors (default `q`).
#' @param epsilon,truncation,min_loadings Rule for dropping factors in the
#'   adaptive step (Bhattacharya and Dunson, 2011, section 3.2). A factor is
#'   redundant, and is dropped, when fewer than `min_loadings` of its loadings
#'   reach `epsilon` in absolute value.
#'
#'   With `truncation = "standardized"` (the default) the loadings are compared
#'   on the latent correlation scale,
#'   \eqn{\lambda^*_{kl} = \lambda_{kl}\,sd(F_l) / \sqrt{\sum_h \lambda_{kh}^2 Var(F_h) + v_k}}.
#'   Here \eqn{v_k} is \eqn{\tau_k^2} for continuous traits, \eqn{\pi^2/3}
#'   for binary traits, and \eqn{\psi_1(1/(1/\bar y_k + 1/r_k))} for counts.
#'   Then \eqn{\lambda^{*2}_{kl}} is the share of trait \eqn{k}'s latent variance
#'   carried by factor \eqn{l}, whatever the trait type, so `epsilon` must lie
#'   in (0, 1). The default `epsilon = 0.1` means "explains less than 1% of
#'   the latent variance".
#'
#'   With `truncation = "raw"` the loadings themselves are compared. They are on
#'   the scale of the standardized continuous traits and on the logit scale for
#'   binary and count traits.
#'
#'   `min_loadings = 2` (the default) also drops factors that load on a single
#'   trait. Such a factor is redundant with a continuous trait's residual, and
#'   for a binary trait it is a per-person random effect that the likelihood
#'   does not identify. `truncation = "raw"`, `min_loadings = 1` and
#'   `add_init = "prior"` reproduce the original rule of Bhattacharya and
#'   Dunson (2011), which earlier versions of this package used.
#' @param add_init How a factor added by the adaptive step is started: `"zero"`
#'   (default) sets its loadings to 0, the prior mean, and `"prior"` draws them
#'   from the prior as in Bhattacharya and Dunson (2011). Every other new
#'   parameter is drawn from its prior in both cases. Prior draws can start a
#'   new factor in a quasi-separated mode for a binary trait (a huge loading
#'   with factor scores lined up with the 0/1 outcome), from which the Gibbs
#'   sampler rarely escapes.
#' @param loading_prior Prior on the loadings. `"mgp"` (default) is the
#'   multiplicative gamma process shrinkage prior of Bhattacharya and Dunson
#'   (2011): loadings are shrunk towards zero but never exactly zero.
#'   `"spike_slab"` keeps that prior as the slab and adds element-wise
#'   inclusion indicators, \eqn{\lambda_{kl} = z_{kl}\tilde\lambda_{kl}},
#'   \eqn{\tilde\lambda_{kl} \sim N(0, \phi_{kl}^{-1}\eta_l^{-1})},
#'   \eqn{z_{kl} \sim Bernoulli(\rho_l)}, \eqn{\rho_l \sim Beta}(`rho_beta`)
#'   (see [fmgpt_priors()]). Loadings are then exactly zero when a trait does
#'   not load on a factor, which makes the posterior inclusion probabilities of
#'   loadings, of gene -> factor -> trait paths and of gene-by-trait effects
#'   (`pip` in [gene_trait_effects()]) available. The number of factors is
#'   set by `column_prior` (default `"cusp"`, below); `epsilon` and
#'   `truncation` are not used. Summarise factors with
#'   [align_factors()], whose default is then `rotation = "match"` (permutation
#'   and sign only), which keeps the exact zeros. Spike-and-slab chains start
#'   from the varimax rotation of the spectral initialization, because
#'   inclusion updates cannot rotate the factors. Gene-level results are
#'   essentially those of `"mgp"`. For which traits a gene affects, keep the
#'   lfsr with a minimum effect size ([trait_claims()]): the gene-by-trait PIP
#'   is not calibrated for that question (see `vignette("fmgpt-2-fitting")`).
#'   With `column_prior = "mgp"`, all-continuous phenotypes and large samples,
#'   extra factors on two traits can persist; the default `"cusp"` removes
#'   most of them.
#' @param rho_prior Prior on the per-factor inclusion probabilities
#'   \eqn{\rho_l} of `loading_prior = "spike_slab"` (ignored, with a warning,
#'   under `"mgp"`). `"per_factor"` (default): independent
#'   \eqn{\rho_l \sim Beta}(`rho_beta`). `"common"`: one inclusion probability
#'   shared by all factors, \eqn{\rho_l = \rho \sim Beta}(`rho_beta`), updated
#'   from the indicators of every factor. `"hierarchical"`:
#'   \eqn{\rho_l \sim Beta(\kappa\mu, \kappa(1-\mu))} with a common mean
#'   \eqn{\mu \sim Beta}(`rho_mu_beta`) and fixed concentration \eqn{\kappa}
#'   (`rho_kappa`, default \eqn{q}); see [fmgpt_priors()]. The posterior mean of
#'   \eqn{\rho_l} is then \eqn{(\kappa\mu + n_l)/(\kappa + q)}, a weighted average
#'   of \eqn{\mu} and the factor's share of included loadings \eqn{n_l/q}.
#'   \eqn{\mu} is drawn by a slice sampler on the logit scale (no tuning);
#'   its draws are in `draws$rho_mu`. In simulations, hierarchical rho
#'   included slightly fewer true-zero loadings than per-factor rho but kept
#'   more spurious factors, increasingly so for larger \eqn{\kappa}: pooling
#'   pulls the \eqn{\rho_l} of nearly empty factors up to \eqn{\mu}, so their
#'   indicators stay on. Keep the default `"per_factor"` unless you want the
#'   pooling, and then \eqn{\kappa \le q}.
#'   A common rho has the same weakness without `column_prior = "cusp"`: it
#'   keeps the indicators of empty factors on, and in simulations the number
#'   of factors then grew towards `m_max`. With CUSP it kept fewer
#'   false loadings than per-factor rho on mixed-type data, but on data with
#'   only continuous traits its chains sometimes merged or split factors.
#'   The default stays `"per_factor"`.
#' @param column_prior Column-level prior of spike-and-slab loadings
#'   (`loading_prior = "spike_slab"` only; ignored with a warning otherwise).
#'   `"cusp"` (default): each column also has an
#'   active/inactive state, from the cumulative shrinkage process (CUSP) of
#'   Legramanti, Durante and Dunson (2020). The prior probability that column
#'   \eqn{l} is inactive increases with \eqn{l}. An active column's loadings
#'   have scale \eqn{\theta_l \sim IG}, an inactive column's the small
#'   `cusp_theta_inf` (see [fmgpt_priors()]). As in Legramanti et al., the
#'   loadings have no local (Student-t) scales under CUSP; with them, the spike
#'   could imitate the slab. Each column's state is drawn with
#'   \eqn{\theta_l} and its excluded loadings integrated out (exact Gibbs, no
#'   tuning). The number of active factors (`draws$n_active`) is then a
#'   posterior quantity. The adaptive step only drops inactive columns, keeping
#'   one inactive spare, or adds a column when all others are active;
#'   `min_loadings`, `epsilon` and `truncation` are not used. Inclusion
#'   probabilities, gene-by-trait PIPs and [align_factors()] count active
#'   columns only; \eqn{B\Lambda^\top} includes every column. `"mgp"`: the
#'   column scales follow the multiplicative gamma process, and the adaptive
#'   step drops a factor with fewer than `min_loadings` included loadings. In simulations, `"mgp"`
#'   kept more spurious factors than `"cusp"`, most of all with continuous
#'   traits.
#' @param n_iter,burnin,thin Total iterations, burn-in and thinning interval.
#' @param n_chains Number of independent chains. With `n_chains > 1` each
#'   chain gets its own L'Ecuyer-CMRG random-number stream (derived from one
#'   draw of the session's stream, so `set.seed()` makes the fit reproducible)
#'   and its own random start; the draws are stacked and `draws$chain` says
#'   which chain each draw came from. All summaries ([pip()],
#'   [gene_trait_effects()], `summary()`) then pool the chains; check their
#'   agreement with [convergence()]. `n_chains = 1` (default) uses the
#'   session's stream directly, exactly as in earlier versions.
#' @param cores Number of chains run at the same time (forked processes via
#'   [parallel::mclapply()]; on Windows the chains run one after the other).
#'   Results do not depend on `cores`.
#' @param ppc If `TRUE`, run posterior predictive checks during sampling: at
#'   every `ppc_every`-th retained draw, replicate data sets are simulated and
#'   summarised (see [ppc()] and [plot_ppc()]). The replicates use their own
#'   random-number stream, so the posterior draws are exactly those of
#'   `ppc = FALSE`.
#' @param ppc_every Interval, in retained draws, between posterior predictive
#'   replicates.
#' @param ppc_seed Optional seed of the posterior predictive stream (chain `c`
#'   uses `ppc_seed + c - 1`). By default it is drawn from the session's
#'   stream, whose state is then put back, so `set.seed()` fixes it too.
#' @param priors Hyperparameters, see [fmgpt_priors()].
#' @param keep_data If `TRUE`, store the prepared data in the fit (`fit$data`),
#'   so [fmgpt_extend()] needs no data arguments. Costs memory of the order of
#'   the phenotype and GReX (or genotype) matrices.
#' @param verbose Print progress (every 10 percent) if `TRUE`.
#'
#' @return An object of class `fmgpt`. Posterior draws (after burn-in and
#'   thinning) are in `draws`: `Lambda` (\eqn{S \times q \times m_{max}}, padded
#'   with `NA` for inactive factors), `B` (\eqn{S \times p \times m_{max}}),
#'   `I_beta`, `m`, `mu`, `tau2`, `r`, `s2`, `pi1_beta`, `pi2_beta`, `a1`, `a2`,
#'   `alpha` and (joint mode) `gamma`. `draws$m` is the number of factors at each
#'   retained draw (trace plot: `plot(fit$draws$m, type = "s")`).
#'   `draws$Lambda_std` holds the standardized loadings \eqn{\lambda^*} (same
#'   layout as `Lambda`, values in (-1, 1)). `draws$communality`
#'   (\eqn{S \times q}) holds the share of each trait's latent variance
#'   explained by its linear predictor, \eqn{h^2_k = Var(\theta_k)/(Var(\theta_k) + v_k)}.
#'   `fmgpt()` warns of possible quasi-separation when a binary trait's
#'   communality exceeds 0.9 in more than 10% of the draws.
#'   `draws$latent_sd` (\eqn{S \times q}) is the latent standard deviation
#'   \eqn{\sqrt{Var(\theta_k) + v_k}} of each trait, used to put
#'   gene-by-trait effects on a common standardized scale (see
#'   [gene_trait_effects()] and [trait_claims()]; stored since 0.6.0).
#'   Use [pip()], [fmgpt_loadings()], [gene_trait_effects()] and `summary()` to
#'   summarise. `grex_cor` is the \eqn{p \times p} correlation of the GReX
#'   (at the posterior-mean weights in joint mode), used by [credible_sets()].
#'   The final sampler state is in `state` (including, in
#'   `state$rng`, the random-number state at the end of the run), so the run
#'   can be continued with [fmgpt_extend()]. With several chains, `state` is a
#'   list of per-chain states (class `fmgpt_states`), `draws$chain` gives the
#'   chain of each draw, and `settings$n_chains` the number of chains.
#'   With `ppc = TRUE`, `ppc` holds the posterior predictive statistics (use
#'   [ppc()]). `scaling` holds the centring and scaling of the inputs, used by
#'   [predict.fmgpt()].
#'
#' @references Canida T, Ye Z, et al. (2026). FM-GPT: Bayesian fine mapping for
#'   phenome-wide transcriptome-wide association studies. PLoS Genetics 22(9):
#'   e1012126.
#'
#'   Bhattacharya A, Dunson DB (2011). Sparse Bayesian infinite factor models.
#'   Biometrika 98(2), 291-306.
#'
#'   Wang S-H, Bai R, Huang H-H (2025). Two-step mixed-type multivariate Bayesian
#'   sparse variable selection with shrinkage priors. Electronic Journal of
#'   Statistics 19, 397-457.
#' @seealso [fit_grex_weights()], [simulate_fmgpt()], [pip()], [bfdr()],
#'   [fmgpt_loadings()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 300, burnin = 100)
#' pip(fit)
#' @export
fmgpt <- function(Y, response_types, X_hat = NULL,
                  Z_ref = NULL, X_ref = NULL, Z_gwas = NULL, snp_gene = NULL,
                  covariates = NULL, covariate_level = c("factor", "trait"),
                  count_overdispersion = FALSE,
                  pg_sampler = c("series", "hybrid"), gene_update = c("collapsed", "conditional"),
                  m_init = NULL, m_fixed = NULL, m_max = NULL, epsilon = 0.1,
                  truncation = c("standardized", "raw"), min_loadings = 2L,
                  add_init = c("zero", "prior"), loading_prior = c("mgp", "spike_slab"),
                  rho_prior = c("per_factor", "hierarchical", "common"), column_prior = c("cusp", "mgp"),
                  n_iter = 5000, burnin = floor(n_iter / 2), thin = 1,
                  n_chains = 1L, cores = 1L, ppc = FALSE, ppc_every = 10L, ppc_seed = NULL,
                  priors = fmgpt_priors(), keep_data = FALSE, verbose = FALSE) {
  call <- match.call()
  set_truncation <- !missing(epsilon) || !missing(truncation)
  set_rho_prior <- !missing(rho_prior)
  set_column_prior <- !missing(column_prior)
  set_min_loadings <- !missing(min_loadings)
  covariate_level <- match.arg(covariate_level)
  pg_sampler <- match.arg(pg_sampler)
  gene_update <- match.arg(gene_update)
  truncation <- match.arg(truncation)
  add_init <- match.arg(add_init)
  loading_prior <- match.arg(loading_prior)
  rho_prior <- match.arg(rho_prior)
  column_prior <- match.arg(column_prior)
  if (loading_prior == "mgp" && set_rho_prior) {
    warning("`rho_prior` is only used with loading_prior = \"spike_slab\".", call. = FALSE)
  }
  if (loading_prior == "mgp" && set_column_prior) {
    warning("`column_prior` is only used with loading_prior = \"spike_slab\".", call. = FALSE)
  }
  if (loading_prior == "mgp") rho_prior <- "per_factor"
  if (loading_prior == "mgp") column_prior <- "mgp"
  cusp <- column_prior == "cusp"
  if (cusp && (set_truncation || set_min_loadings)) {
    warning("`epsilon`, `truncation` and `min_loadings` are not used with column_prior = \"cusp\": ",
            "inactive columns are dropped.", call. = FALSE)
    set_truncation <- FALSE
  }
  if (loading_prior == "spike_slab" && set_truncation && !cusp) {
    warning("`epsilon` and `truncation` are not used with loading_prior = \"spike_slab\": ",
            "a factor is dropped when fewer than `min_loadings` loadings are nonzero.", call. = FALSE)
  }
  check_truncation(epsilon, truncation, min_loadings)
  if (!inherits(priors, "fmgpt_priors")) stop("`priors` must come from fmgpt_priors().", call. = FALSE)
  check_iterations(n_iter, burnin, thin)
  n_chains <- check_count(n_chains, "n_chains")
  cores <- check_count(cores, "cores")
  ppc_every <- check_count(ppc_every, "ppc_every")
  if (!is.null(ppc_seed)) ppc_seed <- check_count(ppc_seed, "ppc_seed")
  dat <- prepare_data(Y, response_types, X_hat, Z_ref, X_ref, Z_gwas, snp_gene,
                      covariates, covariate_level, count_overdispersion, pg_sampler)
  dat$gene_update <- gene_update
  q <- dat$q
  if (is.null(m_max)) m_max <- q
  if (!is.null(m_fixed)) {
    m_fixed <- as.integer(m_fixed)
    if (m_fixed < 1 || m_fixed > m_max) stop("`m_fixed` must be between 1 and `m_max`.", call. = FALSE)
    m_init <- m_fixed
  }
  if (is.null(m_init)) m_init <- max(1L, min(m_max, floor(3 * log(q))))
  if (m_init < 1 || m_init > m_max) stop("`m_init` must be between 1 and `m_max`.", call. = FALSE)
  # CUSP: the initial columns plus one inactive spare (m_fixed counts the spare)
  if (cusp && is.null(m_fixed)) m_init <- min(m_init + 1L, m_max)

  settings <- list(n_iter = n_iter, burnin = burnin, thin = thin, epsilon = epsilon,
                   truncation = truncation, min_loadings = min_loadings, add_init = add_init,
                   m_max = m_max, pg_sampler = pg_sampler, m_fixed = m_fixed, priors = priors,
                   count_overdispersion = isTRUE(count_overdispersion), ppc = isTRUE(ppc),
                   ppc_every = ppc_every, loading_prior = loading_prior,
                   gene_update = gene_update)
  if (loading_prior == "spike_slab") {
    settings$rho_prior <- rho_prior
    settings$column_prior <- column_prior
  }
  t0 <- proc.time()[["elapsed"]]
  keep <- seq(burnin + 1, n_iter, by = thin)
  if (n_chains == 1L) {
    # One chain uses the session's random-number stream directly, as before 0.5.0.
    ppc_rng <- if (settings$ppc) init_ppc_rng(ppc_seed)
    st <- init_state(dat, priors, as.integer(m_init), loading_prior, rho_prior, column_prior)
    st$ppc_rng <- ppc_rng
    run <- run_sampler(st, dat, settings, t_range = c(1L, n_iter), keep = keep,
                       verbose = verbose, t0 = t0)
    store <- run$store
    state <- run$st
    ppc_store <- run$ppc
  } else {
    streams <- chain_streams(n_chains)
    user_rng <- save_rng()
    on.exit(restore_rng(user_rng), add = TRUE)
    runs <- run_chains(n_chains, cores, function(ch) {
      assign(".Random.seed", streams[[ch]], envir = globalenv())
      ppc_rng <- if (settings$ppc) init_ppc_rng(if (!is.null(ppc_seed)) ppc_seed + ch - 1L)
      st <- init_state(dat, priors, as.integer(m_init), loading_prior, rho_prior, column_prior)
      st$ppc_rng <- ppc_rng
      run_sampler(st, dat, settings, t_range = c(1L, n_iter), keep = keep,
                  verbose = verbose, t0 = t0, label = sprintf("chain %d: ", ch))
    })
    comb <- combine_chains(runs, dat)
    store <- comb$store
    state <- comb$state
    ppc_store <- comb$ppc
  }
  check_separation(store$communality, dat)
  settings$n_chains <- n_chains
  settings$last_keep <- keep[length(keep)]
  settings$runtime <- proc.time()[["elapsed"]] - t0
  fit <- finish_fit(store, state, dat, call, settings, ppc_store)
  fit$data_fingerprint <- data_fingerprint(dat)
  if (isTRUE(keep_data)) fit$data <- dat
  fit
}

# The Gibbs sampler loop for iterations t_range[1]..t_range[2]: a sweep at the
# current number of factors, storing the iterations in `keep`, then the
# adaptive step on m. The iteration number matters (the adaptation probability
# exp(alpha0 + alpha1 t) decays with t), so a resumed run continues the count.
# Returns the final state, with the RNG state at the end of the run in
# st$rng, and the store of retained draws.
run_sampler <- function(st, dat, settings, t_range, keep, verbose = FALSE,
                        t0 = proc.time()[["elapsed"]], label = "", s_offset = 0L) {
  st$rng <- NULL
  priors <- settings$priors
  store <- init_store(dat, length(keep), settings$m_max, spike_slab = is_spike_slab(st),
                      rho_hier = is_rho_hierarchical(st), cusp = is_cusp(st))
  # Posterior predictive replicates at every ppc_every-th retained draw
  # (counting from the start of the run, so an extension keeps the schedule),
  # simulated from their own random-number stream st$ppc_rng.
  do_ppc <- isTRUE(settings$ppc)
  if (do_ppc) {
    spec <- ppc_spec(dat)
    ppc_at <- (s_offset + seq_along(keep)) %% settings$ppc_every == 0L
    ppc <- init_ppc_store(spec, sum(ppc_at))
    i_ppc <- 0L
  }
  n_total <- t_range[2]
  s <- 0L
  if (t_range[2] >= t_range[1]) {
    for (t in seq.int(t_range[1], t_range[2])) {
      st <- gibbs_sweep(st, dat, priors)
      # Store before adapting, so every draw is a state after a full sweep (a
      # column added at this iteration is first updated by the next sweep).
      if (s < length(keep) && t == keep[s + 1L]) {
        s <- s + 1L
        store <- store_draw(store, s, st, dat)
        if (do_ppc && ppc_at[s]) {
          i_ppc <- i_ppc + 1L
          res <- ppc_draw(st, dat, spec)
          st$ppc_rng <- res$rng
          ppc <- store_ppc(ppc, i_ppc, res)
        }
      }
      if (is.null(settings$m_fixed) && t > priors$adapt_start &&
          stats::runif(1) < exp(priors$adapt_alpha0 + priors$adapt_alpha1 * t)) {
        st <- adapt_factors(st, dat, priors, settings$epsilon, settings$m_max,
                            settings$truncation, settings$min_loadings, settings$add_init)
      }
      if (verbose && t %% max(1L, n_total %/% 10L) == 0L) {
        message(sprintf("%siteration %d/%d  m = %d  (%.1fs)", label, t, n_total, ncol(st$Lambda),
                        proc.time()[["elapsed"]] - t0))
      }
    }
  }
  st$rng <- save_rng()
  list(st = st, store = store, ppc = if (do_ppc) ppc)
}

save_rng <- function() list(seed = get(".Random.seed", envir = globalenv()), kind = RNGkind())

check_count <- function(x, what) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x)) {
    stop("`", what, "` must be a positive integer.", call. = FALSE)
  }
  as.integer(x)
}

# One independent L'Ecuyer-CMRG stream per chain, seeded by one draw from the
# session's random-number stream; the session's generator kind and state
# (after that draw) are restored.
chain_streams <- function(n_chains) {
  seed <- sample.int(.Machine$integer.max, 1L)
  user_rng <- save_rng()
  on.exit(restore_rng(user_rng))
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  s <- get(".Random.seed", envir = globalenv())
  out <- vector("list", n_chains)
  for (ch in seq_len(n_chains)) {
    out[[ch]] <- s
    s <- parallel::nextRNGStream(s)
  }
  out
}

# Run fun(1), ..., fun(n_chains), on `cores` forked processes where possible.
# Each chain sets its own random-number stream, so results do not depend on
# `cores`.
run_chains <- function(n_chains, cores, fun) {
  cores <- min(cores, n_chains)
  if (cores > 1L && .Platform$OS.type == "windows") {
    message("cores > 1 needs forking, which Windows lacks: running the chains sequentially.")
    cores <- 1L
  }
  if (cores == 1L) return(lapply(seq_len(n_chains), fun))
  res <- parallel::mclapply(seq_len(n_chains), fun, mc.cores = cores, mc.set.seed = FALSE,
                            mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), TRUE)
  if (any(bad)) {
    msg <- if (inherits(res[[which(bad)[1]]], "try-error")) {
      conditionMessage(attr(res[[which(bad)[1]]], "condition"))
    } else {
      "a worker process failed"
    }
    stop("Chain ", which(bad)[1], " failed: ", msg, call. = FALSE)
  }
  res
}

# Stack the draws of several chains (draws$chain gives each draw's chain) and
# collect the final states.
combine_chains <- function(runs, dat) {
  stores <- lapply(runs, function(r) name_store(r$store, dat))
  store <- Reduce(bind_draws, stores)
  store$chain <- rep(seq_along(stores), vapply(stores, function(x) length(x$m), 1L))
  ppc <- NULL
  if (!is.null(runs[[1]]$ppc)) {
    ppc <- Reduce(bind_draws, lapply(runs, `[[`, "ppc"))
    ppc$chain <- rep(seq_along(runs), vapply(runs, function(r) nrow(r$ppc$cond_stats), 1L))
  }
  list(store = store, state = structure(lapply(runs, `[[`, "st"), class = "fmgpt_states"),
       ppc = ppc)
}

# Keep draws `idx` (along the first dimension) of every element of `draws`.
subset_draws <- function(draws, idx) {
  lapply(draws, function(x) {
    if (is.null(x)) return(x)
    switch(as.character(length(dim(x))),
           "0" = x[idx], "1" = x[idx], "2" = x[idx, , drop = FALSE],
           "3" = x[idx, , , drop = FALSE], stop("unexpected draws element"))
  })
}

# Number of chains of a fit, and each draw's chain.
n_chains_of <- function(fit) if (is.null(fit$draws$chain)) 1L else max(fit$draws$chain)
chain_of <- function(fit) fit$draws$chain %||% rep(1L, length(fit$draws$m))

#' Continue an FM-GPT run
#'
#' Runs the sampler of an existing fit for `n_iter` more iterations, starting
#' from its final state, and appends the new draws. This replaces refitting
#' from scratch when the running PIPs (see [plot_running_pip()]) or other
#' traces have not settled.
#'
#' The prepared data are not stored in a fit unless it was made with
#' `keep_data = TRUE`, so pass the same data as to [fmgpt()]: `Y` and either
#' `X_hat` or the four joint-mode arguments, plus `covariates` if the fit used
#' them. Response types, covariate level, overdispersion, sampler settings and
#' priors are taken from the fit. A fingerprint of the data stored at fit time
#' (dimensions and weighted sums) catches data that differ from the original.
#'
#' The iteration counter continues at the fit's `n_iter + 1`, which matters
#' because the adaptation probability of the number of factors decays with the
#' iteration number. With `rng = "continue"` (default) the random-number
#' generator is put back in the state it had at the end of the run, so a fit of
#' 200 iterations extended by 100 has exactly the draws of a single run of 300
#' iterations with the same seed (when `thin` is unchanged). With
#' `rng = "current"` the session's current random-number state is used.
#'
#' There is no burn-in on the extension. Thinning continues the schedule of the
#' original run (the next retained iteration is the last retained one plus
#' `thin`). Use `discard_old = TRUE` to drop the earlier draws, which turns the
#' whole original run into burn-in.
#'
#' Fits with several chains (`n_chains > 1` in [fmgpt()]) extend every chain.
#'
#' @param fit An `fmgpt` object.
#' @param n_iter Number of additional iterations.
#' @param Y,X_hat,Z_ref,X_ref,Z_gwas,snp_gene,covariates The data the fit was
#'   made with (not needed when the fit was made with `keep_data = TRUE`).
#' @param thin Thinning interval of the extension (default: that of the fit).
#' @param rng `"continue"` or `"current"`, see Details.
#' @param discard_old If `TRUE`, keep only the draws of the extension.
#' @param cores Number of cores for multi-chain fits (see [fmgpt()]).
#' @param verbose Print progress.
#' @return The extended `fmgpt` object. `settings$n_iter` is the total number
#'   of iterations, `settings$runtime` the total run time, and
#'   `settings$burnin` is unchanged unless `discard_old = TRUE` (then it is the
#'   old `n_iter`).
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas,
#'              n_iter = 200, burnin = 100)
#' fit <- fmgpt_extend(fit, 100, Y = sim$Y, X_hat = sim$grex_gwas)
#' length(fit$draws$m)   # 200 retained draws
#' @export
fmgpt_extend <- function(fit, n_iter, Y = NULL, X_hat = NULL, Z_ref = NULL, X_ref = NULL,
                         Z_gwas = NULL, snp_gene = NULL, covariates = NULL,
                         thin = fit$settings$thin, rng = c("continue", "current"),
                         discard_old = FALSE, cores = 1L, verbose = FALSE) {
  stopifnot(inherits(fit, "fmgpt"))
  vb_refuse(fit, "fmgpt_extend()")
  rng <- match.arg(rng)
  if (!is.numeric(n_iter) || length(n_iter) != 1L || n_iter < 1 || n_iter != round(n_iter)) {
    stop("`n_iter` must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(thin) || length(thin) != 1L || thin < 1) stop("`thin` must be >= 1.", call. = FALSE)
  dat <- extend_data(fit, Y, X_hat, Z_ref, X_ref, Z_gwas, snp_gene, covariates)
  set <- fit$settings
  n_old <- set$n_iter
  last_keep <- set$last_keep %||% (set$burnin + 1 + floor((n_old - set$burnin - 1) / set$thin) * set$thin)
  first <- max(last_keep + thin, n_old + 1)
  n_new <- n_old + n_iter
  keep <- if (first <= n_new) seq(first, n_new, by = thin) else integer(0)
  if (!length(keep)) stop("No draw would be retained: use a larger `n_iter` or smaller `thin`.", call. = FALSE)
  t0 <- proc.time()[["elapsed"]]
  set$thin <- thin
  s_offset <- length(fit$draws$m) %/% n_chains_of(fit)
  runs <- extend_chains(fit, dat, set, c(n_old + 1L, n_new), keep, rng, cores, verbose, t0, s_offset)
  new_store <- name_store(runs$store, dat)
  store <- if (discard_old) new_store else bind_draws(fit$draws, new_store)
  if (!is.null(store$chain)) store <- subset_draws(store, order(store$chain))
  ppc <- NULL
  if (!is.null(runs$ppc)) {
    old <- fit$ppc[intersect(names(fit$ppc), ppc_draw_names)]
    ppc <- if (discard_old || is.null(fit$ppc)) runs$ppc else bind_draws(old, runs$ppc)
    if (!is.null(ppc$chain)) ppc <- subset_draws(ppc, order(ppc$chain))
  }
  set$n_iter <- n_new
  set$last_keep <- keep[length(keep)]
  if (discard_old) set$burnin <- n_old
  set$runtime <- set$runtime + proc.time()[["elapsed"]] - t0
  check_separation(store$communality, dat)
  out <- finish_fit(store, runs$state, dat, fit$call, set, ppc)
  out$data_fingerprint <- fit$data_fingerprint
  if (!is.null(fit[["data"]])) out[["data"]] <- fit[["data"]]
  copy <- setdiff(names(fit), names(out))
  out[copy] <- fit[copy]
  out
}

# Run every chain of a fit over t_range, from its final state.
extend_chains <- function(fit, dat, set, t_range, keep, rng, cores, verbose, t0, s_offset) {
  if (!inherits(fit$state, "fmgpt_states")) {
    st <- fit$state
    if (rng == "continue") restore_rng(st$rng)
    run <- run_sampler(st, dat, set, t_range = t_range, keep = keep, verbose = verbose, t0 = t0,
                       s_offset = s_offset)
    return(list(state = run$st, store = run$store, ppc = run$ppc))
  }
  states <- fit$state
  n_chains <- length(states)
  if (rng == "continue") {
    for (st in states) if (is.null(st$rng)) restore_rng(NULL)
    streams <- lapply(states, function(st) st$rng)
  } else {
    streams <- lapply(chain_streams(n_chains), function(s) list(seed = s, kind = NULL))
  }
  user_rng <- save_rng()
  on.exit(restore_rng(user_rng), add = TRUE)
  runs <- run_chains(n_chains, check_count(cores, "cores"), function(ch) {
    if (is.null(streams[[ch]]$kind)) RNGkind("L'Ecuyer-CMRG") else do.call(RNGkind, as.list(streams[[ch]]$kind))
    assign(".Random.seed", streams[[ch]]$seed, envir = globalenv())
    run_sampler(states[[ch]], dat, set, t_range = t_range, keep = keep, verbose = verbose,
                t0 = t0, label = sprintf("chain %d: ", ch), s_offset = s_offset)
  })
  comb <- combine_chains(runs, dat)
  list(state = comb$state, store = comb$store, ppc = comb$ppc)
}

restore_rng <- function(rng) {
  if (is.null(rng)) {
    stop("This fit has no saved random-number state (made before FMGPT 0.5.0); ",
         "use rng = \"current\".", call. = FALSE)
  }
  do.call(RNGkind, as.list(rng$kind))
  assign(".Random.seed", rng$seed, envir = globalenv())
  invisible(TRUE)
}

# Rebuild the prepared data of a fit and check it against the fingerprint.
extend_data <- function(fit, Y, X_hat, Z_ref, X_ref, Z_gwas, snp_gene, covariates) {
  given <- !vapply(list(Y, X_hat, Z_ref, X_ref, Z_gwas, snp_gene, covariates), is.null, TRUE)
  if (!any(given) && !is.null(fit[["data"]])) {
    dat <- fit[["data"]]
    dat$gene_update <- fit$settings$gene_update %||% "conditional"
    return(dat)
  }
  if (is.null(Y)) {
    stop("Pass the data the fit was made with (`Y` and `X_hat`, or `Y` and the joint-mode ",
         "arguments), or fit with keep_data = TRUE.", call. = FALSE)
  }
  if (!is.na(fit$covariate_level) && is.null(covariates)) {
    stop("This fit used covariates: pass `covariates` too.", call. = FALSE)
  }
  if (is.na(fit$covariate_level) && !is.null(covariates)) {
    stop("This fit used no covariates, but `covariates` was given.", call. = FALSE)
  }
  set <- fit$settings
  od <- set$count_overdispersion %||% !is.null(fit$draws$u_var)
  dat <- prepare_data(Y, fit$response_types, X_hat, Z_ref, X_ref, Z_gwas, snp_gene, covariates,
                      if (is.na(fit$covariate_level)) "factor" else fit$covariate_level, od,
                      set$pg_sampler)
  dat$gene_update <- set$gene_update %||% "conditional"
  if (dat$mode != fit$mode) {
    stop("The fit is in ", fit$mode, " mode but the data given are for ", dat$mode, " mode.",
         call. = FALSE)
  }
  if (!identical(dat$gene_names %||% paste0("gene", seq_len(dat$p)), fit$gene_names)) {
    stop("The genes (columns) differ from those the fit was made with.", call. = FALSE)
  }
  if (!is.null(fit$data_fingerprint) &&
      !isTRUE(all.equal(fit$data_fingerprint, data_fingerprint(dat), tolerance = 1e-10))) {
    stop("The data differ from those the fit was made with.", call. = FALSE)
  }
  dat
}

# Cheap fingerprint of the prepared data: dimensions and position-weighted
# sums. The weights are not linear in the position, because standardized
# columns sum to zero and a linear weight would miss permuted columns.
data_fingerprint <- function(dat) {
  wsum <- function(M) if (is.null(M)) NA_real_ else sum(as.numeric(M) * sin(seq_along(M)))
  c(n2 = dat$n2, q = dat$q, p = dat$p, d = dat$d %||% 0,
    Y = wsum(dat$Y), X_hat = wsum(dat$X_hat), Z_gwas = wsum(dat$Z_gwas),
    Z_ref = wsum(dat$gx$Z_ref), X_ref = wsum(dat$gx$X_ref), C = wsum(dat$C))
}

# Append the draws of `b` to those of `a` along the first dimension.
# An element present on one side only (e.g. `latent_sd`, stored since 0.6.0,
# when extending an older fit) is padded with NA for the draws of the other
# side, so every element keeps one row per draw.
bind_draws <- function(a, b) {
  nms <- union(names(a), names(b))
  na <- if (!is.null(a$m)) length(a$m)
  nb <- if (!is.null(b$m)) length(b$m)
  out <- lapply(stats::setNames(nms, nms), function(nm) {
    x <- a[[nm]]
    y <- b[[nm]]
    if (is.null(x) && !is.null(y) && !is.null(na)) x <- na_draws_like(y, na)
    if (is.null(y) && !is.null(x) && !is.null(nb)) y <- na_draws_like(x, nb)
    bind_rows_any(x, y)
  })
  out
}

# NA draws with the layout of `x` (draws along the first dimension) and `n` draws.
na_draws_like <- function(x, n) {
  d <- dim(x)
  if (is.null(d)) return(rep(NA, n))
  array(NA_real_, c(n, d[-1]), dimnames = c(list(NULL), dimnames(x)[-1]))
}

bind_rows_any <- function(x, y) {
  if (is.null(x)) return(y)
  if (is.null(y)) return(x)
  dx <- dim(x)
  if (is.null(dx)) return(c(x, y))
  if (length(dx) == 2L) {
    out <- rbind(x, y)
    dimnames(out) <- if (is.null(colnames(x))) NULL else list(NULL, colnames(x))
    return(out)
  }
  n1 <- dx[1]
  n2 <- dim(y)[1]
  out <- array(NA_real_, c(n1 + n2, dx[-1]), dimnames = dimnames(x))
  out[seq_len(n1), , ] <- x
  out[n1 + seq_len(n2), , ] <- y
  out
}

# One full Gibbs sweep at a fixed number of factors (steps 1-10 of
# the manuscript). The adaptive step on m is applied separately.
gibbs_sweep <- function(st, dat, pr) {
  st <- update_r(st, dat, pr)
  st <- update_psi(st, dat)
  st <- update_u(st, dat, pr)
  st <- update_tau2(st, dat, pr)
  st <- update_mu_alpha(st, dat, pr)
  st <- update_factor_block(st, dat, pr)
  if (dat$mode == "joint") st <- update_grex_joint(st, dat, pr)
  st <- update_alpha_factor(st, dat, pr)
  st <- update_gene_block(st, dat, pr)
  st
}

# Warn when a binary phenotype's communality h_k^2 = Var(theta_k) /
# (Var(theta_k) + pi^2/3) is near 1 in many draws. A factor then acts as a
# per-person random effect for that trait, which one Bernoulli observation per
# person cannot identify (quasi-separation).
# h^2 > 0.9 means sd(theta_k) > 5.4 on the logit scale, so the fitted
# probabilities are pushed to 0 or 1.
check_separation <- function(communality, dat, threshold = 0.9, prop = 0.1) {
  if (!length(dat$idx_bin) || !nrow(communality)) return(invisible(character()))
  frac <- colMeans(communality[, dat$idx_bin, drop = FALSE] > threshold)
  bad <- dat$idx_bin[frac > prop]
  nms <- (dat$phen_names %||% paste0("y", seq_len(dat$q)))[bad]
  if (length(bad)) {
    warning("Possible quasi-separation: the latent-scale communality of binary phenotype(s) ",
            paste(nms, collapse = ", "), " exceeds ", threshold, " in more than ",
            100 * prop, "% of retained draws (fit$draws$communality). Their loadings and ",
            "B Lambda' are unreliable; use a smaller `epsilon` and compare several chains.",
            call. = FALSE)
  }
  invisible(nms)
}

check_truncation <- function(epsilon, truncation, min_loadings) {
  if (!is.numeric(epsilon) || length(epsilon) != 1L || !(epsilon > 0)) {
    stop("`epsilon` must be a single positive number.", call. = FALSE)
  }
  if (truncation == "standardized" && epsilon >= 1) {
    stop("With truncation = \"standardized\", `epsilon` must be below 1 ",
         "(standardized loadings lie in (-1, 1)).", call. = FALSE)
  }
  if (!is.numeric(min_loadings) || length(min_loadings) != 1L || min_loadings < 1 ||
      min_loadings != round(min_loadings)) {
    stop("`min_loadings` must be a positive integer.", call. = FALSE)
  }
  invisible(TRUE)
}

check_iterations <- function(n_iter, burnin, thin) {
  if (!is.numeric(n_iter) || n_iter < 1 || !is.numeric(burnin) || burnin < 0 ||
      burnin >= n_iter || !is.numeric(thin) || thin < 1) {
    stop("Need n_iter >= 1, 0 <= burnin < n_iter and thin >= 1.", call. = FALSE)
  }
  invisible(TRUE)
}

prepare_data <- function(Y, response_types, X_hat, Z_ref, X_ref, Z_gwas, snp_gene,
                         covariates, covariate_level, count_overdispersion,
                         pg_sampler = "series") {
  Y <- as.matrix(Y)
  storage.mode(Y) <- "double"
  n2 <- nrow(Y)
  q <- ncol(Y)
  if (anyNA(Y)) stop("`Y` contains missing values.", call. = FALSE)
  response_types <- as.character(response_types)
  if (length(response_types) != q) stop("`response_types` must have length ncol(Y).", call. = FALSE)
  bad <- setdiff(unique(response_types), c("continuous", "binary", "count"))
  if (length(bad)) {
    stop("Unsupported response type(s): ", paste(bad, collapse = ", "),
         ". Use \"continuous\", \"binary\" or \"count\".", call. = FALSE)
  }
  idx_cont <- which(response_types == "continuous")
  idx_bin <- which(response_types == "binary")
  idx_count <- which(response_types == "count")
  if (length(idx_bin) && any(!Y[, idx_bin] %in% c(0, 1))) {
    stop("Binary phenotypes must be coded 0/1.", call. = FALSE)
  }
  if (length(idx_count) && any(Y[, idx_count] < 0 | Y[, idx_count] != round(Y[, idx_count]))) {
    stop("Count phenotypes must be non-negative integers.", call. = FALSE)
  }
  y_center <- rep(0, q)
  y_scale <- rep(1, q)
  if (length(idx_cont)) {
    y_center[idx_cont] <- colMeans(Y[, idx_cont, drop = FALSE])
    y_scale[idx_cont] <- apply(Y[, idx_cont, drop = FALSE], 2, stats::sd)
    if (any(y_scale[idx_cont] == 0)) stop("A continuous phenotype is constant.", call. = FALSE)
    Y[, idx_cont] <- sweep(sweep(Y[, idx_cont, drop = FALSE], 2, y_center[idx_cont]), 2,
                           y_scale[idx_cont], `/`)
  }
  for (k in c(idx_bin, idx_count)) {
    if (length(unique(Y[, k])) < 2) stop("Phenotype ", k, " has no variation.", call. = FALSE)
  }
  idx_disc <- c(idx_bin, idx_count)
  idx_disc <- sort(idx_disc)
  xi_base <- matrix(0, n2, q)
  if (length(idx_bin)) xi_base[, idx_bin] <- 1
  if (length(idx_count)) xi_base[, idx_count] <- Y[, idx_count]

  dat <- list(Y = Y, response_types = response_types, n2 = n2, q = q,
              idx_cont = idx_cont, idx_bin = idx_bin, idx_count = idx_count,
              idx_disc = idx_disc, xi_base = xi_base, y_center = y_center,
              y_scale = y_scale, count_od = isTRUE(count_overdispersion) && length(idx_count) > 0,
              phen_names = colnames(Y), pg_sampler = pg_sampler)
  dat$const_psi <- response_types == "continuous"

  joint_args <- !vapply(list(Z_ref, X_ref, Z_gwas, snp_gene), is.null, TRUE)
  if (!is.null(X_hat) && any(joint_args)) {
    stop("Supply either `X_hat` (plug-in mode) or `Z_ref`, `X_ref`, `Z_gwas`, `snp_gene` (joint mode), not both.",
         call. = FALSE)
  }
  if (!is.null(X_hat)) {
    X_hat <- as.matrix(X_hat)
    if (nrow(X_hat) != n2) stop("`X_hat` must have nrow(Y) rows.", call. = FALSE)
    dat$mode <- "plugin"
    dat$X_hat <- standardize_cols(X_hat, "X_hat")
    dat$XtX <- crossprod(dat$X_hat)
    dat$p <- ncol(X_hat)
    dat$gene_names <- colnames(X_hat)
  } else if (all(joint_args)) {
    gx <- prepare_grex(Z_ref, X_ref, snp_gene, Z_gwas)
    if (nrow(gx$Z_gwas) != n2) stop("`Z_gwas` must have nrow(Y) rows.", call. = FALSE)
    dat$mode <- "joint"
    dat$gx <- gx
    dat$Z_gwas <- gx$Z_gwas
    dat$ZGtZG <- gx$ZGtZG
    dat$gx$Z_gwas <- dat$gx$ZGtZG <- NULL
    dat$p <- gx$p
    dat$gene_names <- gx$gene_names
  } else {
    stop("Supply `X_hat`, or all of `Z_ref`, `X_ref`, `Z_gwas` and `snp_gene`.", call. = FALSE)
  }

  dat$has_cov <- !is.null(covariates)
  dat$cov_level <- covariate_level
  if (dat$has_cov) {
    C <- as.matrix(covariates)
    if (nrow(C) != n2) stop("`covariates` must have nrow(Y) rows.", call. = FALSE)
    dat$C <- standardize_cols(C, "covariates")
    dat$CtC <- crossprod(dat$C)
    dat$d <- ncol(C)
    dat$cov_names <- colnames(covariates)
  }
  dat
}

init_state <- function(dat, pr, m, loading_prior = "mgp", rho_prior = "per_factor",
                       column_prior = "mgp") {
  n2 <- dat$n2
  q <- dat$q
  p <- dat$p
  Y <- dat$Y
  st <- list()
  # intercepts and dispersion
  st$r <- rep(NA_real_, q)
  st$mu <- numeric(q)
  for (k in dat$idx_bin) st$mu[k] <- stats::qlogis(min(max(mean(Y[, k]), 0.01), 0.99))
  for (k in dat$idx_count) {
    mk <- mean(Y[, k])
    vk <- stats::var(Y[, k])
    st$r[k] <- if (vk > mk) min(max(mk^2 / (vk - mk), 1), 100) else 50
    st$mu[k] <- log(max(mk, 0.01) / st$r[k])
  }
  st$tau2 <- rep(NA_real_, q)
  st$tau2[dat$idx_cont] <- 0.5
  # spectral initialisation of F and Lambda
  Ys <- Y
  for (k in dat$idx_count) Ys[, k] <- log1p(Y[, k])
  Ys <- scale(Ys)
  m_sv <- min(m, q)
  sv <- svd(Ys, nu = m_sv, nv = m_sv)
  st$F_mat <- sqrt(n2) * sv$u[, seq_len(m_sv), drop = FALSE]
  st$Lambda <- sv$v[, seq_len(m_sv), drop = FALSE] %*% diag(sv$d[seq_len(m_sv)] / sqrt(n2), m_sv)
  if (m > m_sv) {  # more factors than phenotypes: extra columns start at zero loadings
    st$F_mat <- cbind(st$F_mat, matrix(stats::rnorm(n2 * (m - m_sv)), n2))
    st$Lambda <- cbind(st$Lambda, matrix(0, q, m - m_sv))
  }
  st$phi <- matrix(1, q, m)
  st$vartheta <- rep(1, m)
  st$a1 <- 2
  st$a2 <- 3
  st$psi <- matrix(1, n2, q)
  st$psi[, dat$idx_cont] <- rep(1 / st$tau2[dat$idx_cont], each = n2)
  st$Y_tilde <- Y
  st$u <- matrix(0, n2, q)
  st$u_var <- rep(NA_real_, q)
  st$u_var[dat$idx_count] <- 0.1
  # gene effects
  st$s2 <- pr$s2_rate / pr$s2_shape * 2
  st$pi1 <- 0.5
  st$pi2 <- 0.5
  st$b <- matrix(stats::rnorm(p * m, 0, sqrt(st$s2)), p, m)
  st$I_beta <- rep(0, p)
  st$U_beta <- matrix(1, p, m)
  st$B <- matrix(0, p, m)
  if (dat$has_cov) {
    st$alpha <- if (dat$cov_level == "factor") matrix(0, dat$d, m) else matrix(0, q, dat$d)
  }
  if (dat$mode == "joint") {
    st$grex <- init_grex_state(dat$gx, pr)
    st$Gamma <- gamma_matrix(st$grex$gamma, dat$gx$snp_gene, p)
    st$S_xx <- crossprod(st$Gamma, dat$ZGtZG %*% st$Gamma)
  }
  if (loading_prior == "spike_slab") st <- init_spike_slab(st, dat, rho_prior)
  if (loading_prior == "spike_slab" && column_prior == "cusp") st <- init_cusp(st, dat, pr)
  st
}

# CUSP start (no random numbers): every column active except the last, the
# inactive spare, whose loadings start at zero. Active scales theta_l start at
# the mean square of the column's slab values (at least theta_inf), the sticks
# v_h at their prior mean. The MGP shapes and scales are not used.
init_cusp <- function(st, dat, pr) {
  H <- ncol(st$Lambda)
  tinf <- pr$cusp_theta_inf %||% 0.05
  st$Lambdatilde[, H] <- 0
  st$Z_Lambda[, H] <- 0
  st$Lambda[, H] <- 0
  st$theta <- pmax(colMeans(st$Lambdatilde^2), tinf)
  st$theta[H] <- tinf
  st$cusp_c <- rep(H, H)
  st$cusp_v <- c(rep(1 / (1 + (pr$cusp_alpha %||% 5)), H - 1), 1)
  st$a1 <- st$a2 <- NA_real_
  st$vartheta <- rep(NA_real_, H)
  st$phi[] <- 1   # no local scales under CUSP
  st
}

# Spike-and-slab start: the spectral loadings are the slab values, and a
# loading is on where its standardized value reaches 0.1 (the share of the
# trait's latent variance it carries is then at least 1%). rho_l starts at
# the share of loadings on, kept inside (0.05, 0.95); with hierarchical rho,
# their common mean mu starts at the mean of the rho_l. Uses no random numbers.
init_spike_slab <- function(st, dat, rho_prior = "per_factor") {
  # Start from the varimax rotation of the spectral start (F Lambda' unchanged).
  # The principal axes are a dense rotation, and element-wise inclusion updates
  # cannot rotate the factors, so a chain started there can stay in a dense
  # configuration; the sparse truth is usually close to the varimax rotation.
  nz <- which(colSums(st$Lambda^2) > 0)
  if (length(nz) > 1) {
    R <- stats::varimax(st$Lambda[, nz, drop = FALSE])$rotmat
    st$Lambda[, nz] <- st$Lambda[, nz, drop = FALSE] %*% R
    st$F_mat[, nz] <- st$F_mat[, nz, drop = FALSE] %*% R
  }
  st$Lambdatilde <- st$Lambda
  Ls <- standardized_loadings(st, dat)
  st$Z_Lambda <- (abs(Ls) >= 0.1) * 1
  st$Lambda <- st$Z_Lambda * st$Lambdatilde
  st$rho <- pmin(pmax(colMeans(st$Z_Lambda), 0.05), 0.95)
  if (rho_prior == "hierarchical") st$rho_mu <- mean(st$rho)
  if (rho_prior == "common") {
    st$rho <- rep(min(max(mean(st$Z_Lambda), 0.05), 0.95), ncol(st$Z_Lambda))
    st$rho_common <- TRUE
  }
  st
}

is_spike_slab <- function(st) !is.null(st$Z_Lambda)
is_rho_hierarchical <- function(st) !is.null(st$rho_mu)
is_rho_common <- function(st) isTRUE(st$rho_common)
is_cusp <- function(st) !is.null(st$cusp_c)
is_cusp_fit <- function(fit) identical(fit$settings$column_prior, "cusp")
is_spike_slab_fit <- function(fit) identical(fit$settings$loading_prior, "spike_slab")

init_store <- function(dat, S, m_max, spike_slab = FALSE, rho_hier = FALSE, cusp = FALSE) {
  q <- dat$q
  p <- dat$p
  out <- list(
    Lambda = array(NA_real_, c(S, q, m_max)),
    Lambda_std = array(NA_real_, c(S, q, m_max)),
    communality = matrix(NA_real_, S, q),
    latent_sd = matrix(NA_real_, S, q),
    B = array(NA_real_, c(S, p, m_max)),
    I_beta = matrix(NA_real_, S, p),
    m = integer(S),
    mu = matrix(NA_real_, S, q),
    tau2 = matrix(NA_real_, S, q),
    r = matrix(NA_real_, S, q),
    s2 = numeric(S), pi1_beta = numeric(S), pi2_beta = numeric(S),
    a1 = numeric(S), a2 = numeric(S)
  )
  if (spike_slab) out$rho <- matrix(NA_real_, S, m_max)
  if (rho_hier) out$rho_mu <- numeric(S)
  if (cusp) {
    out$theta <- matrix(NA_real_, S, m_max)
    out$active <- matrix(NA, S, m_max)
    out$n_active <- integer(S)
  }
  if (identical(dat$gene_update, "collapsed")) out$pip_rb <- matrix(NA_real_, S, p)
  if (dat$count_od) out$u_var <- matrix(NA_real_, S, q)
  if (dat$has_cov) {
    out$alpha <- if (dat$cov_level == "factor") array(NA_real_, c(S, dat$d, m_max)) else array(NA_real_, c(S, q, dat$d))
  }
  if (dat$mode == "joint") {
    out$gamma <- matrix(NA_real_, S, dat$gx$G)
    out$I_gamma <- matrix(NA_real_, S, dat$gx$G)
  }
  out
}

store_draw <- function(store, s, st, dat) {
  m <- ncol(st$Lambda)
  store$Lambda[s, , seq_len(m)] <- st$Lambda
  lv <- latent_variance(st, dat)
  store$Lambda_std[s, , seq_len(m)] <- standardized_loadings(st, dat, lv)
  store$communality[s, ] <- communality(st, dat, lv)
  store$latent_sd[s, ] <- sqrt(lv$theta + lv$resid)
  store$B[s, , seq_len(m)] <- st$B
  store$I_beta[s, ] <- st$I_beta
  if (!is.null(store$pip_rb)) store$pip_rb[s, ] <- st$pip_rb
  store$m[s] <- m
  store$mu[s, ] <- st$mu
  store$tau2[s, ] <- st$tau2
  store$r[s, ] <- st$r
  store$s2[s] <- st$s2
  store$pi1_beta[s] <- st$pi1
  store$pi2_beta[s] <- st$pi2
  store$a1[s] <- st$a1
  store$a2[s] <- st$a2
  if (!is.null(store$rho)) store$rho[s, seq_len(m)] <- st$rho
  if (!is.null(store$rho_mu)) store$rho_mu[s] <- st$rho_mu
  if (!is.null(store$theta)) {
    act <- st$cusp_c > seq_len(m)
    store$theta[s, seq_len(m)] <- st$theta
    store$active[s, seq_len(m)] <- act
    store$n_active[s] <- sum(act)
  }
  if (dat$count_od) store$u_var[s, ] <- st$u_var
  if (dat$has_cov) {
    if (dat$cov_level == "factor") store$alpha[s, , seq_len(m)] <- st$alpha else store$alpha[s, , ] <- st$alpha
  }
  if (dat$mode == "joint") {
    store$gamma[s, ] <- st$grex$gamma
    store$I_gamma[s, ] <- st$grex$I_gamma
  }
  store
}

# Dimension names of a store of draws.
name_store <- function(store, dat) {
  gnames <- dat$gene_names %||% paste0("gene", seq_len(dat$p))
  pnames <- dat$phen_names %||% paste0("y", seq_len(dat$q))
  dimnames(store$Lambda) <- dimnames(store$Lambda_std) <- list(NULL, pnames, NULL)
  dimnames(store$B) <- list(NULL, gnames, NULL)
  colnames(store$I_beta) <- gnames
  if (!is.null(store$pip_rb)) colnames(store$pip_rb) <- gnames
  colnames(store$communality) <- colnames(store$latent_sd) <- colnames(store$mu) <- colnames(store$tau2) <- colnames(store$r) <- pnames
  if (dat$has_cov) {
    cnames <- dat$cov_names %||% paste0("cov", seq_len(dat$d))
    if (dat$cov_level == "factor") {
      dimnames(store$alpha) <- list(NULL, cnames, NULL)
    } else {
      dimnames(store$alpha) <- list(NULL, pnames, cnames)
    }
  }
  store
}

finish_fit <- function(store, st, dat, call, settings, ppc = NULL) {
  gnames <- dat$gene_names %||% paste0("gene", seq_len(dat$p))
  pnames <- dat$phen_names %||% paste0("y", seq_len(dat$q))
  store <- name_store(store, dat)
  fit <- list(draws = store, state = st, call = call, settings = settings,
              response_types = dat$response_types, mode = dat$mode,
              covariate_level = if (dat$has_cov) dat$cov_level else NA_character_,
              y_center = dat$y_center, y_scale = dat$y_scale,
              gene_names = gnames, phenotype_names = pnames)
  if (dat$has_cov) fit$covariate_names <- dat$cov_names %||% paste0("cov", seq_len(dat$d))
  if (dat$mode == "joint") {
    gx <- dat$gx
    g_mean <- colMeans(store$gamma)
    fit$gamma <- numeric(gx$G)
    fit$gamma[gx$snp_order] <- g_mean
    fit$pip_snp <- numeric(gx$G)
    fit$pip_snp[gx$snp_order] <- colMeans(store$I_gamma)
    fit$X_hat <- dat$Z_gwas %*% gamma_matrix(g_mean, gx$snp_gene, gx$p)
    colnames(fit$X_hat) <- gnames
    fit$snp_order <- gx$snp_order
    fit$snp_gene_sorted <- gx$snp_gene
  }
  fit$grex_cor <- grex_correlation(if (dat$mode == "joint") fit$X_hat else dat$X_hat, gnames)
  fit$scaling <- data_scaling(dat)
  if (!is.null(ppc)) fit$ppc <- finish_ppc(ppc, dat, settings)
  structure(fit, class = "fmgpt")
}

# Centring and scaling applied to the inputs, needed to standardize new data
# in predict(): X_hat (plug-in), Z_gwas (joint, columns in sorted SNP order)
# and covariates.
data_scaling <- function(dat) {
  sc <- function(M) list(center = attr(M, "scaled:center"), scale = attr(M, "scaled:scale"))
  out <- list()
  if (dat$mode == "plugin") out$X_hat <- sc(dat$X_hat) else out$Z_gwas <- sc(dat$Z_gwas)
  if (dat$has_cov) out$covariates <- sc(dat$C)
  out
}

# GReX correlation between genes (0 for a gene with constant GReX).
grex_correlation <- function(X, gnames) {
  R <- suppressWarnings(stats::cor(X))
  R[is.na(R)] <- 0
  diag(R) <- 1
  dimnames(R) <- list(gnames, gnames)
  R
}

`%||%` <- function(a, b) if (is.null(a)) b else a
