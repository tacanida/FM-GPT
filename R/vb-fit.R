#' FM-GPT by variational Bayes (experimental)
#'
#' Fits the FM-GPT model of [fmgpt()] by coordinate-ascent variational
#' inference (CAVI) instead of Gibbs sampling. The loadings get the
#' multiplicative gamma process prior. The gene block uses the paired
#' spike-and-slab family of varbvs (Carbonetto and Stephens, 2012), extended to
#' FM-GPT's gene-level and gene-by-factor indicators. The inclusion
#' probabilities \eqn{\pi^{(\beta)}_1, \pi^{(\beta)}_2} get Beta variational
#' posteriors under the Beta priors of [fmgpt_priors()] (`pi_method`, see below).
#'
#' Continuous phenotypes are Gaussian. Binary and count phenotypes use the
#' Polya-Gamma variational bound (Durante and Rigon, 2019), which for binary
#' traits equals the bound of Jaakkola and Jordan (2000); the negative binomial
#' dispersion \eqn{r_k} is a point estimate (the maximizer of the bound under
#' its gamma prior).
#'
#' **Still experimental.** No `count_overdispersion`. Variational posteriors of spike-and-slab models are overconfident when
#' predictors are correlated: with correlated GReX the PIP tends to go to one
#' of the correlated genes. Compare with [fmgpt()] before relying on the PIPs.
#'
#' **Joint mode.** With `Z_ref`, `X_ref`, `Z_gwas` and `snp_gene`, the cis-SNP
#' weights \eqn{\gamma} are fitted jointly with the rest of the model, as in
#' [fmgpt()]: each cis-SNP gets the paired spike-and-slab family of varbvs,
#' informed by the reference panel and by the GWAS factor model;
#' \eqn{\pi^{(\gamma)}_j} gets a Beta variational posterior, and \eqn{\sigma^2_j}
#' and \eqn{\upsilon^2_j} are point estimates. The GWAS GReX are
#' \eqn{Z^G\Gamma}, not standardized, as in [fmgpt()].
#' **SNP PIPs (`pip_snp`) are overconfident:** with linkage disequilibrium among
#' a gene's cis-SNPs the mean-field fit tends to put the inclusion on one of the
#' correlated SNPs. In simulations with sparse cis-SNP weights, selecting SNPs
#' at a Bayesian FDR of 10% gave a realized FDR of 13% (6.7% with [fmgpt()]),
#' while gene PIPs and the GReX matched [fmgpt()]. Use [fmgpt()] for SNP-level
#' claims.
#'
#' **Inclusion probabilities.** With `pi_method = "mean_field"` (default),
#' \eqn{q(\pi^{(\beta)}_1)} and \eqn{q(\pi^{(\beta)}_2)} are Beta distributions
#' updated in every sweep, from the expected numbers of included genes and of
#' included gene-by-factor pairs (conjugate updates; in the gene updates
#' \eqn{\log\pi} becomes \eqn{E[\log\pi]}). One fit per start. Like any
#' mean-field posterior of a hyperparameter, \eqn{q(\pi)} is narrower than the
#' posterior, which makes the PIPs of null genes somewhat smaller than with a
#' grid. `pi_method = "adaptive"` then refits the model at the 3 by 3
#' Gauss-Hermite nodes of a normal approximation of
#' \eqn{q(\mathrm{logit}\,\pi_1)\,q(\mathrm{logit}\,\pi_2)} with \eqn{\pi} fixed,
#' and averages the 9 fits with weights proportional to the rule weight times
#' exp(ELBO) times the prior divided by the normal density (quadrature of the
#' posterior of \eqn{\pi}). `pi_method = "grid"` is the scheme of varbvs: the
#' model is fitted at every point of a fixed grid (`pi1_grid`, `pi2_grid`; see
#' `two_pass`, `pass1`) and the fits are averaged with weights proportional to
#' exp(ELBO) times the prior. In simulations (140 data sets, `m` chosen) the
#' three gave Brier scores of the gene PIPs of 0.053, 0.052 and 0.052 and
#' correlations with the Gibbs PIPs of 0.983, 0.986 and 0.986; the mean-field fit
#' was a median 1.4 times and the adaptive fit 1.2 times faster than the grid.
#' Most of that run time is the choice of `m`, which is the same for all three;
#' at fixed `m` the mean-field fit was a median 7.5 times and the adaptive fit
#' 2.3 times faster than the grid.
#'
#' **Number of factors.** With `m = NULL`, `m` is chosen by comparing the
#' evidence ELBO \eqn{+\, m\log 2} (the \eqn{m\log 2} is for the sign symmetry of
#' the factors: the posterior has \eqn{2^m} mirror modes of which the
#' variational fit finds one). A factor is effective when at least
#' `min_loadings` of its standardized loadings reach `epsilon` in absolute
#' value, the rule of [fmgpt()]. With `m_select = "forward"` (default), a
#' one-factor model is fitted (mean-field \eqn{q(\pi)} for `pi_method` `"mean_field"`
#' and `"adaptive"`; at the first-pass grid points for `"grid"`, see `pass1`); at
#' the fit with the largest ELBO, factors are added one at a time while the
#' evidence goes up and the new factor is effective. Each added factor is fitted
#' from two starts, the current fit plus a factor started from the leading
#' singular vector of the residual, and a fresh spectral start, keeping the one
#' with the larger ELBO. With `early_reject = TRUE` (default), a candidate
#' that cannot be chosen is stopped early: from the 20th to the 50th sweep, the
#' rest of its ELBO gain is forecast from how fast the gain per sweep shrinks,
#' and a start whose forecast evidence stays more than 2 below the current one
#' stops. The step is rejected early only if both starts stop; if one goes on,
#' a stopped start is resumed to convergence, since a fit can sit on a plateau
#' and then rise. Most of the time of the forward search goes to the last,
#' rejected step. In simulations (204 data sets) this made the whole fit
#' a median 3 times faster (2.9 to 3.2); it chose the same
#' \eqn{m} in 203 data sets (in the other the true one, where the full search
#' did not), with gene PIPs within 0.05. With `m_select = "overfit"`, the model is
#' first fitted with `m_max` factors (as above), the factors
#' that are not effective are dropped, and from there one factor at a time is
#' removed or added while the evidence (for `"grid"`, summed over the first-pass
#' grid points with the grid prior) goes up. Both gave the same accuracy in simulations;
#' `"overfit"` is several times slower because the unneeded factors of the
#' overfitted fit shrink slowly. The table of values tried is returned as
#' `m_selection`, and `q_m` turns the evidence of those fits into a variational
#' posterior over the number of effective factors, \eqn{q(m) \propto
#' \exp(\mathrm{evidence}_m)} (flat prior; the largest evidence per value of
#' \eqn{m}). It costs nothing. Each evidence is a lower bound on
#' \eqn{\log p(y \mid m)}, and the gap can differ between values of \eqn{m}; it
#' covers only the values of \eqn{m} that were fitted (with `"forward"`, up to one
#' more than the chosen \eqn{m}). The evidence of neighbouring values of \eqn{m}
#' usually differs by tens or hundreds, so \eqn{q(m)} is nearly always close to 1
#' at the chosen \eqn{m}: in simulations (204 data sets) it was above 0.93 at the
#' chosen \eqn{m} in every one, including the 4 where that choice was wrong. A
#' value well below 1 marks a close choice; a value near 1 does not confirm it.
#' A step rejected early enters with the evidence it had when it stopped.
#'
#' **Pseudo-draws.** With `n_draws > 0` the fit also holds `n_draws` independent
#' draws from the variational posterior in `fit$draws`, in the format of
#' [fmgpt()]: each draw picks a grid point with its weight and draws every block
#' from that point's variational distribution (point estimates such as
#' \eqn{r_k} and \eqn{s^2} enter as they are). The fit then also has class
#' `fmgpt`, so [summary()], [gene_trait_effects()], [trait_claims()],
#' [pleiotropy()], [credible_sets()], [coinclusion()], [covariate_trait_effects()],
#' [align_factors()], [predict()] and the plots of [plot.fmgpt()] work on it.
#' [pip()] returns the exact PIPs, `fit$pip`, not their Monte Carlo estimates.
#' Within a grid point the blocks are independent under the variational
#' posterior, so co-inclusion and credible sets do not show genes that
#' substitute for each other the way the Gibbs draws do. [convergence()],
#' [fmgpt_extend()], [plot_trace()] and [plot_running_pip()] are about the
#' Markov chain and refuse a variational fit. The draws use R's random number
#' generator; the fit itself does not.
#'
#' @inheritParams fmgpt
#' @param covariates Optional \eqn{n_2 \times d} matrix of covariates,
#'   standardized internally and never selected. They enter at the level set by
#'   `covariate_level`, as in [fmgpt()].
#' @param m Number of factors. If `NULL` (default), it is chosen from the data
#'   (see Details).
#' @param m_select How `m` is chosen when `m = NULL`: `"forward"` (default) or
#'   `"overfit"` (see Details).
#' @param m_max Largest number of factors considered when `m` is chosen, and the
#'   number of factors of the overfitted start of `m_select = "overfit"`
#'   (default \eqn{\min(q, 10)}).
#' @param epsilon,min_loadings Rule for dropping factors when `m` is chosen, as
#'   in [fmgpt()]: a factor is dropped when fewer than `min_loadings` of its
#'   standardized loadings reach `epsilon` in absolute value. It is applied to
#'   the variational means.
#' @param early_reject For `m_select = "forward"`: stop a candidate number of
#'   factors early when the forecast of its evidence shows it cannot be chosen
#'   (default `TRUE`, see Details). `FALSE` fits every candidate to convergence.
#' @param pi_method How the inclusion probabilities are handled:
#'   `"mean_field"` (default), `"adaptive"` or `"grid"` (see Details).
#' @param pi1_grid,pi2_grid For `pi_method = "grid"`: grid values of
#'   \eqn{\pi^{(\beta)}_1} and \eqn{\pi^{(\beta)}_2}, in (0, 1]. The defaults are 5 and 3 values evenly spaced
#'   on the logit scale (\eqn{\pi^{(\beta)}_1} from 0.018 to 0.95,
#'   \eqn{\pi^{(\beta)}_2} from 0.12 to 0.95). The grid is treated as evenly spaced
#'   on the logit scale when weighting. In simulations, a 9 by 5 and a 17 by 9
#'   grid gave the same calibration of the gene PIPs at several times the cost.
#' @param two_pass For `pi_method = "grid"`. If `TRUE` (default), the grid is fitted in two passes, as in
#'   varbvs: first from the spectral start, then every grid point again from
#'   the first-pass fit with the largest ELBO.
#' @param pass1 For `pi_method = "grid"`, grid points of the first pass: `"center"` (default) the middle
#'   value of each of `pi1_grid` and `pi2_grid` (one point), `"subgrid"` the
#'   lowest, middle and highest value of each (at most 9 points), `"full"`
#'   every grid point as varbvs does. The first pass only chooses the common
#'   start of the second, and from the spectral start it needs many more sweeps
#'   than the second pass. In simulations `"center"` gave the same results as
#'   `"subgrid"` (gene PIPs within 0.012) in half the time.
#' @param tol,tol_elbo Convergence: between two sweeps, the largest change of
#'   any gene PIP and of any element of \eqn{E[B\Lambda^\top]} is below `tol`
#'   and the relative change of the ELBO is below `tol_elbo`. Quantities that
#'   depend on the rotation of the factors (`Lambda`, `B`, `pip_factor`) are
#'   not used: mean-field updates drift very slowly along the near-invariance of
#'   the factor model to rotations, with no effect on the ELBO or on
#'   \eqn{E[B\Lambda^\top]}. The ELBO is computed only once the first
#'   criterion holds (and every 10th sweep, to count decreases).
#' @param max_iter Maximum number of CAVI sweeps per grid point and pass.
#' @param n_starts Number of starting points. Start 1 is the spectral start (or
#'   the fit reached while choosing `m`); the others are random rotations of the
#'   factors of the spectral start (drawn from R's random number generator, so
#'   use [set.seed()] for reproducible results). Each start is fitted as set by
#'   `pi_method`, and all fits are averaged with their weights (for
#'   `"mean_field"`, proportional to exp(ELBO)). Mean-field fits from different starts can
#'   reach different optima, which mostly moves intermediate PIPs (0.2 to 0.8);
#'   `pip_starts` shows the spread.
#' @param n_draws Number of pseudo-draws from the variational posterior stored
#'   in `fit$draws` (default 1000; 0 for none). See Details.
#' @param keep_fits If `TRUE`, keep the variational state of every grid point.
#' @param cores Number of grid points fitted at the same time (forked processes
#'   via [parallel::mclapply()]; on Windows they run one after the other).
#'   Results do not depend on `cores`.
#' @return An object of class `fmgptvb` (and `fmgpt` when `n_draws > 0`), with
#'   `pip` (gene PIPs, averaged over the grid: as in [pip()], the probability
#'   that the gene affects at least one factor, \eqn{I^{(\beta)}_j = 1} and some
#'   \eqn{U^{(\beta)}_{jl} = 1}), `pip_factor` (\eqn{p \times m}
#'   gene-by-factor inclusion probabilities), `BLambda` (\eqn{p \times q},
#'   \eqn{E[B\Lambda^\top]}, averaged over the grid), and, at the grid point with
#'   the largest weight, `B`, `Lambda`, `F_mat`, `mu`, `tau2` (continuous
#'   traits), `r` (count traits), `alpha` (covariate effects: \eqn{d \times m} at
#'   factor level, \eqn{q \times d} at trait level), `s2`, `a1`, `a2`.
#'   In joint mode also `gamma` (cis-SNP weights, grid-averaged, in the
#'   column order of `Z_ref`), `pip_snp` (cis-SNP inclusion probabilities),
#'   `X_hat` (GWAS GReX at the averaged weights) and `sigma2` (expression
#'   residual variances).
#'   `pip_starts` holds the gene PIPs of each start (grid-averaged within the
#'   start) and `starts` each start's log evidence (log of the sum over its grid
#'   points of exp(ELBO) times the grid prior).
#'   `m` is the number of factors, `m_selection` the table of values tried
#'   when it was chosen (`stopped_early` marks a step rejected early) and `q_m` the variational posterior over the number of
#'   effective factors tried, named by \eqn{m} (both `NULL` if `m` was given).
#'   `grid` is a data frame with one row per fit (one per start for
#'   `"mean_field"`, with `pi1`, `pi2` set to `NA`; the 9 nodes per start for
#'   `"adaptive"`; the grid points for `"grid"`): ELBO, log weight, weight,
#'   number of sweeps and convergence flag. `q_pi` holds the Beta parameters
#'   (`a1`, `b1`, `a2`, `b2`) of the mean-field \eqn{q(\pi_1)}, \eqn{q(\pi_2)} of each
#'   start (`"mean_field"` and `"adaptive"`), and `pi_method` the method. `elbo_decreases` counts sweeps in
#'   which the objective went down by more than round-off (it should be 0).
#'   `draws` holds the pseudo-draws (see Details).
#' @references Durante D, Rigon T (2019). Conditionally conjugate mean-field
#'   variational Bayes for logistic models. Statistical Science 34(3), 472-485.
#'
#'   Carbonetto P, Stephens M (2012). Scalable variational inference
#'   for Bayesian variable selection in regression, and its accuracy in genetic
#'   association studies. Bayesian Analysis 7(1), 73-108.
#' @seealso [fmgpt()]
#' @examples
#' set.seed(1)
#' sim <- simulate_fmgpt(n1 = 100, n2 = 300, n_regions = 1, genes_per_region = 4,
#'                       snps_per_gene = 5, q = 6, m = 1)
#' fit <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m = 1)
#' fit$pip
#' \donttest{
#' # number of factors chosen from the data
#' fit2 <- fmgptvb(sim$Y, sim$response_types, X_hat = sim$grex_gwas)
#' fit2$m_selection
#' # posterior over the number of factors tried (also printed with the fit)
#' fit2$q_m
#' }
#' @export
fmgptvb <- function(Y, response_types, X_hat = NULL,
                    Z_ref = NULL, X_ref = NULL, Z_gwas = NULL, snp_gene = NULL,
                    covariates = NULL, covariate_level = c("factor", "trait"),
                    m = NULL, m_select = c("forward", "overfit"), m_max = NULL, epsilon = 0.1, min_loadings = 2L,
                    early_reject = TRUE,
                    priors = fmgpt_priors(), pi_method = c("mean_field", "adaptive", "grid"),
                    pi1_grid = NULL, pi2_grid = NULL, two_pass = TRUE,
                    pass1 = c("center", "subgrid", "full"), n_starts = 1L,
                    tol = 1e-4, tol_elbo = 1e-7, max_iter = 2000L, n_draws = 1000L,
                    keep_fits = FALSE, cores = 1L, verbose = FALSE) {
  call <- match.call()
  if (!inherits(priors, "fmgpt_priors")) stop("`priors` must come from fmgpt_priors().", call. = FALSE)
  covariate_level <- match.arg(covariate_level)
  pass1 <- match.arg(pass1)
  dat <- prepare_data(Y, response_types, X_hat, Z_ref, X_ref, Z_gwas, snp_gene,
                      covariates, covariate_level, FALSE)
  q <- dat$q
  choose_m <- is.null(m)
  m_select <- match.arg(m_select)
  if (choose_m) {
    m_max <- check_count(m_max %||% min(q, 10L), "m_max")
    if (m_max > q) stop("`m_max` must be at most the number of phenotypes.", call. = FALSE)
    if (!is.numeric(epsilon) || length(epsilon) != 1L || !(epsilon > 0 && epsilon < 1)) {
      stop("`epsilon` must be a single number in (0, 1).", call. = FALSE)
    }
    min_loadings <- check_count(min_loadings, "min_loadings")
  } else {
    m <- check_count(m, "m")
    if (m > q) stop("`m` must be at most the number of phenotypes.", call. = FALSE)
  }
  pi_method <- match.arg(pi_method)
  if (pi_method != "grid" && (!is.null(pi1_grid) || !is.null(pi2_grid))) {
    stop("`pi1_grid` and `pi2_grid` apply to pi_method = \"grid\" only.", call. = FALSE)
  }
  pi1_grid <- vb_check_grid(pi1_grid %||% stats::plogis(seq(-4, 3, length.out = 5)), "pi1_grid")
  pi2_grid <- vb_check_grid(pi2_grid %||% stats::plogis(seq(-2, 3, length.out = 3)), "pi2_grid")
  n_starts <- check_count(n_starts, "n_starts")
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) || n_draws < 0 ||
      n_draws != round(n_draws)) {
    stop("`n_draws` must be a non-negative integer.", call. = FALSE)
  }
  if (!is.logical(early_reject) || length(early_reject) != 1L || is.na(early_reject)) {
    stop("`early_reject` must be TRUE or FALSE.", call. = FALSE)
  }
  ctrl <- list(tol = tol, tol_elbo = tol_elbo, max_iter = check_count(max_iter, "max_iter"),
               early_reject = early_reject)
  cores <- check_count(cores, "cores")

  t0 <- proc.time()[["elapsed"]]
  vd <- vb_data(dat, priors)
  grid <- expand.grid(pi1 = pi1_grid, pi2 = pi2_grid)
  G <- nrow(grid)
  idx1 <- switch(pass1, full = seq_len(G), subgrid = vb_subgrid(grid, pi1_grid, pi2_grid),
                 center = vb_center_point(grid, pi1_grid, pi2_grid))
  # the choice of m runs on the first-pass grid points (grid) or on mean-field fits
  sub <- if (pi_method == "grid") grid[idx1, , drop = FALSE] else data.frame(pi1 = NA_real_, pi2 = NA_real_)
  m_selection <- NULL
  decreases0 <- 0L
  if (choose_m) {
    select_fun <- if (m_select == "forward") vb_select_forward else vb_select_overfit
    sel <- select_fun(vd, dat, priors, ctrl, sub, m_max, epsilon, min_loadings, cores, verbose)
    m <- sel$m
    m_selection <- sel$tried
    decreases0 <- sel$decreases
  }
  vd$pairs <- vb_pairs(m)
  run_points <- function(from, pts, what, label = "") {
    vb_lapply(seq_len(nrow(pts)), cores, function(i) {
      f <- vb_fit_one(vb_set_pi(from, pts$pi1[i], pts$pi2[i]), vd, priors, ctrl)
      if (verbose) message(sprintf("%s%s %d/%d: ELBO %.3f (%d sweeps)", label, what, i,
                                   nrow(pts), f$elbo, f$iter))
      f
    })
  }
  mf_fits <- list()
  # the fits of one start and their table (pi1, pi2 and the log weight
  # correction lcorr of the adaptive rule); `warm` is a fit that already serves
  # as the final start (the fit reached while choosing m)
  fit_start <- function(start, warm, label) {
    if (pi_method == "grid") {
      fits <- if (warm && two_pass) {
        run_points(start, grid, "pass 2, grid point", label)
      } else if (two_pass && G > 1L) {
        fits1 <- run_points(start, grid[idx1, , drop = FALSE], "pass 1, grid point", label)
        run_points(fits1[[which.max(vapply(fits1, `[[`, 0, "elbo"))]], grid, "pass 2, grid point", label)
      } else {
        run_points(start, grid, "grid point", label)
      }
      return(list(fits = fits, tab = cbind(grid, lcorr = 0)))
    }
    mf <- run_points(start, data.frame(pi1 = NA_real_, pi2 = NA_real_), "mean-field fit", label)
    if (pi_method == "mean_field") {
      return(list(fits = mf, tab = data.frame(pi1 = NA_real_, pi2 = NA_real_, lcorr = 0)))
    }
    nodes <- vb_adaptive_nodes(mf[[1]]$q_pi)
    list(fits = run_points(mf[[1]], nodes, "adaptive node", label), tab = nodes, mf = mf[[1]])
  }
  spectral <- vb_init(vd, dat, priors, m)
  per_start <- vector("list", n_starts)
  for (s in seq_len(n_starts)) {
    label <- if (n_starts > 1L) sprintf("start %d, ", s) else ""
    per_start[[s]] <- if (s == 1L) {
      if (choose_m && (two_pass || pi_method != "grid")) fit_start(sel$best, TRUE, label) else
        fit_start(spectral, FALSE, label)
    } else {
      fit_start(vb_rotate_start(spectral, vd, vb_random_rotation(m)), FALSE, label)
    }
  }
  grid <- do.call(rbind, lapply(seq_len(n_starts), function(s) cbind(start = s, per_start[[s]]$tab)))
  fits <- unlist(lapply(per_start, `[[`, "fits"), recursive = FALSE)
  mf_fits <- lapply(per_start, `[[`, "mf")
  grid$elbo <- vapply(fits, `[[`, 0, "elbo")
  grid$logw <- grid$elbo + vb_log_grid_prior(grid$pi1, priors$pi1_beta) +
    vb_log_grid_prior(grid$pi2, priors$pi2_beta) + grid$lcorr
  grid$lcorr <- NULL
  grid$w <- exp(grid$logw - max(grid$logw))
  grid$w <- grid$w / sum(grid$w)
  grid$iter <- vapply(fits, `[[`, 0L, "iter")
  grid$converged <- vapply(fits, `[[`, TRUE, "converged")
  if (pi_method == "adaptive") {
    grid$iter_mean_field <- rep(vapply(mf_fits, `[[`, 0L, "iter"), each = 9L)
    decreases0 <- decreases0 + sum(vapply(mf_fits, `[[`, 0L, "elbo_decreases"))
  }
  if (n_starts == 1L) grid$start <- NULL

  fit <- vb_finish(fits, grid, dat, vd, call,
                   settings = list(m = m, m_select = if (choose_m) m_select,
                                   m_max = if (choose_m) m_max,
                                   epsilon = if (choose_m) epsilon,
                                   min_loadings = if (choose_m) min_loadings,
                                   early_reject = if (choose_m && m_select == "forward") early_reject,
                                   priors = priors,
                                   pi_method = pi_method,
                                   two_pass = if (pi_method == "grid") two_pass,
                                   pass1 = if (pi_method == "grid") pass1, n_starts = n_starts,
                                   tol = tol,
                                   covariate_level = if (dat$has_cov) covariate_level,
                                   tol_elbo = tol_elbo, max_iter = ctrl$max_iter,
                                   n_draws = n_draws,
                                   runtime = proc.time()[["elapsed"]] - t0))
  fit$m <- m
  fit$m_selection <- m_selection
  fit$q_m <- if (!is.null(m_selection)) vb_q_m(m_selection)
  fit$pi_method <- pi_method
  qf <- if (pi_method == "mean_field") fits else mf_fits
  if (pi_method != "grid") {
    fit$q_pi <- t(vapply(qf, function(f) f$q_pi, numeric(4)))
    dimnames(fit$q_pi) <- list(paste0("start", seq_len(n_starts)), c("a1", "b1", "a2", "b2"))
  }
  st <- if (is.null(grid$start)) rep(1L, nrow(grid)) else grid$start
  fit$starts <- data.frame(start = seq_len(n_starts),
                           log_evidence = vapply(seq_len(n_starts), function(s) {
                             lw <- grid$logw[st == s]
                             max(lw) + log(sum(exp(lw - max(lw))))
                           }, 0))
  fit$pip_starts <- sapply(seq_len(n_starts), function(s) {
    k <- which(st == s)
    w <- grid$w[k] / sum(grid$w[k])
    pmin(Reduce(`+`, Map(function(f, wi) wi * vb_gene_pip(f$gene), fits[k], w)), 1)
  })
  fit$pip_starts <- matrix(fit$pip_starts, ncol = n_starts,
                           dimnames = list(names(fit$pip), paste0("start", seq_len(n_starts))))
  fit$elbo_decreases <- fit$elbo_decreases + decreases0
  if (n_draws > 0) {
    fit$draws <- vb_draws(fits, grid$w, vd, dat, n_draws)
    fit$scaling <- data_scaling(dat)
    class(fit) <- c("fmgptvb", "fmgpt")
  }
  if (isTRUE(keep_fits)) fit$fits <- fits
  if (!all(grid$converged)) {
    warning(sum(!grid$converged), " grid point(s) did not converge in ", ctrl$max_iter,
            " sweeps (total weight ", signif(sum(grid$w[!grid$converged]), 2), ").",
            call. = FALSE)
  }
  fit
}

# lapply over grid points on `cores` forked processes where possible. The fits
# use no random numbers, so results do not depend on `cores`.
vb_lapply <- function(X, cores, fun) {
  cores <- min(cores, length(X))
  if (cores > 1L && .Platform$OS.type == "windows") cores <- 1L
  if (cores == 1L) return(lapply(X, fun))
  res <- parallel::mclapply(X, fun, mc.cores = cores, mc.preschedule = TRUE)
  bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), TRUE)
  if (any(bad)) {
    r <- res[[which(bad)[1]]]
    stop("Fitting grid point ", which(bad)[1], " failed: ",
         if (inherits(r, "try-error")) conditionMessage(attr(r, "condition")) else "worker process failed",
         call. = FALSE)
  }
  res
}

# Rows of `grid` at the lowest, middle and highest value of each axis.
vb_center_point <- function(grid, g1, g2) {
  mid <- function(g) g[(length(g) + 1L) %/% 2L]
  which(grid$pi1 == mid(g1) & grid$pi2 == mid(g2))
}
vb_subgrid <- function(grid, g1, g2) {
  pick <- function(g) unique(g[c(1L, (length(g) + 1L) %/% 2L, length(g))])
  which(grid$pi1 %in% pick(g1) & grid$pi2 %in% pick(g2))
}

vb_check_grid <- function(x, what) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x <= 0 | x > 1)) {
    stop("`", what, "` must be numbers in (0, 1].", call. = FALSE)
  }
  sort(unique(x))
}

# Log prior weight of a grid point that is evenly spaced on the logit scale:
# Beta density times the Jacobian pi (1 - pi). A grid value of 1 (fixed
# inclusion) gets weight 0 on the log scale.
vb_log_grid_prior <- function(pi, ab) {
  out <- ifelse(pi >= 1, 0, stats::dbeta(pi, ab[1], ab[2], log = TRUE) + log(pi) + log1p(-pi))
  out[is.na(pi)] <- 0   # mean-field fits: the prior of pi is in the ELBO
  out
}

# Data the CAVI updates use. Dfix holds the columns of the trait-level design
# that do not depend on F: the intercept and, at trait level, the covariates.
vb_data <- function(dat, pr) {
  strip <- function(M) {
    attributes(M) <- list(dim = dim(M))
    M
  }
  Y <- strip(dat$Y)
  q <- dat$q
  vd <- list(Y = Y, n = dat$n2, q = q, p = dat$p,
             idx_cont = dat$idx_cont, idx_bin = dat$idx_bin, idx_count = dat$idx_count,
             idx_disc = dat$idx_disc, xi_base = dat$xi_base, d_f = 0L, dt = 0L)
  vd$xi_base[, dat$idx_count] <- 0   # vb_xi() adds y + r for counts
  vd$xi_base[, dat$idx_bin] <- 1
  vd$Dfix <- matrix(1, dat$n2, 1)
  if (dat$has_cov) {
    C <- strip(dat$C)
    if (dat$cov_level == "factor") {
      vd$C <- C
      vd$CtC <- crossprod(C)
      vd$d_f <- ncol(C)
    } else {
      vd$Dfix <- cbind(1, C)
      vd$dt <- ncol(C)
    }
  }
  vd$ne <- ncol(vd$Dfix)
  # sum_i lgamma(y_ik + r) - lgamma(r) of each count trait (see VbCountSum in
  # src/vb_kernels.cpp): table N_t = #{i: y_ik > t}, t = 0, ..., max(y) - 1, when
  # max(y) is small, else the distinct positive values u with counts c
  vd$count_tab <- lapply(stats::setNames(dat$idx_count, dat$idx_count), function(k) {
    y <- Y[, k]
    tu <- table(y[y > 0])
    u <- as.numeric(names(tu))
    out <- list(u = u, c = as.numeric(tu), lfact = sum(lgamma(y + 1)),
                use_table = max(y) <= 5 * length(u))
    if (out$use_table) {
      out$t <- seq_len(max(y)) - 1
      out$N <- vapply(out$t, function(tt) sum(y > tt), 0)
    }
    out
  })
  vd$nu <- rep(pr$nu, q)
  if (!is.null(pr$nu_discrete)) vd$nu[dat$idx_disc] <- pr$nu_discrete
  if (dat$mode == "joint") {
    vd <- vb_grex_data(vd, dat)
    vd$grex0 <- vb_grex_init(vd, pr)
  } else {
    vd$X <- strip(dat$X_hat)
    vd$XtX <- dat$XtX
  }
  vd
}

# Spectral start, as in the Gibbs sampler's init_state(): intercepts from the
# trait means (log odds for binary traits; for counts, r from the method of
# moments and mu = log(mean / r)), F and Lambda from the leading singular
# vectors of the standardized phenotypes (log1p for counts). Gene effects
# start at zero; the Polya-Gamma tilts at 0. No random numbers.
vb_init <- function(vd, dat, pr, m) {
  n <- vd$n
  q <- vd$q
  p <- vd$p
  Y <- vd$Y
  mu <- numeric(q)
  r <- rep(NA_real_, q)
  for (k in vd$idx_bin) mu[k] <- stats::qlogis(min(max(mean(Y[, k]), 0.01), 0.99))
  for (k in vd$idx_count) {
    mk <- mean(Y[, k])
    vk <- stats::var(Y[, k])
    r[k] <- if (vk > mk) min(max(mk^2 / (vk - mk), 1), 100) else 50
    mu[k] <- log(max(mk, 0.01) / r[k])
  }
  Ys <- Y
  for (k in vd$idx_count) Ys[, k] <- log1p(Y[, k])
  Ys <- scale(Ys)
  sv <- svd(Ys, nu = m, nv = m)
  EF <- sqrt(n) * sv$u[, seq_len(m), drop = FALSE]
  Lam <- sv$v[, seq_len(m), drop = FALSE] %*% diag(sv$d[seq_len(m)] / sqrt(n), m)
  K <- vd$ne + m
  th_V <- array(0, c(K, K, q))
  for (k in seq_len(q)) th_V[, , k] <- diag(0.01, K)
  s2 <- pr$s2_rate / pr$s2_shape * 2
  pairs <- vb_pairs(m)
  VFpack <- matrix(rep(ifelse(pairs[, 1] == pairs[, 2], 0.01, 0), each = n), n)
  vs <- list(m = m, EF = EF, VFpack = VFpack, logdetVF = n * m * log(0.01),
             th_m = cbind(mu, matrix(0, q, vd$dt), Lam, deparse.level = 0), th_V = th_V,
             psi_a = rep(pr$a_sigma + n / 2, q), psi_b = rep((pr$a_sigma + n / 2) * 0.5, q),
             pgc = matrix(0, n, q), r = r,
             phi_a = (vd$nu + 1) / 2, phi_b = matrix((vd$nu + 1) / 2, q, m),
             vt_a = rep(1, m), vt_b = rep(1, m), a1 = 2, a2 = 3,
             gene = list(omega = rep(0.5, p), u = matrix(0.5, p, m), mb = matrix(0, p, m),
                         vb = matrix(s2, p, m), s2 = s2),
             update_s2 = TRUE, pi1 = NA_real_, pi2 = NA_real_)
  if (vd$d_f > 0) {
    vs$al_m <- matrix(0, vd$d_f, m)
    vs$al_V <- diag(pr$alpha_var, vd$d_f)
  }
  if (isTRUE(vd$joint)) {
    vs$grex <- vd$grex0
    vs <- vb_grex_refresh(vs, vd)
  }
  vs
}

# Random rotation (Haar on the orthogonal group) and a start whose factors and
# loadings are rotated by it: F Q and Lambda Q give the same E[theta].
vb_random_rotation <- function(m) {
  qrz <- qr(matrix(stats::rnorm(m * m), m))
  qr.Q(qrz) %*% diag(sign(diag(qr.R(qrz))), m)
}
vb_rotate_start <- function(vs, vd, Q) {
  lam <- vb_lam_idx(vs, vd)
  vs$EF <- vs$EF %*% Q
  vs$th_m[, lam] <- vs$th_m[, lam, drop = FALSE] %*% Q
  vs
}

# Fix (pi1, pi2) at a grid point, or with pi1 = pi2 = NA switch to mean-field
# q(pi1), q(pi2) (kept if the state already has them; else started at
# Beta(2, 2), updated in the first sweep).
vb_set_pi <- function(vs, pi1, pi2) {
  vs$pi1 <- pi1
  vs$pi2 <- pi2
  if (is.na(pi1)) {
    vs$q_pi <- vs$q_pi %||% c(2, 2, 2, 2)
  } else {
    vs$q_pi <- NULL
  }
  vs$elbo <- vs$elbo_trace <- vs$iter <- vs$converged <- NULL
  vs
}

# Normal approximation of q(logit pi) under Beta(a, b): mean digamma(a) -
# digamma(b), variance trigamma(a) + trigamma(b).
vb_logit_normal <- function(a, b) {
  a <- unname(a)
  b <- unname(b)
  c(mean = digamma(a) - digamma(b), sd = sqrt(trigamma(a) + trigamma(b)))
}

# pi_method = "adaptive": 3 x 3 product Gauss-Hermite rule on the normal
# approximation of q(logit pi1) q(logit pi2) of a mean-field fit. Returns the
# nodes (pi1, pi2) and the log weight correction log(rule weight) - log(normal
# density) that turns ELBO + log prior into a quadrature weight.
vb_adaptive_nodes <- function(q_pi) {
  z <- c(-sqrt(3), 0, sqrt(3))
  wz <- c(1, 4, 1) / 6
  n1 <- vb_logit_normal(q_pi[1], q_pi[2])
  n2 <- vb_logit_normal(q_pi[3], q_pi[4])
  l1 <- n1[["mean"]] + n1[["sd"]] * z
  l2 <- n2[["mean"]] + n2[["sd"]] * z
  g <- expand.grid(i = 1:3, k = 1:3)
  data.frame(pi1 = stats::plogis(l1[g$i]), pi2 = stats::plogis(l2[g$k]),
             lcorr = log(wz[g$i] * wz[g$k]) -
               stats::dnorm(l1[g$i], n1[["mean"]], n1[["sd"]], log = TRUE) -
               stats::dnorm(l2[g$k], n2[["mean"]], n2[["sd"]], log = TRUE))
}

# CAVI to convergence at one grid point. Counts sweeps where the objective
# decreased by more than round-off (each update maximizes the objective in its
# block, so this should never happen). The factor pairs follow the state's m,
# which changes while m is chosen. A finite `reject_below` turns on forecast
# rejection (see below); `stopped_early` then marks a stopped fit.
vb_fit_one <- function(vs, vd, pr, ctrl, reject_below = -Inf) {
  vd$pairs <- vb_pairs(vs$m)
  trace <- rep(NA_real_, ctrl$max_iter)
  prev <- -Inf
  prev_it <- 0L
  decreases <- 0L
  converged <- FALSE
  stopped <- FALSE
  forecast <- is.finite(reject_below)
  for (it in seq_len(ctrl$max_iter)) {
    old <- vb_invariants(vs, vd)
    vs <- vb_sweep(vs, vd, pr)
    change <- max(abs(vb_invariants(vs, vd) - old))
    # The ELBO costs about half a sweep, so it is computed only once the cheap
    # criterion holds, every 10th sweep (to count decreases) and at the last
    # sweep; with forecast rejection also in each of the first 50 sweeps.
    # Convergence needs the ELBO of two consecutive sweeps.
    if (change >= ctrl$tol && it %% 10L != 0L && it < ctrl$max_iter &&
        !(forecast && it <= 50L)) next
    e <- as.numeric(vb_elbo(vs, vd, pr))
    trace[it] <- e
    if (e < prev - 1e-8 * max(1, abs(prev))) decreases <- decreases + 1L
    if (prev_it == it - 1L && it > 1L && abs(e - prev) <= ctrl$tol_elbo * abs(e) && change < ctrl$tol) {
      converged <- TRUE
      prev <- e
      break
    }
    # Forecast rejection (choice of m): the gains per sweep g_t shrink roughly
    # geometrically, so the ELBO can still rise by about g_t r / (1 - r), with
    # r = (g_t / g_(t-10))^(1/10). A candidate whose forecast stays below
    # `reject_below` cannot be chosen and is stopped.
    if (forecast && it >= 20L && !anyNA(trace[c(it - 11L, it - 10L, it - 1L)])) {
      g1 <- e - trace[it - 1L]
      g0 <- trace[it - 10L] - trace[it - 11L]
      rest <- if (g1 <= 0) 0 else if (g0 > 0 && g1 < g0) {
        r <- (g1 / g0)^0.1
        g1 * r / (1 - r)
      } else NA
      if (!is.na(rest) && e + rest < reject_below) {
        stopped <- TRUE
        prev <- e
        break
      }
    }
    prev <- e
    prev_it <- it
  }
  vs$elbo <- prev
  done <- which(!is.na(trace[seq_len(it)]))
  vs$elbo_trace <- structure(trace[done], sweep = done)
  vs$iter <- it
  vs$converged <- converged
  vs$stopped_early <- stopped
  vs$elbo_decreases <- decreases
  vs
}

# Quantities that do not depend on the rotation of the factors: gene PIPs and
# E[B Lambda']. The factor model is nearly invariant to rotations of F (its
# prior is isotropic; only the MGP prior on Lambda prefers one rotation), and
# mean-field CAVI drifts very slowly along that direction while these
# quantities and the ELBO stay put. Convergence is judged on them.
vb_invariants <- function(vs, vd) {
  c(vb_gene_pip(vs$gene), vb_EB(vs$gene) %*% t(vb_Lambda(vs, vd)),
    if (isTRUE(vd$joint)) c(vs$grex$nu, vb_grex_Eg(vs$grex)))
}

# Collect the grid fits into an fmgptvb object.
vb_finish <- function(fits, grid, dat, vd, call, settings) {
  gnames <- dat$gene_names %||% paste0("gene", seq_len(dat$p))
  pnames <- dat$phen_names %||% paste0("y", seq_len(dat$q))
  w <- grid$w
  avg <- function(f) Reduce(`+`, Map(function(x, wi) wi * f(x), fits, w))
  unit <- function(x) pmin(pmax(x, 0), 1)   # grid averages can leave [0, 1] by round-off
  pip <- unit(avg(function(x) vb_gene_pip(x$gene)))
  pip_factor <- unit(avg(function(x) vb_alpha(x$gene)))
  BLambda <- avg(function(x) vb_EB(x$gene) %*% t(vb_Lambda(x, vd)))
  best <- fits[[which.max(w)]]
  names(pip) <- gnames
  dimnames(pip_factor) <- list(gnames, NULL)
  dimnames(BLambda) <- list(gnames, pnames)
  B <- vb_EB(best$gene)
  Lambda <- vb_Lambda(best, vd)
  dimnames(B) <- list(gnames, NULL)
  dimnames(Lambda) <- list(pnames, NULL)
  gr <- if (isTRUE(vd$joint)) vb_grex_out(fits, w, best, vd, gnames)
  out <- structure(list(
    pip = pip, pip_factor = pip_factor, BLambda = BLambda,
    B = B, Lambda = Lambda, F_mat = best$EF,
    mu = stats::setNames(best$th_m[, 1], pnames),
    tau2 = stats::setNames(ifelse(dat$response_types == "continuous",
                                  best$psi_b / (best$psi_a - 1), NA_real_), pnames),
    r = stats::setNames(best$r, pnames),
    alpha = vb_alpha_out(best, vd, dat, pnames),
    s2 = best$gene$s2, a1 = best$a1, a2 = best$a2,
    grid = grid, elbo_decreases = sum(vapply(fits, `[[`, 0L, "elbo_decreases")),
    call = call, settings = settings, response_types = dat$response_types,
    mode = dat$mode, y_center = dat$y_center, y_scale = dat$y_scale,
    gene_names = gnames, phenotype_names = pnames,
    grex_cor = grex_correlation(if (is.null(gr)) dat$X_hat else gr$X_hat, gnames)
  ), class = "fmgptvb")
  out$covariate_level <- if (dat$has_cov) dat$cov_level else NA_character_
  if (dat$has_cov) {
    out$covariate_names <- dat$cov_names %||% paste0("cov", seq_len(dat$d))
  }
  if (!is.null(gr)) {
    out$gamma <- gr$gamma
    out$pip_snp <- gr$pip_snp
    out$X_hat <- gr$X_hat
    out$sigma2 <- gr$sigma2
    out$snp_order <- gr$snp_order
    out$snp_gene_sorted <- gr$snp_gene_sorted
  }
  out
}

# Covariate effects of the best grid point, or NULL without covariates.
vb_alpha_out <- function(vs, vd, dat, pnames) {
  if (!dat$has_cov) return(NULL)
  cnames <- dat$cov_names %||% paste0("cov", seq_len(dat$d))
  if (vd$d_f > 0) return(matrix(vs$al_m, vd$d_f, vs$m, dimnames = list(cnames, NULL)))
  matrix(vs$th_m[, 1 + seq_len(vd$dt)], vd$q, vd$dt, dimnames = list(pnames, cnames))
}

#' @export
print.fmgptvb <- function(x, digits = 3, ...) {
  cat("FM-GPT variational fit (fmgptvb, experimental)\n")
  method <- x$pi_method %||% "grid"
  cat(sprintf("  %d phenotypes, %d genes, %d factors%s, pi1 and pi2 by %s (%.1f s)\n",
              length(x$phenotype_names), length(x$gene_names), x$settings$m,
              if (is.null(x$m_selection)) "" else " (chosen)",
              switch(method, mean_field = "mean-field q(pi)",
                     adaptive = sprintf("adaptive grid (%d points)", nrow(x$grid)),
                     grid = sprintf("grid (%d points)", nrow(x$grid))),
              x$settings$runtime))
  if (method == "grid") {
    top <- x$grid[which.max(x$grid$w), ]
    cat(sprintf("  largest grid weight %.2f at pi1 = %.3f, pi2 = %.3f\n", top$w, top$pi1, top$pi2))
  } else {
    b <- x$q_pi[which.max(x$starts$log_evidence), ]
    ci <- function(a, bb) sprintf("%.3f (95%% interval %.3f-%.3f)", a / (a + bb),
                                  stats::qbeta(0.025, a, bb), stats::qbeta(0.975, a, bb))
    cat("  q(pi1): mean", ci(b[["a1"]], b[["b1"]]), "\n  q(pi2): mean", ci(b[["a2"]], b[["b2"]]), "\n")
  }
  if (!is.null(x$q_m)) {
    qs <- ifelse(x$q_m < 0.001, "<0.001", sprintf("%.3f", x$q_m))
    cat("  q(m):", paste0("m = ", names(x$q_m), ": ", qs, collapse = ", "), "\n")
  }
  if (x$elbo_decreases > 0) cat("  WARNING: the ELBO decreased in", x$elbo_decreases, "sweeps\n")
  if (identical(x$mode, "joint")) {
    cat("  Note: SNP PIPs (pip_snp) of the variational fit are overconfident under LD;\n",
        "       use fmgpt() for SNP-level claims.\n", sep = "")
  }
  if (ncol(x$pip_starts %||% matrix(0, 0, 1)) > 1L) {
    cat(sprintf("  %d starts; largest spread of a gene PIP across starts: %.2f\n", ncol(x$pip_starts),
                max(apply(x$pip_starts, 1, function(v) diff(range(v))))))
  }
  cat("Gene PIPs:\n")
  print(round(x$pip, digits))
  invisible(x)
}
