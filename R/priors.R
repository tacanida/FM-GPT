#' Hyperparameters for the FM-GPT model
#'
#' Collects every fixed hyperparameter of the FM-GPT hierarchy. Symbols follow
#' Canida et al. (2026); see `vignette("fmgpt")`.
#'
#' @param nu Degrees of freedom \eqn{\nu} of the local loading shrinkage
#'   \eqn{\phi_{kl} \sim Ga(\nu/2, \nu/2)} (Bhattacharya and Dunson use 3).
#' @param nu_discrete Optional degrees of freedom of the local shrinkage for
#'   the rows of \eqn{\Lambda} that belong to binary and count phenotypes
#'   (`NULL`, the default, uses `nu`). A larger value gives lighter-tailed,
#'   less \eqn{t}-like loadings for those traits. That makes very large
#'   logit-scale loadings, which one Bernoulli observation per person hardly
#'   constrains, less likely a priori. In `example/epsilon_sensitivity.R` the
#'   zero-initialized adaptive step of [fmgpt()] removed that instability on
#'   its own, so the default leaves the prior unchanged.
#' @param a1_prior,a2_prior Shape and rate of the \eqn{Ga} hyperpriors on the
#'   multiplicative gamma process shapes \eqn{a_1, a_2}, which are further
#'   restricted to \eqn{a_1, a_2 > 1}.
#' @param a_sigma,b_sigma Shape and rate of the gamma prior on the residual
#'   precision \eqn{\tau_k^{-2}} of continuous phenotypes (and on \eqn{1/}`u_var`
#'   when `count_overdispersion = TRUE`).
#' @param mu_var Prior variance of the phenotype intercepts \eqn{\mu_k}.
#' @param alpha_var Prior variance of covariate effects \eqn{\alpha} (covariates
#'   are standardized internally and are never subject to selection).
#' @param s2_shape,s2_rate Inverse-gamma prior on the gene-effect scale \eqn{s^2}
#'   in \eqn{b_{j} \sim N(0, s^2 I_m)}.
#' @param pi1_beta,pi2_beta Beta(shape1, shape2) priors on the gene-level and
#'   gene-by-factor inclusion probabilities \eqn{\pi^{(\beta)}_1, \pi^{(\beta)}_2}.
#' @param r_shape,r_rate Gamma prior \eqn{Ga(c_1, c_2)} on the negative binomial
#'   dispersion \eqn{r_k} of count phenotypes.
#' @param upsilon2_shape,upsilon2_rate Inverse-gamma prior on the slab scale
#'   \eqn{\upsilon_j^2} of the cis-SNP weights (joint mode only). A proper prior
#'   is required because a gene can have no active cis-SNPs.
#' @param sigma2_shape,sigma2_rate Inverse-gamma prior on the expression residual
#'   variance \eqn{\sigma_j^2} in Equation (1) (joint mode); the default `0, 0`
#'   is the Jeffreys prior \eqn{1/\sigma_j^2}.
#' @param pi_gamma Beta(shape1, shape2) prior on \eqn{\pi^{(\gamma)}_j} (joint mode).
#' @param rho_beta Beta(shape1, shape2) prior on the per-factor inclusion
#'   probability \eqn{\rho_l} of the loadings under
#'   `loading_prior = "spike_slab"` in [fmgpt()]: \eqn{\rho_l} is the prior
#'   share of traits that factor \eqn{l} loads on. Unused under the default
#'   MGP prior. With `rho_prior = "hierarchical"` it is not used: the
#'   \eqn{\rho_l} then share a Beta prior with mean \eqn{\mu} (see `rho_kappa`).
#' @param rho_kappa,rho_mu_beta Hierarchical inclusion probabilities
#'   (`rho_prior = "hierarchical"` in [fmgpt()]):
#'   \eqn{\rho_l \mid \mu \sim Beta(\kappa\mu, \kappa(1-\mu))},
#'   \eqn{\mu \sim Beta}(`rho_mu_beta`). \eqn{\mu} is the typical share of
#'   traits a factor loads on, learned from all factors; the fixed
#'   concentration \eqn{\kappa} (`rho_kappa`) sets how strongly each
#'   \eqn{\rho_l} is pulled towards it, read as \eqn{\kappa} pseudo-traits
#'   included at rate \eqn{\mu}. `rho_kappa = NULL` (default) uses the number of
#'   phenotypes \eqn{q}, so a factor's own indicators and the pooled mean get
#'   equal weight.
#' @param cusp_alpha,cusp_theta,cusp_theta_inf Column-level inclusion
#'   (`column_prior = "cusp"` in [fmgpt()]; cumulative shrinkage process of
#'   Legramanti, Durante and Dunson, 2020). Column \eqn{l} is active when its
#'   indicator \eqn{c_l > l}, with \eqn{P(c_l = h) = \omega_h} from stick-breaking
#'   weights \eqn{v_h \sim Beta(1, \alpha)} (`cusp_alpha`, about the prior expected
#'   number of active columns). An active column's loading scale is
#'   \eqn{\theta_l \sim IG}(`cusp_theta`); an inactive column's is the small
#'   fixed `cusp_theta_inf`. The defaults are those of Legramanti et al.
#' @param adapt_alpha0,adapt_alpha1 Adaptation probability
#'   \eqn{p(t) = \exp(\alpha_0 + \alpha_1 t)} for the number of factors.
#' @param adapt_start First iteration at which the number of factors may adapt.
#'
#' @return A named list of class `fmgpt_priors`.
#' @examples
#' fmgpt_priors(s2_rate = 0.05)
#' @export
fmgpt_priors <- function(nu = 3, nu_discrete = NULL,
                         a1_prior = c(2, 1), a2_prior = c(2, 1),
                         a_sigma = 1, b_sigma = 0.3,
                         mu_var = 100, alpha_var = 10,
                         s2_shape = 2, s2_rate = 0.1,
                         pi1_beta = c(1, 1), pi2_beta = c(1, 1),
                         r_shape = 10, r_rate = 1,
                         upsilon2_shape = 1, upsilon2_rate = 0.1,
                         sigma2_shape = 0, sigma2_rate = 0,
                         pi_gamma = c(1, 1), rho_beta = c(1, 1),
                         rho_kappa = NULL, rho_mu_beta = c(1, 1),
                         cusp_alpha = 5, cusp_theta = c(2, 2), cusp_theta_inf = 0.05,
                         adapt_alpha0 = -1, adapt_alpha1 = -5e-4,
                         adapt_start = 20) {
  out <- as.list(environment())
  if (!is.null(nu_discrete) &&
      (!is.numeric(nu_discrete) || length(nu_discrete) != 1L || !(nu_discrete > 0))) {
    stop("`nu_discrete` must be NULL or a single positive number.", call. = FALSE)
  }
  if (!is.null(rho_kappa) &&
      (!is.numeric(rho_kappa) || length(rho_kappa) != 1L || !(rho_kappa > 0) || !is.finite(rho_kappa))) {
    stop("`rho_kappa` must be NULL or a single positive number.", call. = FALSE)
  }
  pos <- c("nu", "a_sigma", "b_sigma", "mu_var", "alpha_var", "s2_shape",
           "s2_rate", "r_shape", "r_rate", "upsilon2_shape",
           "upsilon2_rate", "cusp_alpha", "cusp_theta_inf")
  for (nm in pos) {
    if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 1L || !(out[[nm]] > 0)) {
      stop("`", nm, "` must be a single positive number.", call. = FALSE)
    }
  }
  for (nm in c("sigma2_shape", "sigma2_rate")) {
    if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 1L || out[[nm]] < 0) {
      stop("`", nm, "` must be a single non-negative number.", call. = FALSE)
    }
  }
  for (nm in c("a1_prior", "a2_prior", "pi1_beta", "pi2_beta", "pi_gamma", "rho_beta",
              "rho_mu_beta", "cusp_theta")) {
    if (!is.numeric(out[[nm]]) || length(out[[nm]]) != 2L || any(out[[nm]] <= 0)) {
      stop("`", nm, "` must be two positive numbers.", call. = FALSE)
    }
  }
  structure(out, class = "fmgpt_priors")
}
