# Gene x trait sign probabilities, lfsr with a minimum effect size, trait
# claims and pleiotropy claims (FMGPT 0.6.0).

# A minimal fit whose B Lambda' draws are exactly `beta` (S x p x q): m = q
# factors with Lambda = I and B = beta, so gene j is "included" in a draw
# whenever its row of beta is nonzero.
fake_fit <- function(beta, latent_sd = NULL, types = NULL) {
  S <- dim(beta)[1]
  p <- dim(beta)[2]
  q <- dim(beta)[3]
  L <- array(0, c(S, q, q))
  for (s in seq_len(S)) L[s, , ] <- diag(q)
  gn <- paste0("g", seq_len(p))
  pn <- paste0("t", seq_len(q))
  dimnames(beta) <- list(NULL, gn, NULL)
  dimnames(L) <- list(NULL, pn, NULL)
  if (is.null(latent_sd)) latent_sd <- matrix(1, S, q)
  colnames(latent_sd) <- pn
  # each factor loads on one trait: count it as active (min_loadings = 1)
  structure(list(draws = list(B = beta, Lambda = L, Lambda_std = L * 0.5, m = rep(q, S),
                              latent_sd = latent_sd),
                 settings = list(min_loadings = 1L), gene_names = gn, phenotype_names = pn,
                 response_types = types %||% rep("continuous", q)),
            class = "fmgpt")
}

test_that("sign probabilities and lfsr match hand computations", {
  S <- 10
  beta <- array(0, c(S, 2, 2))
  beta[, 1, 1] <- c(0.3, 0.2, 0.1, 0.04, 0.06, 0.5, -0.2, 0.3, 0.2, 0.01)
  beta[, 1, 2] <- c(-0.1, -0.2, 0, 0, -0.3, -0.04, 0.2, -0.1, -0.1, -0.2)
  beta[1:5, 2, ] <- 0.1                      # gene 2 excluded in draws 6-10
  fit <- fake_fit(beta)
  e0 <- gene_trait_effects(fit)
  expect_equal(e0$prob_pos[1, 1], 0.9)
  expect_equal(e0$prob_neg[1, 1], 0.1)
  expect_equal(e0$lfsr[1, 1], 0.1)
  expect_equal(e0$prob_pos[1, 2], 0.1)
  expect_equal(e0$prob_neg[1, 2], 0.7)
  expect_equal(e0$lfsr[1, 2], 0.3)          # the two exact zeros count against "-"
  # delta = 0 is the usual lfsr min(P(>= 0), P(<= 0))
  d <- beta[, 1, ]
  expect_equal(unname(e0$lfsr[1, ]), pmin(colMeans(d >= 0), colMeans(d <= 0)))
  e5 <- gene_trait_effects(fit, delta = 0.05)
  expect_equal(e5$prob_pos[1, 1], 0.7)
  expect_equal(e5$prob_neg[1, 1], 0.1)
  expect_equal(e5$lfsr[1, 1], 0.3)
  expect_equal(e5$prob_neg[1, 2], 0.6)
  # exact zeros from an excluded gene: lfsr >= 1 - PIP
  expect_equal(unname(pip(fit))[2], 0.5)
  expect_equal(unname(e0$lfsr[2, ]), c(0.5, 0.5))
  expect_true(all(e5$lfsr >= 1 - pip(fit) - 1e-12))
  # standardized scale divides each draw by that draw's latent SD
  sd <- matrix(c(rep(2, 5), rep(4, 5), rep(1, S)), S)
  fs <- fake_fit(beta, sd)
  es <- gene_trait_effects(fs, delta = 0.05, scale = "standardized")
  expect_equal(es$mean[1, 1], mean(beta[, 1, 1] / sd[, 1]))
  expect_equal(es$prob_pos[1, 1], mean(beta[, 1, 1] / sd[, 1] > 0.05))
  expect_error(gene_trait_effects(fit, delta = -1), "non-negative")
})

test_that("lfsr is invariant to factor sign and order", {
  set.seed(7)
  sim <- simulate_fmgpt(n1 = 60, n2 = 120, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 5, response_types = c("continuous", "continuous", "binary", "binary", "count"),
                        m = 1)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, m_fixed = 2, n_iter = 40, burnin = 10)
  flipped <- fit
  flipped$draws$Lambda[, , 1:2] <- -fit$draws$Lambda[, , 2:1]
  flipped$draws$Lambda_std[, , 1:2] <- -fit$draws$Lambda_std[, , 2:1]
  flipped$draws$B[, , 1:2] <- -fit$draws$B[, , 2:1]
  for (sc in c("latent", "standardized")) {
    e1 <- gene_trait_effects(fit, delta = 0.02, scale = sc)
    e2 <- gene_trait_effects(flipped, delta = 0.02, scale = sc)
    expect_equal(e1, e2)
  }
  expect_equal(trait_claims(fit, family = "all"), trait_claims(flipped, family = "all"))
})

test_that("latent_sd is the latent SD of the stored state and is unit free", {
  set.seed(8)
  sim <- simulate_fmgpt(n1 = 60, n2 = 120, n_regions = 1, genes_per_region = 4, snps_per_gene = 3,
                        q = 4, response_types = c("continuous", "binary", "count", "continuous"),
                        m = 1, n_covariates = 1)
  set.seed(1)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
               covariate_level = "trait", m_fixed = 2, n_iter = 30, burnin = 10, keep_data = TRUE)
  lv <- latent_variance(fit$state, fit$data)
  S <- length(fit$draws$m)
  expect_equal(unname(fit$draws$latent_sd[S, ]), sqrt(lv$theta + lv$resid))
  # rescaling a continuous trait changes nothing on the standardized scale
  Y2 <- sim$Y
  Y2[, 1] <- 1000 * Y2[, 1] + 5
  set.seed(1)
  fit2 <- fmgpt(Y2, sim$response_types, X_hat = sim$grex_gwas, covariates = sim$covariates,
                covariate_level = "trait", m_fixed = 2, n_iter = 30, burnin = 10)
  expect_equal(gene_trait_effects(fit, scale = "standardized"),
               gene_trait_effects(fit2, scale = "standardized"))
  # and multiplying a trait's effects and latent SD by a constant neither
  beta <- array(stats::rnorm(20 * 2 * 3), c(20, 2, 3))
  sd <- matrix(stats::runif(60, 0.5, 2), 20)
  f1 <- fake_fit(beta, sd)
  beta2 <- beta
  beta2[, , 2] <- 7 * beta2[, , 2]
  sd2 <- sd
  sd2[, 2] <- 7 * sd2[, 2]
  f2 <- fake_fit(beta2, sd2)
  expect_equal(gene_trait_effects(f1, delta = 0.3, scale = "standardized"),
               gene_trait_effects(f2, delta = 0.3, scale = "standardized"))
})

test_that("trait_claims selects like bfdr() on 1 - lfsr over the family", {
  set.seed(3)
  S <- 200
  beta <- array(stats::rnorm(S * 4 * 5, mean = rep(c(0.3, 0.05, -0.2, 0, 0.1), each = S * 4), sd = 0.1),
                c(S, 4, 5))
  beta[sample(S, 150), 4, ] <- 0          # gene 4: PIP 0.25
  fit <- fake_fit(beta, types = c("continuous", "binary", "count", "binary", "continuous"))
  for (delta in c(0, 0.05)) {
    tc <- trait_claims(fit, alpha = 0.1, delta = delta, family = "all")
    e <- gene_trait_effects(fit, delta = delta, scale = "standardized")
    expect_equal(nrow(tc), 20)
    expect_equal(tc$lfsr, as.vector(t(e$lfsr)))
    expect_equal(tc$selected, (1 - tc$lfsr) >= bfdr(1 - tc$lfsr, 0.1) & tc$lfsr <= 0.5)
    expect_equal(tc$selected, bfdr_select(1 - tc$lfsr, 0.1) & tc$lfsr <= 0.5)
    expect_equal(attr(tc, "max_lfsr"), 0.5)
    expect_lte(mean(tc$lfsr[tc$selected]), 0.1)
    expect_equal(tc$direction[tc$selected], ifelse(tc$prob_pos >= tc$prob_neg, "+", "-")[tc$selected])
    expect_equal(attr(tc, "delta"), delta)
  }
  # hierarchical family: only genes selected on their PIPs
  tc <- trait_claims(fit, alpha = 0.1)
  expect_setequal(unique(tc$gene), names(pip(fit))[pip(fit) >= bfdr(pip(fit), 0.1)])
  expect_false("g4" %in% tc$gene)
  tg <- trait_claims(fit, genes = c("g2", "g4"))
  expect_setequal(unique(tg$gene), c("g2", "g4"))
  expect_error(trait_claims(fit, genes = "nope"), "Unknown genes")
  # a list of regions pools the family and the selection
  tl <- trait_claims(list(a = fit, b = fit), family = "all")
  expect_equal(nrow(tl), 40)
  expect_equal(unique(tl$region), c("a", "b"))
  expect_equal(tl$selected, bfdr_select(1 - tl$lfsr, 0.1) & tl$lfsr <= 0.5)
  # nothing in the family: an empty table with the usual columns
  fz <- fake_fit(array(0, c(10, 2, 2)))
  te <- trait_claims(fz)
  expect_equal(nrow(te), 0)
  expect_true(all(c("gene", "trait", "lfsr", "selected") %in% names(te)))
})

test_that("pleiotropy() computes joint probabilities from the draws", {
  S <- 8
  beta <- array(0, c(S, 2, 4))
  # gene 1: group a = traits 1-2, group b = traits 3-4
  beta[, 1, 1] <- c(0.2, 0.2, 0.2, 0.2, 0, 0, 0, 0)
  beta[, 1, 2] <- c(0, 0, 0, 0, 0.2, 0, 0, 0)
  beta[, 1, 3] <- c(-0.2, -0.2, 0.2, 0, 0, 0, -0.2, 0)
  beta[, 1, 4] <- c(0, 0, 0, 0, -0.01, 0, 0, 0)
  beta[, 2, 1] <- 0.3
  fit <- fake_fit(beta)
  pl <- pleiotropy(fit, list(a = c("t1", "t2"), b = 3:4), delta = 0.05, genes = c("g1", "g2"))
  expect_equal(pl$p_a, c(5 / 8, 1))
  expect_equal(pl$p_b, c(4 / 8, 0))
  expect_equal(pl$p_all, c(3 / 8, 0))
  expect_equal(pl$p_exactly_one, c(3 / 8, 1))
  ps <- pleiotropy(fit, list(a = 1:2, b = 3:4), delta = 0.05, signs = c("+", "-"), genes = "g1")
  expect_equal(ps$p_b, 3 / 8)
  expect_equal(ps$p_all, 2 / 8)
  expect_equal(ps$selected, ps$p_all >= bfdr(ps$p_all, 0.1) & ps$p_all >= 0.5)
  expect_error(pleiotropy(fit, list(a = "zz"), genes = "g1"), "Unknown or empty")
  expect_error(pleiotropy(fit, list(a = 1, b = 2), signs = "+", genes = "g1"), "one entry per group")
})

test_that("old fits without latent_sd: informative error, latent scale still works", {
  set.seed(9)
  sim <- simulate_fmgpt(n1 = 60, n2 = 120, n_regions = 1, genes_per_region = 3, snps_per_gene = 3,
                        q = 3, m = 1)
  fit <- fmgpt(sim$Y, sim$response_types, X_hat = sim$grex_gwas, n_iter = 30, burnin = 10)
  old <- fit
  old$draws$latent_sd <- NULL
  expect_error(gene_trait_effects(old, scale = "standardized"), "refit|Refit")
  expect_error(trait_claims(old, family = "all"), "Refit")
  expect_equal(gene_trait_effects(old)[c("mean", "lfsr")], gene_trait_effects(fit)[c("mean", "lfsr")])
  tl <- trait_claims(old, family = "all", scale = "latent")
  expect_true(all(is.na(tl$estimate_std)))
  expect_null(summary(old)$trait_claims)
  expect_true(is.data.frame(summary(fit)$trait_claims))
  # extending an old fit pads the missing draws with NA
  ext <- fmgpt_extend(old, 10, Y = sim$Y, X_hat = sim$grex_gwas)
  expect_equal(nrow(ext$draws$latent_sd), length(ext$draws$m))
  expect_true(all(is.na(ext$draws$latent_sd[seq_along(old$draws$m), ])))
  expect_false(anyNA(ext$draws$latent_sd[-seq_along(old$draws$m), ]))
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_message(plot_effects(old), "before FMGPT 0.6.0")
})

test_that("summary() lists the traits of selected genes as in trait_claims()", {
  S <- 100
  set.seed(4)
  beta <- array(stats::rnorm(S * 3 * 3, sd = 0.02), c(S, 3, 3))
  beta[, 1, 1] <- 0.4
  beta[, 1, 3] <- -0.3
  beta[, 3, ] <- 0
  fit <- fake_fit(beta)
  fit$draws$I_beta <- matrix(1, S, 3)
  tc <- trait_claims(fit)
  sel <- tc[tc$selected & tc$gene == "g1", ]
  expect_equal(sel$trait, c("t1", "t3"))
  fit$mode <- "plugin"
  sm <- summary(fit)
  expect_equal(sm$genes$traits[sm$genes$gene == "g1"], "t1+, t3-")
  expect_equal(sm$trait_claims, tc)
  expect_equal(sm$genes$traits[sm$genes$gene == "g3"], "")
  expect_output(print(sm), "latent SD per SD of GReX")
})

test_that("plot_effects() marks lfsr claims or credible intervals", {
  set.seed(5)
  S <- 100
  beta <- array(stats::rnorm(S * 2 * 3, sd = 0.02), c(S, 2, 3))
  beta[, 1, 1] <- 0.4 + stats::rnorm(S, sd = 0.05)
  beta[, 1, 2] <- 0.03 + stats::rnorm(S, sd = 0.005)   # small but confidently signed
  fit <- fake_fit(beta)
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  pl <- plot_effects(fit)
  pc <- plot_effects(fit, mark = "ci")
  tc <- trait_claims(fit)
  sel <- tc[tc$selected, ]
  expect_equal(sum(pl$marked), nrow(sel))
  expect_true(all(pl$marked[cbind(sel$gene, sel$trait)]))
  expect_true(pl$marked["g1", "t1"])
  expect_false(pl$marked["g1", "t2"])
  expect_true(pc$marked["g1", "t2"])
  expect_equal(pc$marked, pc$lower > 0 | pc$upper < 0)
  expect_silent(plot_effects(fit, values = "prob"))
  expect_error(plot_effects(fit, values = "x"), "TRUE, FALSE")
})

test_that("max_lfsr drops claims that BFDR admits to fill the error budget", {
  S <- 100
  beta <- array(1, c(S, 1, 20))
  beta[, 1, 20] <- 0
  beta[1:5, 1, 20] <- 0.3                 # trait 20: lfsr 0.95, direction "+"
  fit <- fake_fit(beta)
  plain <- trait_claims(fit, family = "all", max_lfsr = 1)
  expect_equal(plain$lfsr[20], 0.95)
  expect_true(plain$selected[20])          # mean lfsr 0.95 / 20 < 0.1
  expect_true(all(plain$selected))
  capped <- trait_claims(fit, family = "all")
  expect_false(capped$selected[20])
  expect_true(all(capped$selected[1:19]))
  expect_identical(trait_claims(fit, family = "all", max_lfsr = 0.95)$selected, plain$selected)
  fit$draws$I_beta <- matrix(1, S, 1)
  fit$mode <- "plugin"
  expect_false(grepl("t20", summary(fit)$genes$traits[1]))
  expect_true(grepl("t20\\+", summary(fit, max_lfsr = 1)$genes$traits[1]))
  expect_output(print(summary(fit)), "lfsr <= 0.5")
  for (bad in list(0, 1.5, NA_real_, c(0.2, 0.3), "a")) {
    expect_error(trait_claims(fit, max_lfsr = bad), "max_lfsr")
  }
})

test_that("pleiotropy() caps the error probability of selected claims", {
  S <- 100
  beta <- array(0.3, c(S, 20, 2))
  beta[, 20, ] <- 0
  beta[1:5, 20, ] <- 0.3                    # gene 20: p_all 0.05
  fit <- fake_fit(beta)
  g <- fit$gene_names
  plain <- pleiotropy(fit, list(a = 1, b = 2), genes = g, max_lfsr = 1)
  expect_equal(plain$p_all[20], 0.05)
  expect_true(all(plain$selected))          # mean error 0.95 / 20 < 0.1
  capped <- pleiotropy(fit, list(a = 1, b = 2), genes = g)
  expect_identical(capped$selected, c(rep(TRUE, 19), FALSE))
  expect_equal(attr(capped, "max_lfsr"), 0.5)
  expect_identical(pleiotropy(fit, list(a = 1, b = 2), genes = g, max_lfsr = 0.95)$selected,
                   plain$selected)
  expect_error(pleiotropy(fit, list(a = 1, b = 2), genes = g, max_lfsr = 0), "max_lfsr")
})
