# Helpers that compare FM-GPT estimates with the simulated truth. Used by the
# "accuracy" vignette and by make_vignette_data.R (for the replicate study).

# Truth on the scale of a locus fit. X_model is the GReX the fit was given
# (only the causal genes' columns are used); genes are the genes of the locus.
# Uses no phenotype data.
target_truth <- function(truth, covariates, X_model, genes) {
  S <- scale(truth$grex_gwas) %*% truth$B     # true genetic part of each axis
  B <- matrix(0, length(genes), ncol(S), dimnames = list(genes, colnames(S)))
  c_l <- setNames(numeric(ncol(S)), colnames(S))
  for (l in seq_len(ncol(S))) {   # regress each axis on the genes that truly act on it
    on <- genes[truth$B[genes, l] != 0]
    Z <- cbind(1, scale(X_model[, on, drop = FALSE]), scale(covariates))
    ls <- lm.fit(Z, S[, l])
    B[on, l] <- ls$coefficients[1 + seq_along(on)]
    c_l[l] <- sqrt(1 + var(ls$residuals))             # axis scale factor
  }
  list(Lambda = sweep(truth$Lambda_model, 2, c_l, `*`), B = sweep(B, 2, c_l, `/`),
       scale = c_l)
}

# All permutations of 1..n (n is the number of factors, so small)
perms <- function(n) {
  if (n == 1) return(list(1L))
  unlist(lapply(seq_len(n), function(i)
    lapply(perms(n - 1), function(p) c(i, setdiff(seq_len(n), i)[p]))), recursive = FALSE)
}

# Take the varimax-aligned factors of a fit (align_factors(); no truth used) and
# match them to the true factors by permutation and sign only. B_scale rescales
# rows of B (joint mode, whose GReX are not standardized).
match_to_truth <- function(af, target, B_scale = NULL) {
  L_true <- target$Lambda
  ip <- crossprod(L_true, af$Lambda$mean)               # true x estimated factors
  P <- perms(ncol(L_true))
  best <- P[[which.max(sapply(P, function(p) sum(abs(ip[cbind(seq_along(p), p)]))))]]
  sg <- sign(ip[cbind(seq_along(best), best)])
  genes <- rownames(af$B$mean)
  fix <- function(x, rows, scale = 1) {
    a <- sweep(x$lower[rows, best, drop = FALSE], 2, sg, `*`) * scale
    b <- sweep(x$upper[rows, best, drop = FALSE], 2, sg, `*`) * scale
    out <- list(mean = sweep(x$mean[rows, best, drop = FALSE], 2, sg, `*`) * scale,
                lower = pmin(a, b), upper = pmax(a, b))
    lapply(out, function(z) { colnames(z) <- colnames(L_true); z })
  }
  list(Lambda = fix(af$Lambda, rownames(L_true)),
       B = fix(af$B, genes, if (is.null(B_scale)) 1 else B_scale[genes]),
       Lambda_true = L_true, B_true = target$B[genes, , drop = FALSE])
}

# Stack the B estimates of several loci
stack_B <- function(recs) {
  out <- lapply(c(mean = "mean", lower = "lower", upper = "upper"),
                function(s) do.call(rbind, lapply(recs, function(r) r$B[[s]])))
  out$true <- do.call(rbind, lapply(recs, `[[`, "B_true"))
  out
}

# Accuracy and support recovery of an estimated matrix
recovery <- function(est, true) {
  nz <- true != 0
  sig <- est$lower > 0 | est$upper < 0                 # 95% CrI excludes 0
  c(correlation = cor(as.vector(est$mean), as.vector(true)),
    RMSE = sqrt(mean((est$mean - true)^2)),
    `95% CrI coverage` = mean(true >= est$lower & true <= est$upper),
    `non-zeros detected` = sum(sig & nz), `of` = sum(nz),
    `zeros flagged` = sum(sig & !nz), `of ` = sum(!nz),
    `max abs(est.) at a zero` = max(abs(est$mean[!nz])),
    `correct sign` = mean(sign(est$mean[nz]) == sign(true[nz])))
}

# Format recovery() results (one row per estimate) for display
show_recovery <- function(r) {
  r <- rbind(r)
  cnt <- function(x) prettyNum(round(x, 1))
  out <- data.frame(
    correlation = sprintf("%.3f", r[, "correlation"]),
    RMSE = sprintf("%.3f", r[, "RMSE"]),
    `95% CrI coverage` = sprintf("%.0f%%", 100 * r[, "95% CrI coverage"]),
    `true non-zeros detected` = paste(cnt(r[, "non-zeros detected"]), "of", cnt(r[, "of"])),
    `true zeros flagged` = paste(cnt(r[, "zeros flagged"]), "of", cnt(r[, "of "])),
    `largest estimate at a true zero` = sprintf("%.3f", r[, "max abs(est.) at a zero"]),
    `correct sign` = sprintf("%.0f%%", 100 * r[, "correct sign"]),
    check.names = FALSE)
  rownames(out) <- rownames(r)
  t(out)
}
