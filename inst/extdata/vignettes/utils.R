# Helpers shared by the FMGPT vignettes: loading the pre-computed results,
# tables, numbers in the text, and the plotting style. The vignettes source
# this file with
#   source(system.file("extdata", "vignettes", "utils.R", package = "FMGPT"))

# Read one of the pre-computed objects made by make_vignette_data.R
vignette_data <- function(name)
  readRDS(system.file("extdata", "vignettes", paste0(name, ".rds"), package = "FMGPT",
                      mustWork = TRUE))

# Numbers in the text: r2() and r3() round to 2 or 3 decimals, rng() and fmt()
# give a range such as "0.12–0.34" (one value when both ends agree, and
# "-0.05 to 0.02" when it includes a negative number), and lst() joins names
# into "a, b and c". None of them prints "-0.00".
fmt_num <- function(x, d) sub("^-(0\\.0*)$", "\\1", formatC(x, format = "f", digits = d))

# Show a result as a formatted table. Every non-integer numeric column gets the
# same number of decimals; numeric columns are right-aligned.
tab <- function(x, caption = NULL, digits = 3, ...) {
  x <- as.data.frame(x, check.names = FALSE, stringsAsFactors = FALSE)
  is_num <- vapply(x, is.numeric, TRUE)
  for (j in which(is_num)) {
    v <- x[[j]]
    if (any(!is.na(v) & v != round(v))) x[[j]] <- ifelse(is.na(v), NA, fmt_num(v, digits))
  }
  knitr::kable(x, caption = caption, align = ifelse(is_num, "r", "l"), ...)
}
r2 <- function(x) fmt_num(x, 2)
r3 <- function(x) fmt_num(x, 3)
rng <- function(x, d = 2) paste(unique(fmt_num(range(x), d)),
                                collapse = if (min(x) < 0) " to " else "–")
fmt <- function(x, d = 1) rng(x, d)
lst <- function(x) if (length(x) < 2) paste(x) else
  paste(paste(head(x, -1), collapse = ", "), "and", tail(x, 1))

# Posterior means as text, with * when the 95% credible interval excludes 0
star_fmt <- function(m, sig, digits = 2)
  matrix(paste0(fmt_num(m, digits), ifelse(sig, "\\*", "")), nrow(m), dimnames = dimnames(m))

# Gene selection against the truth
score <- function(sel, causal) c(selected = sum(sel), true_positives = sum(sel & causal),
                                 power = mean(sel[causal]),
                                 FDR = if (any(sel)) mean(!causal[sel]) else 0)

# Readable names of the example's phenotypes, for the text
pheno_label <- c(afib = "AFib", mi = "MI", ulcerative_colitis = "ulcerative colitis", crp = "CRP",
                 cardiology_visits = "cardiology visits", bmi = "BMI", hba1c = "HbA1c",
                 hypothyroidism = "hypothyroidism", gallstones = "gallstones",
                 prescriptions = "prescriptions", hypertension = "hypertension",
                 migraine = "migraine")

# Colours of the package's plots (blue = negative / first series, red = positive)
col <- list(ink = "#0b0b0b", ink2 = "#52514e", grid = "#e1e0d9", surface = "#fcfcfb",
            neutral = "#f0efec", blue = "#2a78d6", orange = "#eb6834", aqua = "#1baf7a",
            yellow = "#eda100", violet = "#6250d6", red = "#e34948", grey = "#b8b7b1")
set_par <- function(...) par(bg = col$surface, fg = col$ink2, col.axis = col$ink2,
                             col.lab = col$ink2, font.main = 1, cex.main = 1, las = 1,
                             tcl = -0.2, mgp = c(2, 0.5, 0), bty = "n", ...)

# Heatmap of a matrix with its values printed in the cells
heat <- function(M, main, zlim = c(-1, 1), digits = 2, star = NULL, cex = 0.7,
                 mar = c(8, 9, 3, 1), legend = NULL, sequential = FALSE) {
  set_par(mar = mar)
  pal <- if (sequential) colorRampPalette(c(col$neutral, col$red))(101) else
    colorRampPalette(c(col$blue, col$neutral, col$red))(101)
  image(seq_len(ncol(M)), seq_len(nrow(M)), t(M[nrow(M):1, , drop = FALSE]), zlim = zlim,
        col = pal, axes = FALSE, xlab = "", ylab = "", main = main)
  axis(1, seq_len(ncol(M)), colnames(M), las = 2, lwd = 0, cex.axis = 0.8)
  axis(2, seq_len(nrow(M)), rev(rownames(M)), lwd = 0, cex.axis = 0.8)
  lab <- fmt_num(M, digits)
  if (!is.null(star)) lab <- paste0(lab, ifelse(star, "*", ""))
  text(rep(seq_len(ncol(M)), each = nrow(M)), rep(nrow(M):1, ncol(M)), lab, cex = cex,
       col = ifelse(abs(M) > 0.6 * max(abs(zlim)), "white", col$ink))
  if (!is.null(legend)) mtext(legend, side = 1, line = mar[1] - 1.2, cex = 0.75, col = col$ink2)
}

# Summaries of a fitted model, or of a stored summary of one (see
# make_vignette_data.R), used to compare settings
rmse_gte <- function(s, truth) {
  m <- if (inherits(s, "fmgpt")) gene_trait_effects(s)$mean else s$gene_trait$mean
  sqrt(mean((m - truth$gene_trait[rownames(m), ])^2))
}
null_pip <- function(s, truth) { p <- if (inherits(s, "fmgpt")) pip(s) else s$pip; p[!truth$causal[names(p)]] }
fit_row <- function(s, truth, gene = "A3") {
  fit <- inherits(s, "fmgpt")
  c(`mean $m$` = mean(if (fit) s$draws$m else s$m),
    `effective factors` = sum((if (fit) summary(s)$factor_variance else s$factor_variance) >= 0.05),
    setNames(unname((if (fit) pip(s) else s$pip)[gene]), paste("PIP", gene)),
    `max null PIP` = max(null_pip(s, truth)),
    `RMSE of $B\\Lambda^\\top$` = rmse_gte(s, truth),
    `runtime (s)` = round(s$settings$runtime))
}
compare_fits <- function(fl, truth, caption, gene = "A3")
  tab(t(sapply(fl, fit_row, truth = truth, gene = gene)), caption = caption)
