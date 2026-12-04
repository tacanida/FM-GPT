# Regenerate tests/testthat/ref-draws-0.4.0.rds. Run from the package root with
# FMGPT 0.4.0 installed in `lib` (the build whose output the tests guard):
#   Rscript tests/make_reference_draws.R <lib>
args <- commandArgs(TRUE)
lib <- if (length(args)) args[1] else .libPaths()[1]
library(FMGPT, lib.loc = lib)
stopifnot(packageVersion("FMGPT", lib.loc = lib) == "0.4.0")
source("tests/testthat/helper-cases.R")
saveRDS(run_ref_cases(), "tests/testthat/ref-draws-0.4.0.rds", version = 2)
