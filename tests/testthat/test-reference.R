# Default fits must give exactly the draws of FMGPT 0.4.0 for a given seed
# (reference made on the development machine; floating-point details of other
# BLAS builds can differ, so skip on CRAN).
test_that("default fits reproduce the FMGPT 0.4.0 draws exactly", {
  skip_on_cran()
  ref <- readRDS(test_path("ref-draws-0.4.0.rds"))
  now <- run_ref_cases()
  for (nm in names(ref)) {
    for (el in names(ref[[nm]])) {
      expect_identical(now[[nm]][[el]], ref[[nm]][[el]], label = paste0(nm, "$", el))
    }
  }
})
