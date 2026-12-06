# Fits with gene_update = "conditional" (the default up to 0.6.0) must give
# exactly the draws of FMGPT 0.4.0 for a given seed, and default fits those of
# ref-draws-collapsed.rds (references made on the development machine;
# floating-point details of other BLAS builds can differ, so skip on CRAN).
test_that("conditional gene update reproduces the FMGPT 0.4.0 draws exactly", {
  skip_on_cran()
  ref <- readRDS(test_path("ref-draws-0.4.0.rds"))
  now <- run_ref_cases(gene_update = "conditional")
  for (nm in names(ref)) {
    for (el in names(ref[[nm]])) {
      expect_identical(now[[nm]][[el]], ref[[nm]][[el]], label = paste0(nm, "$", el))
    }
  }
})

test_that("default (collapsed) fits reproduce the stored draws exactly", {
  skip_on_cran()
  ref <- readRDS(test_path("ref-draws-collapsed.rds"))
  now <- run_ref_cases()
  for (nm in names(ref)) {
    for (el in names(ref[[nm]])) {
      expect_identical(now[[nm]][[el]], ref[[nm]][[el]], label = paste0(nm, "$", el))
    }
  }
})
