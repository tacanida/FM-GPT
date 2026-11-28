# FM-GPT tutorial

`FMGPT_tutorial.Rmd` walks through an FM-GPT analysis from start to finish on
a simulated EHR + TWAS study with a known truth: a univariate TWAS,
fine-mapping each locus, checking convergence, selecting genes with a
Bayesian FDR, naming the disease axes and describing each gene's effects.
It uses the default settings throughout. The package vignettes
(`vignette("fmgpt-1-inputs")` to `vignette("fmgpt-5-accuracy")`) cover each
step in detail with the same study. `FMGPT_tutorial.html` and
`FMGPT_tutorial.pdf` are the rendered copies.

## Re-running it

Rendering needs the FMGPT package and `glmnet`, `MASS`, `rmarkdown` and
`knitr`. The simulation code is read from the installed package
(`system.file("extdata", "vignettes", "ehr_example.R", package = "FMGPT")`),
so install FMGPT from this version of the repository first. Then run:

```r
rmarkdown::render("FMGPT_tutorial.Rmd")
```

This renders the HTML version, the first output in the header. In RStudio, the Knit button does the same.

For the PDF, or both formats at once:

```r
rmarkdown::render("FMGPT_tutorial.Rmd", output_format = "pdf_document")
rmarkdown::render("FMGPT_tutorial.Rmd", output_format = "all")
```

The PDF needs a LaTeX installation, for example TinyTeX:

```r
install.packages("tinytex")
tinytex::install_tinytex(version = "2026.11")
```

With tinytex older than 0.62, or the default "daily" build, the download can fail with "No download method works". The PDF uses `xelatex` and the macOS fonts STIX Two Text and Menlo (`mainfont` and `monofont` in the header), plus the LaTeX additions in `preamble.tex`. On another operating system, change the two fonts.

- **Settings.** The YAML header has `params` for the number of iterations,
  burn-in, cores and the cache directory. Override them without editing the
  file:

  ```r
  rmarkdown::render("FMGPT_tutorial.Rmd", params = list(n_iter = 5000, burnin = 2000))
  ```

- **Cache.** Every fitted model is saved in `fits/`, so re-knitting after a
  text edit takes seconds. After you change a model setting in the code, set
  `refit = TRUE` or delete `fits/`.
- **Runtime.** A first run makes 6 fits of roughly 35 s each (FMGPT 0.3.0), so
  about 1 minute on 6 or more cores, longer on fewer.
- **Without RStudio.** Outside RStudio, rmarkdown needs pandoc on the `PATH`,
  or `RSTUDIO_PANDOC` pointing to RStudio's bundled copy.
