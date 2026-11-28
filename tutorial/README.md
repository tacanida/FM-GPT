# FM-GPT tutorial

`FMGPT_tutorial.Rmd` is a start-to-finish tutorial: it simulates an EHR +
TWAS study with a known truth, runs a univariate TWAS, fine-maps every locus
with FM-GPT, interprets the results and compares the settings of `fmgpt()`.
`FMGPT_tutorial.html` and `FMGPT_tutorial.pdf` are the rendered copies.

## Re-running it

Rendering needs the FMGPT package and `glmnet`, `MASS`, `rmarkdown` and
`knitr`. Then run:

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
  burn-in, cores, the number of replicates in the accuracy study, and the
  cache directory. Override them without editing the file:

  ```r
  rmarkdown::render("FMGPT_tutorial.Rmd",
                    params = list(n_iter = 5000, burnin = 2000, n_reps = 20))
  ```

- **Cache.** Every fitted model is saved in `fits/`, so re-knitting after a
  text edit takes seconds. After you change a model setting in the code, set
  `refit = TRUE` or delete `fits/`.
- **Runtime.** A first run takes about 5 minutes on 20+ cores (about 50
  fits of roughly 35 s each, with FMGPT 0.3.0). It takes longer on fewer
  cores; `n_reps = 0` skips the replicate study.
- **Without RStudio.** Outside RStudio, rmarkdown needs pandoc on the `PATH`,
  or `RSTUDIO_PANDOC` pointing to RStudio's bundled copy.
