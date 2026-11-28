This directory contains:

- `run_fmgpt_example.R`: fits FM-GPT to the bundled example dataset
  (`inst/extdata/fmgpt_example.rds`, made by `inst/extdata/make_fmgpt_example.R`)
  and compares every output with the known truth. It also writes
  `fmgpt_example_plots.pdf`. Its first pages use the package's plotting
  functions, which need no ground truth:
  - `plot_trace()`: traces, including the number of factors m (`fit$draws$m`)
    and the running gene PIPs;
  - `plot_pip()` and `plot_factors()`: PIPs with the BFDR cut-off, posterior of
    m and the effective number of factors;
  - `plot_effects()`: gene → phenotype and covariate → phenotype heatmaps;
  - `plot_paths()`: gene → factor → phenotype path diagrams;
  - `plot_loadings()`: aligned loadings, gene and covariate effects.

  The last two pages compare with the truth: B Λ' estimates vs truth, and joint
  versus two-stage GReX.

  Takes about a minute.
- `epsilon_sensitivity.R`: refits the example over a grid of loading cut-offs
  `epsilon`, with two chains each, and writes `epsilon_sensitivity.pdf`. Takes a few
  minutes on several cores.
- `fmgpt_simulation_code.R`: one replicate of a simulation similar to
  Scenario 1 of the FM-GPT paper.
- `FM_GPT_Tutorial.pdf`: the original tutorial for version 0.1. It uses the
  deprecated `FMGPT()` interface and is superseded by
  `../tutorial/FMGPT_tutorial.Rmd`.

The scripts write their PDFs to the working directory. `output/` (git-ignored)
holds copies from a local run.
