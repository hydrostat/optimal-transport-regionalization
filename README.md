# Optimal Transport Regionalization

Estimate flood growth curves at ungauged sites from annual maxima at donor stations. Compare a regional L-moment fit (Hosking–Wallis, HW) with Wasserstein quantile pooling, with and without regularization.

The fastest way to reproduce the selected synthetic and regional results is to start with the archived estimates. To apply the methods to new records, start with the [five-method example](#try-the-estimators).

## Reproduce selected results

Open a clean R session in the directory containing this README. All paths in this guide start here. Standard R is sufficient for this step.

```r
source("scripts/reproduce.R")
```

Expect **30 CSV files and seven PDF figures** in `output/paper/` from the default run in a clean copy: 21 CSV files and six figures for the synthetic experiments, plus nine CSV files and Figure 5 for Rio Grande do Sul (RS). Both sets of archived summaries are included, along with the two processed RS input tables for independent regional reanalysis. The station map and source map layers are not included.

To check a result, open `output/paper/primary_contrasts.csv`. For the mixed-family populations (block C) at 1,000 years, mean relative RMSE is **14.982% for HW** and **13.939% for OT-SR** across 108 configurations. The difference is −1.043 percentage points. This is a synthetic comparison against known quantiles.

| Scientific question | Files in `output/paper/` |
|---|---|
| How does the effect vary with record length and return period? | `figure_2.pdf` and `primary_contrasts.csv` |
| How do transfer error, bias and variance contribute? | `figure_3.pdf`, `table_s4a.csv`, `table_s4b.csv` |
| What changes between successive pooling rules? | `figure_4.pdf` and `table_2.csv` |
| Where do populations differ, and how precise are the contrasts? | `figure_s1.pdf`, `figure_s2.pdf`, `figure_s3.pdf` and `table_s3.csv` |
| How do weighting and pooling affect regional growth curves and predictive scores in RS? | `figure_5.pdf`, `table_3.csv`, `table_s2a.csv`, `table_s2b.csv`, `table_s5a.csv` and `table_s5b.csv` |

Each PDF has a CSV with the same base name. [Methods](METHODS.md) contains the conceptual Tables 1 and S1. The script recomputes summaries from [configuration and population estimates](precomputed/README.md). It neither fits donor distributions nor simulates networks. It always reads `precomputed/`, even if local reruns exist.

For numerical output only, set `Sys.setenv(OTR_PLOTS = "no")` before sourcing the script. The default is `"yes"`. `OTR_GROUP` accepts `"auto"` (default, available groups), `"synthetic"`, `"rs"` or `"all"`. An explicit request for missing inputs stops the run. Repeated runs overwrite the selected files and leave other files in place, including existing PDFs when plots are disabled. Start in a fresh copy to avoid mixing runs. Reset optional settings with `Sys.unsetenv(c("OTR_GROUP", "OTR_PLOTS"))`.

## Try the estimators

With the R package `lmom` installed, run the [self-contained example](scripts/example.R).

```r
source("scripts/example.R")
```

The example prints 25 estimates for three illustrative donor records at 10, 50, 100, 500 and 1,000 years. All are admissible in the tested environment. For instance, the 100-year OT-SR growth factor is approximately **1.85744**.

For your own application, only [R/estimators.R](R/estimators.R) is required. Replace the three illustrative series and weights below. Exclude the target station before fitting. Supply at least four finite annual maxima per donor, with positive sample mean and L-scale. Weights are positional, must be nonnegative and must have a positive sum. Zero weights drop donors. The functions normalize the remaining weights.

```r
source("R/estimators.R")
donors <- list(
  A = c(82, 61, 95, 77, 112, 68, 87, 73, 140, 91, 103, 80),
  B = c(53, 70, 41, 66, 57, 88, 49, 76, 61, 55, 97, 64),
  C = c(95, 83, 79, 99, 121, 88, 73, 91, 112, 86, 134, 98)
)
z <- otr_prepare(donors)
fits <- otr_estimate(z, weights = c(A = 0.5, B = 0.3, C = 0.2))
sr <- fits[["OT-SR"]]
data.frame(years = otr_T, growth_factor = sr$estimate, eligible = sr$eligible)
```

`otr_estimate()` returns HW, OT-S and OT-SR. `otr_mechanism()` adds OT-A and OT-B, plus the diagnostic `SR-uncapped`. Use `estimate` for inference. The field `q` retains pointwise values even if a transport fit fails the finite-second-moment criterion. Inspect `pointwise`, `W2` and `eligible` before interpreting a missing estimate. To obtain discharge, multiply the dimensionless growth factor by an independently estimated index flood for the target, in the desired discharge units.

## Choose a workflow

| Task | Required inputs and packages | Destination |
|---|---|---|
| [Reproduce selected results](scripts/reproduce.R) | Standard R, synthetic design and archived synthetic and regional tables | `output/paper/` |
| [Try the estimators](scripts/example.R) | `lmom`, illustrative records embedded in the script | Console |
| [Reanalyse the RS case study](scripts/run_rs.R) | `lmom`, `sf` with `s2` and [included RS data](data/README.md#rio-grande-do-sul) | `output/recomputed/rs/` |
| [Recalculate the synthetic experiments](#optional-monte-carlo-runs) | `lmom`, fixed design, standard R parallel tools and local storage for blocks | `output/work/` and `output/recomputed/` |

The tested environment was R 4.6.1 on Windows x86-64, with `lmom` 3.3, `sf` 1.1.3 and `s2` 1.1.13. These are tested versions. The scripts do not install packages. Only the RS distance calculation uses `sf` and `s2`.

## Optional Monte Carlo runs

**High computational cost.** The archived primary and follow-up runs used 329,000 and 489,000 networks respectively and stored 8,180 blocks in total. Full production can take many hours. Keep all local blocks and run one session per destination. No production run is needed to use the guide above.

The two simulation scripts require an explicit mode. The following optional small test uses four networks in one configuration from each of A, B and C. It writes to `output/work/primary/smoke/`.

```r
Sys.setenv(OTR_MODE = "smoke", OTR_WORKERS = "1")
source("scripts/run_primary.R")
Sys.unsetenv(c("OTR_MODE", "OTR_WORKERS"))
```

For a deliberate full rerun, use [the fixed design](data/README.md#synthetic-populations) and follow this order. Set each variable with `Sys.setenv()` before sourcing its script and unset it afterwards. Without a mode, the producers display instructions and stop.

1. Set `OTR_MODE` to `"initial"` and source [scripts/run_primary.R](scripts/run_primary.R). When the initial allocation is complete, use `"extend"` if requested. Wait for `Completed primary production` and `output/work/primary/production/complete.rds`.
2. Set `OTR_410_MODE` to `"initial"` and source [scripts/run_mechanisms.R](scripts/run_mechanisms.R). The follow-up reuses primary seeds and requires complete primary production, even for its own `"smoke"` mode. Use `"extend"` if requested and wait for `Completed mechanisms production`.
3. Source [scripts/analyse_mechanisms.R](scripts/analyse_mechanisms.R) to read both sets of blocks without drawing new networks. It checks the archived follow-up size of 489,000 networks and 4,890 blocks. If that check fails, inspect `output/recomputed/mechanisms/run_size.csv` before comparing results.

`OTR_WORKERS` accepts `"1"` or `"2"` (default). `OTR_MAX_HOURS` defaults to `"4"` and limits dispatch of new blocks. Active work may finish later. After a time-budget message, resume with the **same mode**. Keep the design, code, R and lmom versions unchanged. Never bypass a lock, missing block or signature mismatch. Use a fresh copy for an independent run.

The primary summaries are in `output/recomputed/primary/`. The follow-up writes simulation tables to `output/recomputed/mechanisms/simulation/` and analyses to `output/recomputed/mechanisms/`. These files remain separate from the archived inputs.

## Scope of verification

Clean sessions reproduced the example, population references, compact tables and figures, and the RS analysis with the processed inputs now included. The synthetic checks also covered selected archived blocks. The reorganized scripts have not undergone a new full Monte Carlo run, a parallel production test or a restart test. The exact historical follow-up driver could not be identified from its archived signature. The comparisons establish agreement with archived results for the tested paths.

See [Methods](METHODS.md) for eligibility, error decomposition and interpretation, [data](data/README.md) for input formats, and [precomputed results](precomputed/README.md) for provenance and comparison sets.

## Citation and reuse

> Wilson dos Santos Fernandes (2026). *Optimal Transport Regionalization* [Computer software].

Use [CITATION.cff](CITATION.cff) for software metadata. Include the identifier of the exact revision or archive you used when available. The associated manuscript is titled *Optimal transport for regional flood frequency analysis at ungauged sites*.

The R code and its documentation are covered by the [MIT license](LICENSE). The synthetic inputs and archived synthetic results, and the original scientific results of the RS analysis to the extent of rights held by the author, are covered by [CC BY 4.0](DATA_LICENSE.md). The processed RS input tables are publicly redistributed with authorization and retain the applicable conditions of their original sources. See [data licensing and attribution](DATA_LICENSE.md) for details and credit the data separately when reusing them.
