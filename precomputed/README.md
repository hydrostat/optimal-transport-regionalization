# Archived results

Wilson dos Santos Fernandes (2026) provides the synthetic results under [CC BY 4.0](../DATA_LICENSE.md). The regional aggregates are also included; see [data licensing and attribution](../DATA_LICENSE.md) for the scope of the author’s CC BY 4.0 license and the conditions applicable to source-derived information.

The 16 synthetic CSV files and ten regional CSV files let [scripts/reproduce.R](../scripts/reproduce.R) rebuild the selected synthetic and regional comparisons without the raw Monte Carlo blocks or a new regional fit. Keep them in place. Locally recalculated results go to `output/recomputed/` and are never selected automatically.

Use comma separators, a decimal point and `NA` for missing values. Each key below is unique **within its file**. Join by key, keeping the primary and follow-up experiments separate. `config_id` links to the [fixed design](../data/synthetic/design.csv), `population_id` identifies a population and `T` is the return period in years. The same configuration can appear in both experiments.

## Reading the estimates

The columns `first` and `second`, or the order of method names in `mask`, determine the sign. For `HW:OT-SR`, `delta` is the RMSE of OT-SR minus that of HW. Negative values favor OT-SR. Relative errors use 100 times the growth-factor error divided by the true growth factor. Differences in RMSE are in percentage points (pp) and differences in MSE are in pp². Fields named `unit_*` or ending in `_unit` use the unscaled growth-factor error.

A mask identifies which target predictions enter a comparison. `own` uses each method's eligible predictions. `pointwise` requires positive finite quantiles at the specified return periods. It can include predictions that fail the transport second-moment requirement. Paired masks use the same targets on both sides. `common_operational` uses targets eligible for HW, OT-A, OT-B and OT-SR together. `coverage` is a fraction. Missing estimates are never zero losses.

For example, locate the same `config_id` and `T` in [primary contrasts](primary/contrasts.csv) under `HW:OT-SR` and in [follow-up contrasts](mechanisms/paired_configuration.csv) under `eligible:HW:OT-SR`. [confirmatory_comparison.csv](mechanisms/confirmatory_comparison.csv) puts the two estimates side by side. The suffixes `_250` and `_420` identify the original primary and follow-up analyses. The follow-up reuses the primary networks for the selected configurations. Treating the estimates as independent would misstate their uncertainty.

## Shrinkage sensitivity

[shrinkage.csv](shrinkage.csv) contains 1,248 pilot rows keyed by `config, method, metric`. The 96 pilot configurations have their own numbering. `G075` means shrinkage of 0.75. The archived uncapped pilot (235A) preceded the confirmatory design.

- `available_pct` uses attempted targets across 100 networks of 20 sites per configuration for the selected values from G000 to G075.
- `rmse_pct` uses pointwise predictions at 1,000 years with network weighting for G070, G075 and G080.

Read `subset`, `weighting`, `networks` and `targets` with each value. The reproduction script averages configuration values with equal weights. This pilot supports the choice of shrinkage and does not replace the confirmatory comparison.

## Primary experiment

The fixed population benchmark (239) and confirmatory simulation (240) supply the five files below. [R/summaries.R](../R/summaries.R) combines them with the design to reconstruct the primary analysis (250). A network contributes a mean loss if at least one target is available under the mask. Each contributing network receives equal weight.

| File | Rows | Key | Contents |
|---|---:|---|---|
| [progress.csv](primary/progress.csv) | 216 | `config_id` | Networks, archived timing in seconds and precision status |
| [performance.csv](primary/performance.csv) | 12,960 | `config_id, mask, method, T` | Coverage, RMSE, bias and MSE components |
| [contrasts.csv](primary/contrasts.csv) | 3,240 | `config_id, mask, T` | Paired RMSE estimates, difference and Monte Carlo standard error (`mcse`) |
| [diagnostics.csv](primary/diagnostics.csv) | 648 | `config_id, method` | Admissibility, support, family and tail diagnostics. Match each `_sum` with its own `_n`. |
| [population_performance.csv](primary/population_performance.csv) | 810 | `population_id, method, T` | Transfer accuracy using known donor distributions |

## Mechanism experiment

The paired follow-up design (400), simulation (410) and analysis (420) retain the primary configuration identifiers. Losses are pooled over target–replicate pairs within a configuration. Independent networks are the units for Monte Carlo uncertainty. Block summaries give each configuration equal weight.

| File | Rows | Key | Contents |
|---|---:|---|---|
| [design.csv](mechanisms/design.csv) | 162 | `config_id` | Original one-based design index and number of primary networks reused (`archived_reps`) |
| [progress.csv](mechanisms/progress.csv) | 162 | `config_id` | Final network totals including reused networks, timing and precision |
| [paired_configuration.csv](mechanisms/paired_configuration.csv) | 11,340 | `config_id, mask, T` | Seven pairs, eligible and pointwise comparisons, uncertainty intervals and MSE terms |
| [common_configuration.csv](mechanisms/common_configuration.csv) | 3,240 | `config_id, mask, method, T` | Four methods on the common eligible set for sequential comparisons |
| [availability_configuration.csv](mechanisms/availability_configuration.csv) | 2,916 | `config_id, method, criterion` | Available and possible target counts and their ratio |
| [diagnostics_length.csv](mechanisms/diagnostics_length.csv) | 8 | `block, n` | Archived family selection, moment and cap diagnostics by record length |
| [confirmatory_comparison.csv](mechanisms/confirmatory_comparison.csv) | 810 | `config_id, T` | Matched primary and follow-up contrasts, precision and change in contrast |
| [population_performance.csv](mechanisms/population_performance.csv) | 10,260 | `population_id, mask, method, T` | Transfer errors by population, mask and method |
| [population_moment_differences.csv](mechanisms/population_moment_differences.csv) | 6,480 | `population_id, site_id, method` | Growth-curve moments and differences from HW |
| [population_family_confusion_by_population.csv](mechanisms/population_family_confusion_by_population.csv) | 486 | `population_id, true_family, selected_family` | Family selection counts, including empty cells |

The compact script recalculates the block comparisons, matched-length summaries, sequential differences and figure series. It carries forward stored population diagnostics, precision estimates, family counts and the comparison between experiments. Reconstructing the target-level losses behind these inputs requires a full local production. Raw simulation blocks are excluded.

Read `networks_total` as the total number simulated and `networks` in paired results as the number with contributing targets. `targets` counts retained target–replicate pairs. Where present, `lower_mc` and `upper_mc` describe Monte Carlo uncertainty in a contrast. A positive lower endpoint indicates a resolved loss for the second method. A negative upper endpoint indicates a resolved gain. A missing entry is distinct from a zero difference.

## Regional aggregates

All ten archived regional CSV files required by the RS branch are included under `precomputed/rs/` with authorization for public redistribution. The source analyses cover regional membership, index-flood estimation, two station holdout scenarios, their comparison and the four-method controls.

| File stem | Rows | Key |
|---|---:|---|
| [station_groups](rs/station_groups.csv) | 9 | `group, analysis_region` |
| [index_flood_coefficients](rs/index_flood_coefficients.csv) | 4 | `region` |
| [index_flood_performance](rs/index_flood_performance.csv) | 5 | `region` |
| [performance](rs/performance.csv) | 40 | `scenario, domain, config` |
| [crps_contrasts](rs/crps_contrasts.csv) | 54 | `scenario, config, reference, metric` |
| [quantile_summary](rs/quantile_summary.csv) | 90 | `scenario, config, reference, T` |
| [scenario_transfer](rs/scenario_transfer.csv) | 20 | `domain, config` |
| [admissibility](rs/admissibility.csv) | 14 | `scenario, config` |
| [control_performance](rs/control_performance.csv) | 48 | `scenario, weight, domain, method` |
| [control_quantile_contrasts](rs/control_quantile_contrasts.csv) | 100 | `scenario, weight, reference, method, T` |

To reproduce only the regional results, run `Sys.setenv(OTR_GROUP = "rs")` before sourcing `scripts/reproduce.R` to produce nine CSV files and Figure 5. The CSVs include Tables 3, S2a/b and S5a/b. Table S2b reports the leave-one-out RMSE in m³/s under `loo_rmse_m3_s`. The station map is excluded. The compact route uses no station-level observations. The separate [regional reanalysis](../data/README.md#rio-grande-do-sul) requires those observations and produces a different set of tables. For attribution and reuse conditions, see [DATA_LICENSE.md](../DATA_LICENSE.md).
