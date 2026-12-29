# Input data

The two synthetic CSV files in this directory define the populations and experiment. The two RS CSV files contain the processed regional inputs. The archived performance estimates are in [precomputed](../precomputed/README.md). The [estimator example](../scripts/example.R) uses its own illustrative records.

## Synthetic populations

Wilson dos Santos Fernandes (2026) provides the two synthetic CSV files under [CC BY 4.0](../DATA_LICENSE.md). The regional inputs are distributed separately under the applicable conditions of their original sources; see [data licensing](../DATA_LICENSE.md).

Start from the fixed design. The compact reproduction reads [design.csv](synthetic/design.csv). Generating networks also requires [sites.csv](synthetic/sites.csv). Both files are comma-separated, use a decimal point and represent missing values as `NA`. Preserve the row order, identifiers and full numeric precision when reading or copying them.

| Block | Populations | Configurations | Design |
|---|---:|---:|---|
| A | 9 | 36 | Homogeneous sites, one family and parameter set within each population |
| B | 18 | 72 | GEV sites with varying parameters, including expanded heterogeneity for S3 and S4 |
| C | 27 | 108 | Mixed distribution families, with three rotations per centre and scenario |

Each population has 20 sites. Crossing each population with record lengths of 15, 30, 50 and 75 years gives 216 configurations. The follow-up keeps all lengths for C and the shortest and longest for A and B, giving 162 configurations. Population and station identifiers here refer to artificial sites.

### How to join the files

- `design.csv` has 216 rows. The key is `config_id`. Each pair of `population_id` and `n` occurs once. `n` is record length in years, `sites` is the number of sites, and `initial_reps` is the initial allocation of 1,000 independent networks.
- `sites.csv` has 1,080 rows. The key is `population_id, site_id`. Site numbers 1–20 restart within each population. To inspect a configuration, look up its `population_id` in the design and select the 20 matching sites.
- Both files carry `block`, `centre`, `scenario`, `amplitude`, `rotation`, `origin` and `source_population`. The centre labels are P1, P2 and P3star. Scenario labels distinguish homogeneous (S0), varying-parameter (S1–S4) and mixed-family (F1–F3) populations. `amplitude` records the design multiplier. `rotation` labels the family arrangement in C and is missing elsewhere.

### Generator parameters and reference values

| Fields in `sites.csv` | Meaning |
|---|---|
| `family`, `location`, `scale`, `shape` | GEV, generalized normal (GNO) or Pearson type III (PE3) and its parameters in the `lmom` convention. For GEV, `shape` equals −ξ. |
| `mean`, `cv`, `t3`, `t4` | Population mean, L-CV, L-skewness and L-kurtosis. `cv` is the second L-moment divided by the mean. |
| `q10`, `q50`, `q100`, `q500`, `q1000` | True unit-mean growth factors for return periods in years. |
| `q_eps` | Lower-tail quantile at probability 10⁻¹⁰ used to check the generator. |

The design was exported at full precision from the study's fixed population object (stage 239). `origin` identifies the baseline design (200), expanded heterogeneity study (235C) or family experiment (236A). `source_population` preserves the upstream identifier. The values used for the expanded scenarios came from the archived heterogeneity frontier. No pilot rerun is required.

[R/simulation.R](../R/simulation.R) uses the generating family to draw the records and compute reference values. Estimators select families from donor L-moments. Each site in turn serves as the held-out target. The true target quantile is used for evaluation only.

## Rio Grande do Sul

The study used daily discharge records from ANA HidroWeb and the ANA–UFMG compilation for the Rio Grande do Sul case study in Brazil. The processed records, basin attributes and regional assignments are included with authorization for public redistribution, together with the [regional aggregates](../precomputed/README.md#regional-aggregates). Credit the original sources and observe their applicable conditions (see [data licensing](../DATA_LICENSE.md)). Raw downloads alone do not reproduce the station selection, quality screening or regional assignments. Daily records and cartographic layers are not included.

The two files below are included in `data/rs/`. Use UTF-8, comma-separated fields, a header, a decimal point and empty missing fields. Keep `station_id` as eight digits of text. Logical values are `TRUE` or `FALSE`.

| File | Row and key | Fields and units |
|---|---|---|
| [annual_maxima.csv](rs/annual_maxima.csv) | 4,635 observations keyed by `station_id, water_year` | `water_year` follows the source's May–April year label. `annual_maximum_m3_s` is the maximum daily discharge in m³/s before normalization. |
| [stations.csv](rs/stations.csv) | 90 rows keyed by `station_id` | Drainage area `area_km2` in km², `longitude_deg` and `latitude_deg` in decimal degrees (EPSG:4326), and the six fields below. |

| Station field | Interpretation |
|---|---|
| `in_rs65` | Membership in the 65-station historical set |
| `historical_curve` | Historical curve label, used for members of that set |
| `spatial_region` | Extended region R1–R4 if uniquely assigned |
| `spatial_status` | `assigned` or `outside` |
| `analysis_region` | Historical curve for the historical set, spatial region for external stations |
| `regional_eligible` | Availability of an analysis region for regional HW and scale prediction, independently of distributional admissibility |

The study retained 4,576 maxima from the March 2025 compilation and 59 from the October 2024 compilation. Keep the observed years only. Do not fill gaps or shift year labels. The records have 10–84 observations. Historical membership takes precedence over polygon assignment. The analysis uses the supplied region fields and station coordinates, so no map layers are needed.

Run the following with the two included input tables and the packages listed in the [main guide](../README.md#choose-a-workflow).

```r
source("scripts/run_rs.R")
```

The study-specific script checks the station set and writes 26 CSV files to `output/recomputed/rs/`. Inspect `station_results.csv` for estimates and status codes, `weights.csv` for donor membership, `performance.csv` for scores and `control_checks.csv` for agreement between shared methods. Reuse of the source-derived records must follow the applicable source conditions described in [DATA_LICENSE.md](../DATA_LICENSE.md). The script does not populate `precomputed/rs/`.
