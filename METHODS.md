# Regional growth curves

## Information shared by the estimators (Table 1)

Let $w_i$ be nonnegative donor weights that sum to one after removing the target. Let $c_i$ and $t_i$ denote donor L-CV and L-skewness, and let $c_R$ and $t_R$ denote their weighted means. All fitted curves have unit mean. Choose among GEV, GNO and PE3 by the closest fitted L-kurtosis among feasible fits. Use the donor ratios for local selection and the weighted ratios for regional selection. Keep the local family fixed during refitting.

Write $C_f(t)=\min(t,g(0.49))$ for GEV and $C_f(t)=t$ otherwise. HW evaluates one fitted regional quantile. Each OT method evaluates the weighted mean of the fitted donor quantiles at a common probability.

| Method | Family | L-CV | L-skewness for final fit | GEV shape |
|---|---|---|---|---|
| HW | Regional | $c_R$ | $t_R$ | $\xi<1$ for the mean |
| OT-S | Local | $c_i$ | $t_i$ | Require $\xi<0.5$ without adjustment |
| OT-SR | Local | $c_i$ | $C_f(0.25t_i+0.75t_R)$ | Ceiling 0.49 |
| OT-A | Local | $c_R$ | $C_f(t_R)$ | Ceiling 0.49 |
| OT-B | Local | $c_i$ | $C_f(t_R)$ | Ceiling 0.49 |

OT-A and OT-B are follow-up controls. The uncapped shrinkage variant serves as a diagnostic only. The pilot sensitivity analysis informed the fixed shrinkage of 0.75 before the confirmatory experiment. A change from HW to OT-A changes both family selection and aggregation.

Earlier pilots also explored adaptive shrinkage and a wider range of heterogeneity. The archive does not identify which revision of the expanded pilot generated its results. The confirmatory analysis starts from the [fixed populations](data/README.md#synthetic-populations) and uses the same shrinkage coefficient across configurations. It does not estimate an optimal coefficient from the confirmatory results.

## Moments and support (Table S1)

Here $\mu$ and $\sigma$ are the fitted location and scale in the family parameterization. At zero shape use the limiting distribution with unbounded support. For nonzero shape the opposite endpoint to the one listed is infinite.

| Family | Shape convention and inversion | Moments and finite endpoint |
|---|---|---|
| GEV | The lmom shape is $-\xi$. Match L-skewness to $g(\xi)=2(3^\xi-1)/(2^\xi-1)-3$ with $g(0)=2\log(3)/\log(2)-3$. | Mean for $\xi<1$, second moment for $\xi<0.5$. Endpoint $\mu-\sigma/\xi$ is lower for positive $\xi$ and upper for negative $\xi$. |
| GNO | Match the L-skewness of $(1-\exp(-kZ))/k$ for standard normal $Z$. | All moments are finite for finite shape. Endpoint $\mu+\sigma/k$ is lower for negative $k$ and upper for positive $k$. |
| PE3 | For conventional skewness $\gamma$, let $a=4/\gamma^2$ and $U$ have gamma shape $a$ and unit scale. Match the L-skewness of $\operatorname{sign}(\gamma)(U-a)/\sqrt{a}$. | All moments are finite. Endpoint $\mu-2\sigma/\gamma$ is lower for positive skewness and upper for negative skewness. |

Fit location and scale for unit mean and the specified L-CV. If approximate inversion crosses the GEV ceiling in a constrained fit, restore the ceiling while preserving both moments. Eligibility requires finite positive quantiles at the five return periods and, for transport estimators, finite donor second moments. Support checks and the historical probability of nonpositive flow are separate diagnostics.

## Growth factors and discharge

For return period $T$ in years, the non-exceedance probability is $u=1-1/T$. A donor record is normalized by its sample mean. In one dimension, for distributions with finite second moments, the order-two Wasserstein barycenter has quantile $q(u)=\sum_i w_i q_i(u)$. A finite set of positive quantiles alone does not establish a finite second moment. HW uses a single regional fit and does not require the transport criterion. The GEV, GNO, PE3 order breaks exact ties in family selection.

The growth factor $q$ is dimensionless. A design discharge is $\widehat{Q}_T=\widehat{\mu}_{\mathrm{target}}\,q(1-1/T)$, where the index flood $\widehat{\mu}_{\mathrm{target}}$ is an independent prediction of mean annual maximum discharge. The examples return growth factors only.

## Synthetic error decomposition

Let $q_*$ denote the true target growth factor, $q_P$ the estimate using the known donor distributions and $\hat q$ the estimate from their finite records. All three refer to the same target and return period. The population fit still uses the estimator's family-selection rule.

$$
a=100(q_P-q_*)/q_*,\qquad b=100(\hat q-q_P)/q_*.
$$

The total relative error in percent is $a+b$. Its mean square comprises transfer $E[a^2]$, estimation $E[b^2]$ and the cross term $2E[ab]$. The follow-up separates the estimation term into squared estimation bias and sampling variance at each target before aggregation. For example, the components of the OT-SR minus HW contrast in block C at 1,000 years are in `output/paper/figure_3.csv`.

| Component | Change in squared percentage points |
|---|---:|
| Transfer | +6.303 |
| Squared estimation bias | −9.044 |
| Sampling variance | −32.878 |
| Cross term | −1.982 |
| Total MSE | −37.600 |

Values are rounded separately. The fall in sampling variance more than offsets the rise in transfer error in this comparison. Figure 3 uses a paired mask. Figure 4 follows HW → OT-A → OT-B → OT-SR on one common four-method mask, so its three steps add to the overall contrast on that mask.

### Weighting and precision

Each configuration contributes equally to a block mean. Within each primary configuration, mean loss is averaged over networks with positive coverage before taking the square root for RMSE. The follow-up instead pools retained target–replicate pairs within a configuration. Thus a mean of configuration RMSEs differs in general from the square root of the mean of their MSEs. The [archived tables](precomputed/README.md) preserve the masks, denominators and Monte Carlo standard errors.

Each network has 20 sites. A target is held out in turn, with the other 19 serving as equally weighted donors. For production, configuration index $i$ in the original design and replicate $r$ determine seed $240000000+5000(i-1)+r$. The R random number settings are Mersenne-Twister, Inversion and Rejection. Only the primary smoke test adds 2,000,000 to the seed.

Production uses blocks of 100 networks. The primary allocation starts at 1,000 per configuration. The follow-up starts with the corresponding primary counts. Extension checks precision at increments of 1,000 and stops at the precision criterion or 5,000 networks. For the monitored RMSE contrasts, the target Monte Carlo standard error is at most 0.05 percentage points through 100 years and 0.10 at 500 and 1,000 years, with at least 1,000 contributing networks. The primary comparison is HW versus OT-SR. The follow-up monitors eligible pairs of operational methods and pointwise pairs involving the uncapped diagnostic. A configuration at the cap can still miss its precision target.

In the archived runs, 236,000 of the 489,000 follow-up networks were shared with the 329,000 primary networks. The remaining 253,000 were additional. The shared networks allow paired comparisons. The two experiments do not provide independent replications.

## Rio Grande do Sul

Scenario I predicts 25 external targets using 65 historical donors. Scenario II holds out each of 90 stations in turn. HW-R uses historical donors from the target's region. W0 weights by record length. W1 also multiplies each weight by $\exp(-2d/L)$, where $d$ is distance to the target and $L$ is the median pairwise distance in the donor pool. Distances use `sf` with `s2` on geographic coordinates. All weights are normalized.

Regional regressions of log index flood on log drainage area use the historical stations, excluding the target when applicable. Predictions are exponentiated directly. A regional scale is available for 17 external targets in scenario I and 82 targets in scenario II. The other eight still contribute to dimensionless comparisons.

### Scoring and interpretation

The continuous ranked probability score (CRPS) measures agreement with observed annual maxima. Smaller scores are better. The shape score divides observations by the target's observed mean for verification only. The dimensional score uses the predicted index flood for normalization and multiplies the resulting score by this scale. For quadrature with 2,048 and 8,192 points, the accepted absolute difference is at most $10^{-6}+10^{-4}|s_{\mathrm{fine}}|$ before rescaling.

Table 3 uses available scores and omits score summaries where only one prediction was eligible. Table S5a compares scenarios on paired external targets. Table S5b compares controls on common targets within a weighting rule. Figure 5 plots the median of $|100(q_2/q_1-1)|$ across the 90 stations in scenario II. Its CSV retains the signed median separately. The observed records cannot establish which estimator is most accurate for the true 1,000-year quantile.

### Probability of nonpositive flow

The diagnostic $P_0$ measures the probability assigned to nonpositive flow. The regional script preserves the original inversion and reports `numerical_failure` with a missing probability if the search fails. Missing probabilities must not be read as zeros. A separate check of finite bracketing intervals verified 228 archived OT-S roots. Of those, 52 predictions met the eligibility criteria. Recovery of the diagnostic did not change the second-moment criterion, growth factors or scores. The scripts here do not rerun that separate correction or apply it to synthetic results.

### Reading missing values

Read each missing value with the corresponding status. An absent estimate, an unavailable scale and a numerical integration failure have different consequences.

| Field or status | Interpretation |
|---|---|
| `fit_failed`, `W2_inadmissible`, `invalid_return_quantiles` | Respectively, a failed fit, a transport fit without finite second moments or a failed positivity and finiteness check. Use the eligibility flag when selecting estimates. |
| `no_index_flood` | No predicted discharge scale is available. A shape score can still exist. |
| `crps_not_converged`, `crps_numerical_failure` | The two numerical grids disagree beyond tolerance or the calculation failed. The score is withheld. |
| `pzero_status` | `support`, `cdf` and `root` identify the evaluation method. Treat `lower_bound` and `upper_bound` as one-sided bounds. A failed inversion alone does not invalidate an eligible growth curve. |
