# crtmle

`crtmle` implements Targeted Machine Learning Estimation (TMLE) for estimation
and inference in randomized trials. 

* The focus is cluster randomized trials (CRTs), where strategies are
randomized to groups (e.g. communities or health facilities). The main approach
is Two-Stage TMLE, which was developed to minimize missing data bias and
maximize power in CRTs (Balzer et al. *Biostats*, 2023). In Stage 1, a TMLE is
fit within each cluster separately to adjust for differential
missingness/censoring at the individual-level. In Stage 2, another TMLE is fit
with Adaptive Pre-specification to flexibly select the cluster-level adjustment
approach that optimizes precision, while preserving Type-I error control. The
package also includes a more conventional single-stage TMLE, which pools across
clusters and individuals to simultaneously account for missing/censored
outcomes at individual-level and evaluate the effect of the cluster-level
intervention.

* TMLE with Adaptive Pre-specification (Stage 2) is also applicable to individually randomized trials. See, for example, Balzer et al. *Biometrics*, 2024 and Balzer et al. *Clin Trials*, 2026.

`citation("crtmle")` gives the references for the package and relevant
publications.

## Installation

```r
# from GitHub
# install.packages("remotes")
remotes::install_github("LauraBalzer/crtmle")

# from CRAN, once it is there
install.packages("crtmle")
```

## Quick start

```r
library(crtmle)

# One simulated pair-matched CRT with J=30 clusters of size {100, 150, 200}
# and where the individual-level endpoint is subject to missingness
set.seed(1)
d <- sim_crt_mean(J = 30, n = c(100, 150, 200))

# Stage 1: within each cluster, a TMLE of the mean outcome that adjusts for
# differential missingness on Y by individual baseline covariates: X1, X2 and the post-baseline M
s1 <- stage1_mean(d, "Y", adj_covars = c("X1", "X2", "M"),
                  clust_cov = c("X1.c", "X2.c"))
s1$Y <- s1$est

# Stage 2: cluster-level TMLE of the additive effect (difference), with Adaptive
# Pre-specification choosing among no adjustment, X1.c and X2.c
# using working GLMs for the outcome regression & known propensity score
stage2_tmle(s1, effect = "difference", break_match = FALSE, aps = TRUE,
            outcome_adj = c("X1.c", "X2.c"), pscore_adj = c("X1.c", "X2.c"))
```

For details, see `vignette("two-stage-intro")`, `vignette("two-stage-ratio")`
and `vignette("reproduce-paper")`.

## Two-Stage TMLE

### Stage 1: generate endpoints in each cluster

* `stage1_mean()` estimates a mean endpoint in each cluster with a TMLE that adjusts
  for differential missingness/censoring at individual-level.
* `stage1_ratio()` estimates a ratio-type endpoint in each cluster by applying TMLE
  twice, once for the numerator and once for the denominator. These endpoints
  correspond to Counterfactual Strata Effects and arise when the focus population
  is subject to missingness and/or impacted by the trial arm. See vignette("two-stage-ratio").
* `stage1_apply()` maps any user-specified estimator for Stage 1 over the clusters and
  returns the cluster table that Stage 2 uses. See vignette("two-stage-ratio").

### Stage 2: generate effectiveness estimates

* `stage2_tmle()` estimates the effect on the relative scale (`effect = "ratio"`, the
  default), on the difference scale (`"difference"`) or odds ratio scale
  (`"odds_ratio"`), at the cluster-level or the individual-level (`level`), and for
  the sample or population (`sample_effect = TRUE`, the default).
* Estimation and inference can break/preserve the matching used for randomization
  (`break_match`, as applicable), incorporating targeting (`targeting = TRUE`, the
  default) and use Adaptive Pre-specification (APS; `aps = TRUE`).
* The adjustment set and working regression models for the expected outcome and
  known propensity score (`outcome_adj` / `outcome_form` and `pscore_adj` /
  `pscore_form`) can be user specified. Options for working regression models for
  the expected outcome and propensity score are `"glm"`, `"step"`,
  `"step.interaction"`, `"lasso"` (needs glmnet) and `"mars"` (needs earth). If
  using APS then list the candidates, and the candidate estimators are built
  internally. With APS the inference from the cross-validated variance is also
  returned (`cv_*`).
* `targeting = FALSE` switches the TMLE targeting step off (uses the initial plug-in
  estimator; the propensity-score arguments are then ignored).
* The unadjusted estimator is `outcome_adj = "U"` with `targeting = FALSE`.
* Individual-level data are accepted (with the inference respecting the cluster `id`).
* The weights `alpha` allow for targeting individual- or cluster-level effects
  regardless of the level of the data (Benitez et al. 2023). Supplied weights must
  sum to the number of clusters (to the number of rows for individual-level data
  at the individual level). When the data have no `alpha` column, weights are
  computed with `add_weights()`.
* When the degrees of freedom `df` (the number of clusters - 2, or the number of
  pairs - 1 when keeping the matches, `break_match = FALSE`) are at most 40,
  inference uses a t-distribution with `df` degrees of freedom. For larger CRTs,
  the normal distribution is used.
* Results print as a short summary (estimate, CI, p-value, df, the adjustment
  APS selected); they are still one-row data.tables.
* `as_stage2_list()` and `flatten_stage2()` collect results across effects,
  endpoints and subgroups.

## Single-stage TMLE with clustering by `id`

* `single_stage_tmle()` estimates arm-specific means, the additive effect and the
  relative effect.
* `single_stage_mean()` estimates, by arm, a mean endpoint adjusting for
  differential missingness/censoring at the individual-level, as in `stage1_mean()`.
  `single_stage_ratio()` estimates, by arm, a ratio of two means (a numerator and a
  denominator outcome), as `stage1_ratio()`. The Delta method is applied for
  inference based on the arm-specific estimates.
* Estimates are from individual-level data and the `ltmle` package; for non-binary
  outcomes, for which `ltmle` reports no relative effect, the relative effect is the
  ratio of the two original-scale means.
* Inference for every outcome type is computed from the influence curves of
  the two means on the original scale (the relative effect by the delta method on
  the log scale), with a t-distribution with n - 2 degrees of freedom (n =
  clusters with an id, otherwise observations), whatever n.

## Effect Heterogeneity

* `ic_contrast()` compares two fits (e.g. two subgroup estimates) from their
  estimates and influence curves, accounting for clustering. It takes
  `stage2_tmle(return_ic = TRUE)`, `single_stage_tmle()`,
  `single_stage_ratio(return_ic = TRUE)` and `single_stage_mean(return_ic = TRUE)`
  fits. The two fits' influence curves are matched by cluster id, so the ids must
  be the true cluster ids (not renumbered within each subgroup). Fits on different
  sets of clusters are not supported in this version (crtmle 1.0.0).

## Warnings

* The functions that form ratios (`stage2_tmle()`, `single_stage_tmle()`,
  `ic_contrast()`, `stage1_ratio()`) warn when a denominator is (near) zero:
  below 1e-6 times max(1, |numerator|).

## Simulation

* `sim_crt_mean()` simulates one trial from the simulation of Balzer et al. (2023)
  with a mean-type endpoint subject to missingness impacted by baseline and
  post-baseline covariates.
* `sim_crt_ratio()` simulates one trial from the simulation of Nakato et al.
  (2026) with a ratio-type endpoint of prevention uptake among persons with HIV
  risk (subject to missingness). Adapted, with permission, from code by Joy Zora
  Nakato: <https://github.com/jznakato/multi-level-mediation-missingness>.
* `sim_study_balzer2023()` and `sim_study_nakato2026()` run the two papers'
  simulation studies and return the bias, SE / SD and coverage of each
  estimator (a few replications by default; the full number is an argument).

## Simulated datasets

The simulated datasets of the Nakato et al. (2026) simulation study, at the
paper's settings (50 clusters of about 200 people; 1,000 trials with an effect
and 1,000 under the null), are archived on Zenodo, [doi:10.5281/zenodo.24989584](https://doi.org/10.5281/zenodo.24989584),
with their true values, a manifest giving the seed and checksum of each
dataset, and the code that produced and checks them. They are the datasets used
for the paper, and they can be regenerated with `sim_crt_ratio()` and the seeds
in the manifest. 

## Funding

This work was supported, in part, by the National Institutes of Health under award: R01MH140685. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health.

## Disclosures

`Claude` was used repackage and validate code written by Balzer and Schwab from the following repos. `Claude` was also used to generate initial documentation, the vignettes, checks, and other objects for the package. All AI-assisted code was manually reviewed, debugged, and validated:
* https://github.com/LauraBalzer/TwoStageTMLE
* https://github.com/LauraBalzer/search_sapphire_hiv_endpts

## Key References

* Balzer L.B., van der Laan M., Petersen M., SEARCH Consortium (2016).
  Adaptive pre-specification in randomized trials with and without
  pair-matching. *Statistics in Medicine* 35(10):4528-4545. <https://doi.org/10.1002/sim.7023>
* Balzer L.B., van der Laan M., Ayieko J., Kamya M., Chamie G., Schwab J.,
  Havlir D.V., Petersen M.L. (2023). Two-Stage TMLE to reduce bias and improve
  efficiency in cluster randomized trials. *Biostatistics* 24(2):502-517.
  <https://doi.org/10.1093/biostatistics/kxab043>
* Benitez A, Petersen ML, van der Laan MJ, Santos N, Butrick E, Walker D, Ghosh R, Otieno P, Waiswa P, Balzer LB. Defining and estimating effects in cluster randomized trials: A methods comparison (2023). *Statistics in Medicine* 42(19):3443-3466. <https://doi.org/10.1002/sim.9813>
* Lendle S.D., Schwab J., Petersen M.L., van der Laan M.J. (2017). ltmle: An R
  Package Implementing Targeted Minimum Loss-Based Estimation for Longitudinal
  Data. *Journal of Statistical Software* 81(1):1-21.
  <https://doi.org/10.18637/jss.v081.i01>
* Nakato J.Z., Litunya J., Beesiga B., Kabami J., Ayieko J., Kamya M.R.,
  Chamie G., Balzer L.B. (2026). A Causal Framework for Evaluating the Total
  Effect of Strategies Aiming to Expand Screening and to Improve Outcomes.
  *Statistics in Medicine* 45(15-17):e70648. <https://doi.org/10.1002/sim.70648>

## License

GPL-3.
