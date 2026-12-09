# crtmle 1.0.0: first release

First public release. The package was previously developed as `TwoStageTMLE`.
See the README for an overview of the functions.

## Not in this version

* `ic_contrast()` compares fits on the same clusters only; it stops for fits on
  different clusters (e.g. two countries). Such contrasts are planned for a later
  version.

## Changes from TwoStageTMLE (development versions)

For existing users of the development versions:

| Old (`TwoStageTMLE`, development versions) | New (`crtmle` 1.0) |
|---|---|
| `stage2_tmle(goal = "RD" / "aRR" / "OR")` | `effect = "difference" / "ratio" / "odds_ratio"` (default still the ratio) |
| `target = "clust" / "indv"` | `level = "cluster" / "individual"` (also in `add_weights()`) |
| `do_data_adapt = TRUE` | `aps = TRUE` |
| `q_adj`, `q_form`; `g_adj`, `g_form` | `outcome_adj`, `outcome_form`; `pscore_adj`, `pscore_form` |
| `cand_q_adj`, `cand_q_form`, `cand_g_adj`, `cand_g_form`, `cand_adj()` | with `aps = TRUE`, `outcome_adj` / `pscore_adj` list the covariates and `outcome_form` / `pscore_form` the algorithms; `cand_adj()` is internal |
| `do_cv_variance = TRUE` | always with `aps = TRUE` (`cv_*` columns) |
| `unadjusted = TRUE` (shortcut) | removed: `outcome_adj = "U"`, `targeting = FALSE` |
| `remove_pscore` | removed (internal, for the 2021 replication only) |
| `psi`; output `bias`, `cover`, `reject` | removed (compute them from `est`, `ci_lo`, `ci_hi`, `pval`) |
| `target = "pre.post"` (internal) | removed |
| `nIndv` column | `n_indv`; needed only for cluster-level data at the individual level |
| `alpha` and `U` columns required | computed / added if missing |
| `add_weights()` on individual-level data at the individual level: `alpha = J / N` | `alpha = 1` (the old weights scaled the arm means by J / N) |
| `ic_contrast()` on Stage 2 fits: both rows | the fit's own effect (one row); single-stage fits unchanged |
| `ic_contrast()`: t with n - 2 df | the fits' df |
| `stage2_tmle(targeting = FALSE)` warning | removed; the influence-curve mean check instead |
| `sim_crt()`, `sim_crt_mediated()` | `sim_crt_mean()`, `sim_crt_ratio()` |
| `sim_crt_truth()`, `sim_crt_mediated_truth()` | internal (used by `sim_study_balzer2023()`, `sim_study_nakato2026()`) |
