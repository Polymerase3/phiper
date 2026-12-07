# Internal helper: .ph_delta2_propensity

Fit the group propensity model of one contrast and report overlap.

## Usage

``` r
.ph_delta2_propensity(
  subjects_meta,
  group_code,
  propensity_formula = NULL,
  n_ps_strata = NULL,
  trim_propensity = NULL,
  min_overlap = 0.8
)
```

## Arguments

- subjects_meta:

  Data frame with one row per subject and the covariates in
  `propensity_formula`.

- group_code:

  Group level per subject (`NA` = not in the contrast).

- propensity_formula:

  One-sided formula, e.g. `~ splines::ns(age, 3) + sex`. `NULL` means
  constant propensities.

- n_ps_strata:

  Optional number of quantile strata of the fitted propensity; each
  subject then gets its stratum's observed group share instead of its
  fitted value (two groups only).

- trim_propensity:

  Optional `c(lo, hi)`: subjects with a propensity outside it are
  dropped. Off by default; such subjects otherwise stay and contribute
  nothing.

- min_overlap:

  With a propensity model, warn when fewer than this share of subjects
  have every propensity in (0.05, 0.95).

## Value

`list(prob, keep, diagnostics)`: `prob` is `N x K` aligned to
`subjects_meta` (`NULL` for constant propensities), `keep` the subjects
left in the contrast, `diagnostics` a one-row tibble with `n`,
`n_overlap`, `min_p`, `max_p`, `pseudo_r2`, `n_params`, `n_trimmed`.
