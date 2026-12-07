# Internal helper: .ph_delta2_time_propensity

Biased coins for the within-subject time draw: a conditional logistic
model on the within-subject covariate difference of each subject with
two samples at two timepoints.

## Usage

``` r
.ph_delta2_time_propensity(
  samples_meta,
  sample_subject,
  time_code,
  time_propensity_formula = NULL
)
```

## Arguments

- samples_meta:

  Data frame with one row per sample and the covariates in
  `time_propensity_formula`.

- sample_subject, time_code:

  Per sample: subject index and timepoint.

- time_propensity_formula:

  One-sided formula on sample-level covariates; `NULL` gives fair coins.

## Value

`list(keep_prob, diagnostics)`: `keep_prob` per subject is the
probability of the observed orientation (`NA` for subjects the coin does
not apply to, or when there is no formula).
