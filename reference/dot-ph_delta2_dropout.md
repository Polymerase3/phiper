# Internal helper: .ph_delta2_dropout

Dropout diagnostics for one contrast: distribution of samples per
subject, and its association with group and with breadth (mean positives
per sample). Warns when either association exceeds `warn_cor` in
absolute value.

## Usage

``` r
.ph_delta2_dropout(n_i, group_code, subject_hits, warn_cor = 0.3)
```

## Arguments

- n_i:

  Samples per subject.

- group_code:

  Group level per subject.

- subject_hits:

  Total positives per subject.
