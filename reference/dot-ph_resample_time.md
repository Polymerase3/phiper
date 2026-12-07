# Internal helper: .ph_resample_time

Draw `B` within-subject relabellings of the timepoints and their
`F[t][u]` masks.

## Usage

``` r
.ph_resample_time(
  sample_subject,
  time_code,
  n_time_levels,
  B,
  seed,
  keep_prob = NULL,
  sample_rows = seq_along(sample_subject),
  n_words = (max(sample_rows) + 63L)%/%64L,
  masks = TRUE
)
```

## Arguments

- sample_subject, time_code:

  Per sample: subject index and timepoint code `1..n_time_levels`.

- keep_prob:

  Optional per-subject probability of keeping the observed orientation
  of a two-sample subject (see
  [`.ph_delta2_time_propensity()`](https://polymerase3.github.io/phiper/reference/dot-ph_delta2_time_propensity.md));
  `NULL` or `NA` is a fair coin.

- sample_rows:

  Bitset rows of the samples (default: in order).

- n_words:

  Words per bitset column.

- masks:

  Whether to build the `F[t][u]` masks.

## Value

`list(time_code = n_samples x B, masks)`; `masks` holds `B` blocks of
`T * T` bitset columns, `F[t][u]` at column `(t - 1) * T + u`.
