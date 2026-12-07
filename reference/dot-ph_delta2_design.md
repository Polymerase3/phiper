# Internal helper: .ph_delta2_design

Code subjects and samples of one contrast for `cpp_delta2_score()` and
list the testable terms.

## Usage

``` r
.ph_delta2_design(
  subjects_meta,
  samples_meta,
  group_col,
  group_type = c("auto", "binary", "multi"),
  time_col = NULL,
  time_type = c("auto", "none", "binary", "multi"),
  group_scores = NULL,
  time_scores = NULL,
  min_samples_per_subject = 1L
)
```

## Arguments

- subjects_meta:

  Data frame with one row per subject: `subject_id` and `group_col`. Row
  order fixes the subject index used by `group_code`.

- samples_meta:

  Data frame with one row per sample: `sample_id`, `subject_id` and, if
  given, `time_col`. Row order fixes `time_code`.

- group_col:

  Name of the between-subject group column.

- group_type:

  `"auto"`, `"binary"` (exactly two levels) or `"multi"`. `"auto"`: two
  levels are binary; more levels of a factor or character column are
  multi; a numeric column is multi with at most 10 distinct values, and
  otherwise an error (continuous group and time columns are not
  supported yet).

- time_col:

  Optional name of the timepoint column.

- time_type:

  `"auto"`, `"none"`, `"binary"` or `"multi"`; `"auto"` follows the
  `group_type` rule and is `"none"` without a `time_col`.

- group_scores, time_scores:

  Optional numeric scores for ordered levels, either named by level or
  in level order. A scored factor is tested as a 1-df linear trend
  instead of an omnibus contrast.

- min_samples_per_subject:

  Subjects with fewer samples get an `NA` `group_code` and are left out
  of the contrast.

## Value

A list with `terms`, `group_code` (per subject), `time_code` (per
sample), `n_group_levels`, `n_time_levels`, `df` and `layer` (named per
term), plus `group_levels`, `time_levels` and the aligned `group_scores`
/ `time_scores` (`numeric(0)` for omnibus).
