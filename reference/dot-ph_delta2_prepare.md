# Internal helper: .ph_delta2_prepare

Build the sample-level presence bitset (with the values of its set bits
for probabilities and counts) and the index vectors that map samples to
subjects, timepoints and group levels.

## Usage

``` r
.ph_delta2_prepare(
  x,
  group_cols,
  value_col = "exist",
  value_type = "auto",
  time_col = NULL,
  subject_col = "subject_id",
  sample_col = "sample_id",
  extra_cols = NULL
)
```

## Arguments

- x:

  A `phip_data` object or a data frame in long format with columns
  `sample_id`, `subject_id`, `peptide_id`, `value_col`, `group_cols`
  and, if given, `time_col`.

- group_cols:

  Character vector of grouping columns.

- value_col:

  Name of the value column: 0/1 presence, probabilities in \[0, 1\],
  non-negative counts or neglogp. Default `"exist"`.

- value_type:

  `"auto"` (read from the values), `"binary"`, `"probability"`,
  `"count"` or `"neglogp"`; see
  [`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md).

- time_col:

  Optional name of the timepoint column. If `NULL`, every sample gets
  the single timepoint level 1.

- subject_col, sample_col:

  Names of the subject and sample ID columns; they are returned as
  `subject_id` and `sample_id`.

- extra_cols:

  Further sample-level columns (e.g. propensity covariates) to carry
  into `samples_meta`; each must have one value per sample.

## Value

A list with

- `samples_order`: sample IDs ordered by
  `(subject_id, time, sample_id)`; the bitset rows.

- `sample_subject`: 1-based index into `subjects_order`, per sample.

- `sample_time`: 1-based index into `time_levels`, per sample.

- `sample_group`: named list (one entry per `group_cols` element) of
  1-based indices into `group_levels[[gc]]`, per sample.

- `subject_group`: named list as `sample_group`, per subject; `NA` where
  the group value varies within the subject (e.g. a timepoint column).

- `subject_n`: number of samples per subject.

- `subjects_order`, `time_levels`, `group_levels`: the level vectors the
  indices above point into.

- `samples_meta`: one row per sample in `samples_order`, with
  `sample_id`, `subject_id`, `time_col`, `group_cols` and `extra_cols`.

- `peptides_order`: peptide IDs with at least one nonzero value; the
  bitset columns.

- `bitset_raw`, `bitset_m`, `bitset_words`: packed 64-bit bitset of the
  nonzero values, `bitset_m` peptide columns with `bitset_words` words
  each, as returned by `build_bitset_unpaired()`.

- `value_type`: the type given, or with `"auto"` the type read from the
  values: `"binary"` (every nonzero value is 1), `"probability"` (all in
  \\(0, 1\]\\) or `"count"` (any above 1).

- `values`, `value_offsets`: for every type but `"binary"`, the values
  of the set bits, column after column in row order, and the offset of
  each column in `values` (`bitset_m + 1` entries); `NULL` for 0/1.
