# Internal helper: .ph_delta2_prev_tbl

Per-peptide prevalence of a `delta2_result` in the shape of
[`compute_pop()`](https://polymerase3.github.io/phiper/reference/compute_pop.md)'s
table: one row per peptide and pair of levels, with `prop1` / `prop2`
the prevalences at `group1` / `group2`.

## Usage

``` r
.ph_delta2_prev_tbl(
  x,
  term = c("group", "time"),
  group_col = NULL,
  adjusted = FALSE
)
```

## Arguments

- x:

  A `delta2_result` with `$peptides`.

- term:

  `"group"` (levels of the group column) or `"time"` (timepoints).

- group_col:

  The group column; may be `NULL` when there is one.

- adjusted:

  Logical; use `prevalence_adj` (inverse-propensity weighted group
  levels).

## Value

A tibble with `feature`, `peptide_id`, `group1`, `group2`, `prop1`,
`prop2`, `n1`, `n2`, and the attributes `value_type` and `value_col` of
the result (counts and neglogp change the plotters' axes).
