# Internal helper: .ph_delta2_forest_tbl

One term of a `delta2_result` in the shape of
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)'s
result table for
[`forestplot()`](https://polymerase3.github.io/phiper/reference/forestplot.md).

## Usage

``` r
.ph_delta2_forest_tbl(
  x,
  term = c("group", "time", "interaction", "pairwise"),
  group_col = NULL,
  group_pair_values = NULL
)
```

## Arguments

- x:

  A `delta2_result`.

- term:

  `"group"`, `"time"`, `"interaction"` or `"pairwise"`. The three terms
  must have one degree of freedom (two levels or scores): an omnibus `T`
  is a sum of squares and has no sign to plot.

- group_col:

  The group column; may be `NULL` when there is one.

- group_pair_values:

  For `term = "pairwise"`, the pair `c(group1, group2)`; may be `NULL`
  when there is one pair.

## Value

The results table (`rank`, `feature`, `group1`, `group2`, `design`,
`T_obs`, `p_perm`, `T_obs_stand`, `Z_from_p`, plus `n_peptides_used`
and, for pairs, `p_maxT`), with attribute `labels`: the default left and
right arrow labels.
