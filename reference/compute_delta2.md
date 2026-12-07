# Sample-level Global Shift in Peptide Prevalence: Group, Time and Interaction

Tests, within each `(rank, feature, group_col)` stratum, whether peptide
prevalence differs between groups of subjects (**group** term), changes
over timepoints within subjects (**time** term), or changes differently
over time between groups (**interaction**). Unlike
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md),
every sample is its own row: a subject's samples are never collapsed, so
the number of samples per subject does not act as a hidden covariate.

## Usage

``` r
compute_delta2(
  x,
  rank_cols,
  group_cols,
  value_col = "exist",
  value_type = c("auto", "binary", "probability", "count", "neglogp"),
  subject_col = "subject_id",
  sample_col = "sample_id",
  time_col = NULL,
  group_type = c("auto", "binary", "multi"),
  time_type = c("auto", "none", "binary", "multi"),
  group_scores = NULL,
  time_scores = NULL,
  test_terms = "auto",
  pairwise = TRUE,
  propensity_formula = NULL,
  time_propensity_formula = NULL,
  n_ps_strata = NULL,
  trim_propensity = NULL,
  n_swap_steps = NULL,
  rho = "pooled",
  rho_by_stratum = FALSE,
  min_samples_per_subject = 1L,
  B_permutations = 2000L,
  weight_mode = c("n_eff_sqrt", "equal", "se_invvar"),
  standardize = c("none", "two_pass"),
  aggregate_stat = c("stouffer", "maxmean", "af"),
  perm_method = c("mid_p", "standard"),
  strat_bins = c(0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5),
  winsor_z = 4,
  min_m_eff = 0,
  rank_feature_keep = NULL,
  peptide_library = NULL,
  return_peptides = TRUE,
  log = FALSE,
  log_file = "compute_delta2.log"
)
```

## Arguments

- x:

  A `phip_data` object or a data frame in long format with the subject,
  sample, peptide, presence, group and time columns.

- rank_cols:

  Character vector of rank columns (e.g. `"peptide_id"`, `"species"`).
  Non-`"peptide_id"` ranks are joined from a peptide library as in
  [`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md).

- group_cols:

  Character vector of between-subject grouping columns; each is tested
  separately.

- value_col:

  Name of the value column: 0/1 presence, probabilities in \[0, 1\],
  non-negative counts or neglogp (see Details). Default `"exist"`.

- value_type:

  `"auto"` (read from the values, see Details), `"binary"`,
  `"probability"`, `"count"` or `"neglogp"`. `"binary"` needs every
  nonzero value to be 1 and `"probability"` all values in \[0, 1\].

- subject_col, sample_col:

  Names of the subject and sample ID columns.

- time_col:

  Optional timepoint column. `NULL` tests the group term only.

- group_type, time_type:

  `"auto"` (see Details), `"binary"`, `"multi"`; `time_type` also takes
  `"none"`.

- group_scores, time_scores:

  Optional numeric scores of ordered levels (named by level), turning
  the omnibus term into a 1-df linear trend. `group_scores` may be a
  list named by `group_cols`.

- test_terms:

  `"auto"` (every term the design supports) or a subset of
  `c("group", "time", "interaction")`.

- pairwise:

  Logical; add the pairwise group tests (`$pairwise`).

- propensity_formula:

  Optional one-sided formula of subject-level covariates for the group
  labels, e.g. `~ splines::ns(age, 3) + sex`.

- time_propensity_formula:

  Optional one-sided formula of sample-level covariates for the
  within-subject time coins.

- n_ps_strata:

  Optional number of quantile strata of the fitted propensity (two
  groups only).

- trim_propensity:

  Optional `c(lo, hi)`: drop subjects whose propensity falls outside.
  Off by default.

- n_swap_steps:

  Steps of the swap chain per draw; default `5 * N`.

- rho:

  Intraclass correlation weighting subject means in the group term:
  `"pooled"` (estimated once per `group_col` from all peptides), `"one"`
  (equal weight per subject), `"zero"` (equal weight per sample) or a
  number in `[0, 1]`.

- rho_by_stratum:

  Logical; with `rho = "pooled"`, estimate it within each `strat_bins`
  prevalence stratum instead of globally. Off by default: on the example
  data the per-stratum estimates differ (they rise with prevalence), but
  whether that gains power is not yet established.

- min_samples_per_subject:

  Subjects with fewer samples are dropped.

- B_permutations:

  Number of permutation draws (at least 100).

- weight_mode:

  One of `c("n_eff_sqrt", "equal", "se_invvar")`: the log-odds, arcsine
  and prevalence-difference scales (see Details).

- standardize:

  `"none"` or `"two_pass"` (see Details).

- aggregate_stat:

  One of `c("stouffer", "maxmean", "af")`.

- perm_method:

  One of `c("mid_p", "standard")`, as in
  [`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md).

- strat_bins:

  Pooled-prevalence cutpoints, or `0` for no strata.

- winsor_z:

  Winsorisation threshold of per-peptide values.

- min_m_eff:

  Minimum effective number of peptides for a stratum to be tested.

- rank_feature_keep:

  Optional named list restricting features per rank.

- peptide_library:

  Optional peptide library with the rank columns.

- return_peptides:

  Logical; add the per-peptide prevalence table (`$peptides`) that
  [`deltaplot()`](https://polymerase3.github.io/phiper/reference/deltaplot.md)
  and
  [`ecdf_plot()`](https://polymerase3.github.io/phiper/reference/ecdf_plot.md)
  draw from.

- log:

  Logical; log progress.

- log_file:

  Log file when `log = TRUE`.

## Value

An object of class `delta2_result`: a list with

- `terms`: one row per `(rank, feature, group_col)` with `design`
  (`"between"`, `"within"` or `"mixed"`), `n_subjects`,
  `n_samples_used`, `n_peptides_used`, `m_eff`, `rho_hat`, `n_overlap`,
  and per term (suffix `_group`, `_time`, `_interaction`): `df`, `T`,
  `T_null_mean`, `T_null_sd`, `T_stand`, `p`, `Z_from_p`, `b` (draws
  with a larger `|T|`), `E` (list-column, the pooled profile),
  `max_delta`, `max_delta_adj`, `frac_delta_pos`, `frac_delta_pos_w`.
  Columns of a term that is never tested are omitted.

- `pairwise`: one row per `(rank, feature, group_col, group1, group2)`
  with `T_obs`, `p_perm`, `p_maxT`, `max_delta`, `max_delta_adj`,
  `frac_delta_pos`, `frac_delta_pos_w` (empty without pairwise tests).

- `peptides` (with `return_peptides = TRUE`): one row per
  `(group_col, peptide_id, factor, level)`, with `factor` `"group"` or
  `"time"`, the `prevalence` at that level (group: mean over subjects of
  their share of positive samples; time: share of positive samples; with
  probabilities or counts the same means of the values),
  `prevalence_adj` (group levels inverse-propensity weighted as for
  `max_delta_adj`; time levels as `prevalence`) and `n` (subjects or
  samples at the level). Peptides are those of the strata tested.

- `meta`: the call, `value_col`, `value_type` (`"binary"`,
  `"probability"`, `"count"` or `"neglogp"`), `B_permutations`,
  `standardize`, and per `group_col` the design, the propensity and
  time-propensity diagnostics, the dropout diagnostics, the sampler used
  and `rho_hat` (per stratum with `rho_by_stratum = TRUE`).

## Details

**Values.** `value_col` holds 0/1 presence, the probability that a
peptide is a hit in a sample, counts (e.g. CPM from
[`add_cpm()`](https://polymerase3.github.io/phiper/reference/add_cpm.md))
or enrichment scores \\-\log\_{10} p\\ (`neglogp`).
`value_type = "auto"` reads the type from the values (every nonzero
value 1: presence; all in \\(0, 1\]\\: probabilities; any above 1:
counts); `neglogp` is never read from the values and needs
`value_type = "neglogp"`. With probabilities every quantity below takes
the probability in place of the 0/1 value: a subject's positivity is the
mean probability over its samples, the pooled prevalence (strata,
`se_invvar` weights) is the mean probability, the `n_eff_sqrt` weight is
the square root of the expected number of positive samples, and the
effect sizes and `$peptides` are differences and means of probabilities.
The statistics keep their exact permutation moments, which use the
values' sums of squares.

With counts the same quantities are means: the group term and the pairs
test the difference in mean count (e.g. mean CPM) between levels, and
`$peptides` and the effect sizes are mean counts and their differences.
Counts are skewed and their spread grows with the mean, so the group
term and the pairs are studentised per draw by each level's own sum of
squared residuals (a heteroscedasticity-consistent variance) instead of
the pooled permutation variance; the p-values stay permutation p-values.
The time and interaction terms already use per-subject and per-group
variances and are unchanged. Peptides are pooled with equal weights and
without prevalence strata (`weight_mode = "equal"`, `strat_bins = 0`,
`rho_by_stratum = FALSE`, with a warning when other values were given).

With `value_type = "neglogp"` the values are \\-\log\_{10}\\ enrichment
p-values, e.g. `neglogp` of the ZIGP normalisation, and are tested as
counts are: means of neglogp, the same studentised group term and pairs,
and the same pooling. A peptide missing from a sample (e.g. below the
cut-off of a file that lists only peptides with neglogp of at least 2)
counts as 0. An infinite neglogp (p = 0 under the fitted null, e.g.
where its parameters leave no mass in the tail) is set to the largest
finite neglogp of its sample (of the data if the sample has none), with
a message.

**Per-peptide statistic.** Each term is a score statistic standardised
by its exact permutation moments:

- *group*: each subject contributes its mean positivity minus the
  weighted mean over subjects, times its weight \\w_i = n_i / (1 +
  (n_i - 1)\rho)\\ (`rho` below); group labels are resampled across
  subjects with the group sizes fixed. Centring at the weighted mean
  keeps unequal sample counts from shifting every peptide together. With
  one sample per subject and two groups this is
  `compute_delta(stat_mode = "score")` up to the constant factor
  \\\sqrt{(N-1)/N}\\.

- *time*: each subject's deviations from its own mean (the fixed-effects
  "within" estimator), with timepoints reshuffled inside each subject.
  With two complete timepoints this is the McNemar z; with `T` it is
  Cochran's Q. Subjects with one sample contribute nothing.

- *interaction*: the within-subject deviations, residualised against the
  pooled time main effect, compared across group labels and standardised
  by a Welch-type variance (one residual variance per group, shaped by
  each subject's visits, and accounting for the estimated time effect),
  recomputed for every draw. The interaction's null is about mean
  changes, so this keeps it calibrated when groups differ in turnover or
  visit patterns. A timepoint with no samples in some group leaves the
  interaction there not estimable; the test stays valid but is
  conservative, and a warning names the gap. Known limitation: when
  groups miss visits at random and positivity also changes over time,
  the interaction can run mildly liberal (about 0.066 at a nominal 0.05
  in the package validation, `inst/validation`).

A term with one degree of freedom (two levels, or `group_scores` /
`time_scores` for a linear trend) gives a signed z per peptide; an
omnibus term (more levels) gives a vector whose squared length is the
term's quadratic form.

**Pooling.** Per-peptide values are winsorised at `winsor_z` and pooled
per component as in
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)
(`weight_mode`, `aggregate_stat`, strata of pooled prevalence from
`strat_bins`) into the profile `E`. The term statistic is `T = E` for
one degree of freedom (signed, like
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)'s
`T_obs`) and `T = sum(E^2)` otherwise; p-values compare `|T|` with its
permutation null. `n_eff_sqrt` weights by the square root of a peptide's
positive samples in the contrast; `se_invvar` by \\1/\sqrt{p_0(1 -
p_0)}\\ of its pooled prevalence.

**Weights choose the effect scale.** A peptide's z is roughly its
prevalence difference divided by \\\sqrt{p(1 - p)}\\, so the weights
decide which common effect the pooled statistic is most powerful for:
`equal` for a common shift on the arcsine-square-root scale,
`n_eff_sqrt` (the default) for a common log odds ratio (\\\sqrt{n p}
\approx \sqrt{n p (1 - p)}\\ for rare peptides), and `se_invvar` for a
common prevalence difference. Within a `strat_bins` stratum prevalences
are alike, so the weights matter mostly across strata; with the default
strata every non-empty stratum counts equally, and `strat_bins = 0` lets
the weights act across the whole prevalence range. See
[`vignette("delta2-analysis")`](https://polymerase3.github.io/phiper/articles/delta2-analysis.md).

**Standardisation.** The per-peptide z of the group term has mean 0 and
SD 1 under uniform relabelling, but not exactly under propensity draws,
the swap chain or the within-subject coins, and a peptide whose null is
off-centre moves the pooled statistic in every draw. With
`standardize = "two_pass"` a first pass over the draws records each
peptide's mean and SD of every component (over the observed labels and
the `B_permutations` draws, so the observed labelling stays exchangeable
with the draws), and a second pass replays the same draws and pools the
standardised values (winsorised after standardising). This holds for any
sampler, at twice the cost and \\O(m)\\ extra memory. Under uniform
relabelling it changes the group term little; the gain is with a
propensity model.

**Resampling.** The group term, the interaction and the pairwise tests
share one set of `B_permutations` subject relabellings per `group_col`:
a uniform split of the subjects with the observed group sizes, or, with
`propensity_formula`, draws from the conditional law of the labels given
the covariates (rejection sampling for two groups, the pairwise-swap
chain of Berrett et al. 2020 for more). With `propensity_formula` the
group term and the pairwise tests are also adjusted for its covariates:
the subject means are residualised on them by weighted least squares
before the groups are compared (the score test for group in a model with
the covariates). The draws make the p-value valid; the adjustment keeps
the statistic from being dominated by the covariates, without which the
test is conservative and loses its power. The time term uses
within-subject relabellings: a coin per two-sample subject (biased by
`time_propensity_formula`) or a uniform permutation of the subject's
timepoints. The draws depend only on seeds taken from R's RNG, so a
given [`set.seed()`](https://rdrr.io/r/base/Random.html) gives the same
results on every platform.

**Type inference** (`"auto"`): two levels are binary; more levels of a
factor or character column are multi; a numeric column is multi with at
most 10 distinct values and otherwise an error, since continuous group
and time columns are not supported yet. A `group_col` must be constant
within subject; a column that varies within subject belongs in
`time_col`.

**Pairwise tests and max-T.** With `pairwise = TRUE` every pair of group
levels gets the binary group statistic, computed from the same subject
relabellings. `p_perm` is the pair's own permutation p-value; `p_maxT`
compares the pair's `|T|` with the maximum over all pairs in each draw,
which controls the family-wise error over pairs. Its null is "no group
differs": a claim about one pair while another group truly differs needs
that pair's own null.

**Effect sizes.** `max_delta_*` is the largest absolute per-peptide
effect: the difference in subject-mean prevalence between the top and
bottom (scored) group for the group term, the within-subject change
between the extreme timepoints for the time term, and the difference of
those changes between groups for the interaction; for omnibus terms, the
largest range across levels (and the `frac_delta_pos_*` columns are
`NA`). The `_adj` version weights subjects by their inverse propensity
(Hajek-normalised within group), so it is adjusted for the covariates in
`propensity_formula`; without a propensity model it equals the raw one.
The time term's effect is a within-subject estimate and is not
re-weighted.

## See also

[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md);
[`forestplot()`](https://polymerase3.github.io/phiper/reference/forestplot.md),
[`deltaplot()`](https://polymerase3.github.io/phiper/reference/deltaplot.md)
and
[`ecdf_plot()`](https://polymerase3.github.io/phiper/reference/ecdf_plot.md)
take a `delta2_result` directly.

## Examples

``` r
set.seed(1)
n <- 40
samples <- data.frame(
  sample_id = c(paste0("s", 1:n, "_T1"), paste0("s", 1:n, "_T2")),
  subject_id = rep(paste0("s", 1:n), 2),
  timepoint = rep(c("T1", "T2"), each = n),
  group = rep(rep(c("ctrl", "case"), each = n / 2), 2)
)
x <- merge(samples, data.frame(peptide_id = paste0("p", 1:20)))
x$exist <- rbinom(nrow(x), 1, 0.3)

res <- compute_delta2(
  x,
  rank_cols = "peptide_id", group_cols = "group",
  time_col = "timepoint", rank_feature_keep = list(peptide_id = "p1"),
  B_permutations = 200L
)
res
#> <delta2_result>
#>   1 stratum row(s) x 1 group_col(s); B = 200
#>   terms: group, time, interaction
#>     group       smallest p = 0.823 (peptide_id / p1 / group)
#>     time        smallest p = 0.828 (peptide_id / p1 / group)
#>     interaction smallest p = 0.195 (peptide_id / p1 / group)
#>   pairwise: 1 row(s); smallest p_maxT = 0.823
#>   rho_hat: group = 0.037
res$terms
#> # A tibble: 1 × 49
#>   rank  feature group_col design n_subjects n_samples_used n_peptides_used m_eff
#>   <chr> <chr>   <chr>     <chr>       <int>          <int>           <int> <dbl>
#> 1 pept… p1      group     mixed          40             80               1     1
#> # ℹ 41 more variables: rho_hat <dbl>, n_overlap <int>, df_group <int>,
#> #   T_group <dbl>, T_null_mean_group <dbl>, T_null_sd_group <dbl>,
#> #   T_stand_group <dbl>, p_group <dbl>, Z_from_p_group <dbl>, b_group <int>,
#> #   E_group <list>, max_delta_group <dbl>, max_delta_adj_group <dbl>,
#> #   frac_delta_pos_group <dbl>, frac_delta_pos_w_group <dbl>, df_time <int>,
#> #   T_time <dbl>, T_null_mean_time <dbl>, T_null_sd_time <dbl>,
#> #   T_stand_time <dbl>, p_time <dbl>, Z_from_p_time <dbl>, b_time <int>, …
```
