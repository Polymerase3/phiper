# Sample-level Delta Analysis with compute_delta2()

## Overview

[`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
tests whether peptide prevalence shifts, pooled over the peptides of a
feature (a species, a protein, or a single peptide), along three axes of
a longitudinal design:

| term | question | resampled |
|----|----|----|
| **group** | do groups of subjects differ? | group labels across subjects |
| **time** | does prevalence change over timepoints within subjects? | timepoints within each subject |
| **interaction** | does the change over time differ between groups? | group labels, on within-subject changes |

It differs from
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)
(see
[`vignette("delta-analysis")`](https://polymerase3.github.io/phiper/articles/delta-analysis.md))
in one structural way: **every sample is its own row**.
[`compute_delta()`](https://polymerase3.github.io/phiper/reference/compute_delta.md)
collapses a subject’s samples into one row (a peptide is “present” if
any sample is positive), so a subject with more samples gets more
chances to look positive.
[`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
never collapses: subjects enter the group term through their mean
positivity, weighted by how much independent information their samples
carry, and repeat samples feed the time and interaction terms.

This vignette covers:

1.  a first run and how to read the result,
2.  **choosing the effect scale** with `weight_mode`,
3.  **adjusting for confounders** with a propensity model, and reading
    its diagnostics,
4.  the `standardize = "two_pass"` safety net,
5.  plotting a `delta2_result` with
    [`forestplot()`](https://polymerase3.github.io/phiper/reference/forestplot.md),
    [`deltaplot()`](https://polymerase3.github.io/phiper/reference/deltaplot.md)
    and
    [`ecdf_plot()`](https://polymerase3.github.io/phiper/reference/ecdf_plot.md).

``` r

library(phiper)
```

------------------------------------------------------------------------

## Simulated data

We simulate 160 subjects in two groups, each sampled at two timepoints,
with about 15% missing the second visit. 400 peptides belong to 20
species. Three things are built in:

- **age confounds the group**: older subjects are more often cases, and
  older subjects are more often positive for every peptide;
- **species `sp01`-`sp03`** are truly more prevalent in cases (a common
  log odds ratio of 1);
- **species `sp04`** rises from T1 to T2 in everyone, and **`sp05`**
  rises in cases only (an interaction).

Positivity is persistent within subject-peptide pairs (a random effect),
as in real repeat samples.

``` r

set.seed(2024)
n_sub <- 160
n_pep <- 400

subjects <- data.frame(
  subject_id = sprintf("S%03d", seq_len(n_sub)),
  age        = round(rnorm(n_sub, 50, 10))
)
subjects$group <- factor(
  ifelse(runif(n_sub) < plogis(0.08 * (subjects$age - 50)), "case", "ctrl"),
  levels = c("ctrl", "case")
)

samples <- merge(subjects, data.frame(timepoint = c("T1", "T2")))
samples <- samples[!(samples$timepoint == "T2" & runif(nrow(samples)) < 0.15), ]
samples$sample_id <- paste(samples$subject_id, samples$timepoint, sep = "_")

library_tbl <- data.frame(
  peptide_id = sprintf("pep%03d", seq_len(n_pep)),
  species    = sprintf("sp%02d", rep(seq_len(20), each = n_pep / 20))
)
base_logit <- qlogis(rbeta(n_pep, 0.6, 6) + 0.005)

x <- merge(samples, library_tbl)
j <- match(x$peptide_id, library_tbl$peptide_id)
i <- match(x$subject_id, subjects$subject_id)
u <- matrix(rnorm(n_sub * n_pep, sd = 1.2), n_sub, n_pep) # subject x peptide
sp <- library_tbl$species[j]
case <- x$group == "case"
t2 <- x$timepoint == "T2"
eta <- base_logit[j] + u[cbind(i, j)] + 0.04 * (x$age - 50) +
  1.0 * (sp %in% c("sp01", "sp02", "sp03") & case) +
  0.8 * (sp == "sp04" & t2) +
  1.2 * (sp == "sp05" & case & t2)
x$exist <- rbinom(nrow(x), 1, plogis(eta))

dim(x)
#> [1] 115600      8
table(subjects$group)
#> 
#> ctrl case 
#>   98   62
```

Making `group` a factor with `ctrl` first makes `case` the second level,
so a positive statistic means “more in cases”. The input is a long table
with one row per sample and peptide (a `phip_data` object works too).
[`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
needs the subject, sample, peptide and presence columns, the group
column(s), and optionally a time column.

------------------------------------------------------------------------

## A first run

``` r

set.seed(1)
res <- compute_delta2(
  x,
  rank_cols       = "species",
  group_cols      = "group",
  time_col        = "timepoint",
  peptide_library = library_tbl,
  B_permutations  = 1000L
)
res
#> <delta2_result>
#>   20 stratum row(s) x 1 group_col(s); B = 1000
#>   terms: group, time, interaction
#>     group       smallest p = 0.0005 (species / sp01 / group)
#>     time        smallest p = 0.0005 (species / sp04 / group)
#>     interaction smallest p = 0.0005 (species / sp05 / group)
#>   pairwise: 20 row(s); smallest p_maxT = 0.0005
#>   rho_hat: group = 0.195
```

The result is a list. `$terms` has one row per
`(rank, feature, group_col)` and a block of columns per term, suffixed
`_group`, `_time` and `_interaction`:

``` r

tt <- res$terms
tt[, c(
  "feature", "design", "n_subjects", "n_samples_used",
  "T_group", "p_group", "T_time", "p_time",
  "T_interaction", "p_interaction"
)] |>
  head(8)
#> # A tibble: 8 × 10
#>   feature design n_subjects n_samples_used T_group p_group  T_time p_time
#>   <chr>   <chr>       <int>          <int>   <dbl>   <dbl>   <dbl>  <dbl>
#> 1 sp01    mixed         160            289   5.43   0.0005  0.145  0.745 
#> 2 sp02    mixed         160            289   6.34   0.0005  0.436  0.342 
#> 3 sp03    mixed         160            289   3.72   0.0005  0.796  0.047 
#> 4 sp04    mixed         160            289   1.29   0.016   3.79   0.0005
#> 5 sp05    mixed         160            289   3.74   0.0005  1.98   0.0005
#> 6 sp06    mixed         160            289   0.212  0.641  -0.185  0.661 
#> 7 sp07    mixed         160            289   1.61   0.005   0.0575 0.891 
#> 8 sp08    mixed         160            289   1.34   0.019   0.221  0.622 
#> # ℹ 2 more variables: T_interaction <dbl>, p_interaction <dbl>
```

The three built-in effects are found: `sp01`-`sp03` in the group term,
`sp04` in the time term and `sp05` in the interaction. But the group
term also flags species with no group effect at all, because age raises
positivity in cases. We fix that below.

Per term the columns are:

- `T`: the pooled statistic. For a term with one degree of freedom (two
  levels, or a scored trend) it is a signed z-like value; for an omnibus
  term it is a sum of squares.
- `p`: the permutation p-value (mid-p by default), and `Z_from_p` its
  signed normal quantile. `T_null_mean`, `T_null_sd`, `T_stand` describe
  the null.
- `E`: the pooled profile, one component per level of an omnibus term.
- `max_delta`: the largest per-peptide effect (group: difference in
  subject-mean prevalence; time: within-subject change; interaction:
  difference of changes), with `max_delta_adj` its propensity-adjusted
  version and `frac_delta_pos` the share of peptides with a positive
  effect.

`$pairwise` holds the pairwise group tests (with max-T p-values over
pairs), `$peptides` the per-peptide prevalences the plots use, and
`$meta` the diagnostics shown in the sections below.

### rho: weighting repeat samples

In the group term a subject contributes its mean positivity with weight
\\w_i = n_i / (1 + (n_i - 1)\rho)\\, where \\n_i\\ is its number of
samples and \\\rho\\ the within-subject correlation of positivity. With
\\\rho = 1\\ a subject’s repeat samples are copies (equal weight per
subject); with \\\rho = 0\\ they are independent (equal weight per
sample). The default `rho = "pooled"` estimates it from all peptides:

``` r

res$meta$rho_hat
#>     group 
#> 0.1945105
```

------------------------------------------------------------------------

## Choosing the effect scale: `weight_mode`

A feature’s statistic pools many peptides, and the peptide weights
decide which kind of common effect it is most powerful for. Each
peptide’s z is roughly its prevalence difference divided by its null
standard deviation:

\\z_j \approx \frac{\delta_j \sqrt{n}}{\sqrt{p_j (1 - p_j)}}.\\

The most powerful weighted Stouffer sum weights each peptide by its
expected z. If the shift is the same for every peptide **on some
scale**, that expected z, and so the right weight, follows from the
scale:

| `weight_mode` | weight | best when the common effect is | because |
|----|----|----|----|
| `"equal"` | \\1\\ | a shift in \\\arcsin\sqrt{p}\\ | \\\delta_j \approx 2\Delta\sqrt{p_j(1-p_j)}\\, so \\z_j\\ is the same for all peptides |
| `"n_eff_sqrt"` (default) | \\\sqrt{\text{positives}\_j} \propto \sqrt{p_j}\\ | a log odds ratio | \\\delta_j \approx \beta\\ p_j(1-p_j)\\, so \\z_j \propto \sqrt{p_j(1-p_j)} \approx \sqrt{p_j}\\ for rare peptides |
| `"se_invvar"` | \\1/\sqrt{p_j(1-p_j)}\\ | a prevalence difference | \\\delta_j = \delta\\, so \\z_j \propto 1/\sqrt{p_j(1-p_j)}\\ |

**This is how you choose the effect scale.** Ask which statement you
want to test: “the odds of reactivity are higher” (`n_eff_sqrt`), “a
fixed share more of the subjects react to each peptide” (`se_invvar`),
or the variance-stabilised middle ground (`equal`). The test stays valid
with any choice; the weights only move power between kinds of
alternatives.

The three weights differ most at low prevalence, where most PhIP-seq
peptides sit:

``` r

p <- seq(0.005, 0.6, length.out = 200)
w <- data.frame(
  prevalence = rep(p, 3),
  weight_mode = rep(c("equal", "n_eff_sqrt", "se_invvar"), each = length(p)),
  weight = c(rep(1, length(p)), sqrt(p), 1 / sqrt(p * (1 - p)))
)
# scale each curve to its value at p = 0.1, to compare shapes
w$relative <- w$weight / ave(
  ifelse(abs(w$prevalence - 0.1) < 0.002, w$weight, NA), w$weight_mode,
  FUN = function(v) mean(v, na.rm = TRUE)
)
ggplot2::ggplot(w, ggplot2::aes(prevalence, relative, colour = weight_mode)) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::scale_y_log10() +
  ggplot2::labs(x = "pooled prevalence", y = "weight relative to p = 0.1") +
  theme_phip()
```

![](delta2-analysis_files/figure-html/weight-curves-1.png)

`n_eff_sqrt` trusts common peptides most, `se_invvar` rare ones.

### Seeing the scale at work

Each of three features below has 200 peptides that share one effect, on
a different scale: a log odds ratio of 0.35, a prevalence difference of
0.03, and an arcsine shift of 0.045. Subjects have one sample each and
there is no confounding. `T_stand` puts the three weightings on a common
footing (each standardised by its own null):

``` r

set.seed(1)
n <- 300
m <- 200
p <- rbeta(3 * m, 0.6, 6) + 0.003
effect_scale <- rep(c("log_odds", "difference", "arcsine"), each = m)
p_case <- ifelse(
  effect_scale == "log_odds", plogis(qlogis(p) + 0.35),
  ifelse(effect_scale == "difference", pmin(p + 0.03, 1),
    sin(pmin(asin(sqrt(p)) + 0.045, pi / 2))^2
  )
)
case <- rep(c(FALSE, TRUE), n / 2)
y <- sapply(seq_along(p), function(j) {
  rbinom(n, 1, ifelse(case, p_case[j], p[j]))
})
x_scale <- data.frame(
  subject_id = rep(sprintf("s%03d", 1:n), 3 * m),
  peptide_id = rep(sprintf("q%04d", seq_along(p)), each = n),
  group      = factor(rep(ifelse(case, "case", "ctrl"), 3 * m),
    levels = c("ctrl", "case")
  ),
  exist      = as.vector(y)
)
x_scale$sample_id <- x_scale$subject_id
lib_scale <- data.frame(
  peptide_id = sprintf("q%04d", seq_along(p)), effect_scale = effect_scale
)

fit_scale <- function(wm, strat_bins) {
  set.seed(1)
  r <- compute_delta2(x_scale,
    rank_cols = "effect_scale", group_cols = "group",
    peptide_library = lib_scale, weight_mode = wm, strat_bins = strat_bins,
    pairwise = FALSE, B_permutations = 500L, return_peptides = FALSE
  )$terms
  stats::setNames(r$T_stand_group, r$feature)[
    c("arcsine", "log_odds", "difference")
  ]
}
modes <- c("equal", "n_eff_sqrt", "se_invvar")
round(sapply(modes, fit_scale, strat_bins = 0), 2)
#>            equal n_eff_sqrt se_invvar
#> arcsine     8.66       7.72      7.72
#> log_odds   10.10      10.35      7.68
#> difference 10.69       8.87     10.81
```

Each feature’s statistic is largest under the weight that matches its
effect scale (the diagonal). The test is valid under every weighting;
the weights only decide where its power goes. The differences are
modest, and with fewer peptides per feature noise can hide them.

### Weights and prevalence strata

The run above set `strat_bins = 0`. By default, peptides are first split
into strata of pooled prevalence (`strat_bins`), a Stouffer sum is
formed within each stratum, and the strata are averaged with **equal**
weight. Within a stratum prevalences are similar, so the three
weightings barely differ there:

``` r

round(sapply(modes, fit_scale,
  strat_bins = c(0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.50)
), 2)
#>            equal n_eff_sqrt se_invvar
#> arcsine     8.45       8.43      8.41
#> log_odds    9.45       9.39      9.46
#> difference  9.57       9.52      9.55
```

With the default strata the effect scale is set mostly by the equal
weighting of strata, and `weight_mode` is a within-stratum refinement.
To choose the effect scale with `weight_mode`, set `strat_bins = 0`;
keep the strata when you would rather give each prevalence band an equal
say.

------------------------------------------------------------------------

## Confounding: propensity models

In the first run the group term flagged species without a group effect,
because cases are older and age raises positivity. A permutation test
that shuffles group labels uniformly assumes nothing links the labels to
the outcome except the group itself. `propensity_formula` replaces that
by the conditional law of the labels given covariates: labellings are
drawn with the observed group sizes, each subject keeping its own
propensity of being a case (rejection sampling for two groups, a
pairwise swap chain for more). The group term (and the pairwise tests)
is also adjusted for the same covariates: the subject means are
residualised on them by weighted least squares before the groups are
compared, the score test for group in a model with the covariates. The
draws make the p-value valid; the adjustment keeps the statistic from
being dominated by the covariates. Covariates in the formula are
subject-level and may use splines, e.g. `~ splines::ns(age, 3) + sex`.

``` r

set.seed(1)
adj <- compute_delta2(
  x,
  rank_cols          = "species",
  group_cols         = "group",
  time_col           = "timepoint",
  peptide_library    = library_tbl,
  propensity_formula = ~age,
  B_permutations     = 1000L
)
data.frame(
  feature = tt$feature,
  p_uniform = signif(tt$p_group, 2),
  p_propensity = signif(adj$terms$p_group, 2),
  max_delta = round(tt$max_delta_group, 3),
  max_delta_adj = round(adj$terms$max_delta_adj_group, 3)
) |>
  head(8)
#>   feature p_uniform p_propensity max_delta max_delta_adj
#> 1    sp01    0.0005       0.0005     0.234         0.234
#> 2    sp02    0.0005       0.0005     0.355         0.338
#> 3    sp03    0.0005       0.0005     0.368         0.256
#> 4    sp04    0.0160       0.5100     0.179         0.143
#> 5    sp05    0.0005       0.0005     0.158         0.205
#> 6    sp06    0.6400       0.2700     0.195         0.195
#> 7    sp07    0.0050       0.7000     0.102         0.138
#> 8    sp08    0.0190       0.8900     0.194         0.100
```

With the propensity draws the null species lose their small p-values,
while `sp01`-`sp03` keep theirs. `max_delta_adj` is the
inverse-propensity weighted (Hajek) version of the effect size, adjusted
for age.

The time and interaction terms are within-subject, so a subject-level
confounder cancels out of them; their within-subject draws have their
own optional model, `time_propensity_formula`, on sample-level
covariates (e.g. storage time or batch), which biases the coin that
swaps a subject’s two timepoints.

### Propensity diagnostics

Every run records the fitted model’s behaviour in `$meta$group_cols`:

``` r

m <- adj$meta$group_cols$group
m$propensity
#> # A tibble: 1 × 7
#>       n n_overlap  min_p max_p pseudo_r2 n_params n_trimmed
#>   <int>     <int>  <dbl> <dbl>     <dbl>    <int>     <int>
#> 1   160       158 0.0245 0.859     0.130        1         0
m$sampler
#> $method
#> [1] "rejection"
#> 
#> $accept_rate
#> [1] NA
```

- `n_overlap` counts subjects with a propensity in (0.05, 0.95), and
  `min_p` / `max_p` give its range. A subject with a propensity near 0
  or 1 is almost never relabelled, so it contributes almost nothing to
  the test. A warning is raised when fewer than 80% of subjects overlap.
- `pseudo_r2` is McFadden’s R-squared of the propensity model and
  `n_params` its number of slopes. A model that predicts the group very
  well (or has many parameters per subject of the smallest group) pins
  propensities near 0 or 1 and costs power;
  [`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
  warns about it.
- `sampler$method` is `"uniform"` without a model, `"rejection"` for two
  groups, or `"swap"` for more groups (or when rejection sampling fails,
  which signals poor overlap); `accept_rate` is the swap chain’s
  acceptance rate.
- `n_trimmed` counts subjects dropped by `trim_propensity`, which is off
  by default.

Two options help when overlap is poor:

- `n_ps_strata = 5` replaces each fitted propensity by the observed
  group share in its quantile stratum, which is coarser but more robust
  to model misspecification (two groups only).
- `trim_propensity = c(0.05, 0.95)` drops subjects outside the range.
  This changes the population the test is about, so report it.

The dropout diagnostics check the time and interaction terms’ assumption
that missed visits are unrelated to the outcome:

``` r

m$dropout
#> $n_dist
#> n_i
#>   1   2 
#>  31 129 
#> 
#> $cor_group
#> [1] 0.0004057377
#> 
#> $cor_breadth
#> [1] -0.06865747
```

`cor_group` is the association of samples per subject with group, and
`cor_breadth` with each subject’s overall positivity. Either above 0.3
in absolute value raises a warning.

------------------------------------------------------------------------

## The safety net: `standardize = "two_pass"`

Each peptide’s z is standardised by its exact permutation moments under
uniform relabelling, where it has mean 0 and SD 1. Under propensity
draws, the swap chain or biased time coins this no longer holds exactly:
a peptide whose positivity tracks a covariate can be off-centre, and
narrower or wider than 1, in every draw, even after the covariate
adjustment above. The test stays valid (the observed labelling is
compared with draws from the same law), but peptides on different scales
are pooled unevenly, which costs power.

`standardize = "two_pass"` removes that. A first pass over the draws
records each peptide’s mean and SD of every component, over the observed
labelling and the `B_permutations` draws. A second pass replays the same
draws and pools the standardised values. Every peptide then has mean 0
and SD 1 under the actual null, for any sampler and any term. It costs
twice the permutation time and memory proportional to the number of
peptides.

With one peptide per feature, each feature’s null is that peptide’s own:

``` r

fit_std <- function(std) {
  set.seed(1)
  compute_delta2(
    x,
    rank_cols          = "peptide_id",
    group_cols         = "group",
    propensity_formula = ~age,
    rank_feature_keep  = list(peptide_id = library_tbl$peptide_id[1:60]),
    B_permutations     = 1000L,
    standardize        = std,
    return_peptides    = FALSE
  )$terms
}
one_pass <- fit_std("none")
two_pass <- fit_std("two_pass")
# |null mean| and null SD of each single-peptide statistic
summary(abs(one_pass$T_null_mean_group))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.00053 0.02715 0.06903 0.07783 0.11129 0.24801
summary(one_pass$T_null_sd_group)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.8488  0.9145  0.9386  0.9336  0.9584  0.9971
summary(abs(two_pass$T_null_mean_group))
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> 0.0001281 0.0010626 0.0019546 0.0020364 0.0028062 0.0048249
summary(two_pass$T_null_sd_group)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.9888  0.9965  0.9986  0.9978  0.9999  1.0005
```

Without `two_pass` the peptides’ nulls are somewhat off-centre and
narrower than 1. With it every null is centred and has unit SD, so all
peptides enter the pooled statistic on the same footing. It matters most
for features with many peptides, under a propensity model or time coins,
and when the peptides track the covariates.

------------------------------------------------------------------------

## Beyond 0/1: probabilities and counts

`value_col` may hold, instead of 0/1 presence, the probability that a
peptide is a hit, or counts. The type is read from the values (every
nonzero value 1: presence; all in (0, 1\]: probabilities; any above 1:
counts) and reported in `$meta$value_type`.

- **Probabilities** take the place of the 0/1 values everywhere: the
  prevalences become expected prevalences, and the statistics are those
  of the 0/1 case.
- **Counts** are tested on their mean: the group term and the pairs
  compare the mean count between levels. Counts are skewed and their
  spread grows with the mean, so these two are studentised by each
  level’s own variance instead of one pooled variance; the p-values are
  still permutation p-values. The time and interaction terms are
  unchanged. Peptides are pooled with equal weights and without
  prevalence strata.

Test counts per million, so that sequencing depth does not drive the
result:
[`add_cpm()`](https://polymerase3.github.io/phiper/reference/add_cpm.md)
divides each count by its sample’s total. Call it on the full data,
before any filtering, so that the totals are the samples’ library sizes.

We add read counts to the simulated data: hits get about 200 reads and
non-hits a few, scaled by each sample’s sequencing depth, and in cases
the hits of `sp06` get three times as many reads: a change in intensity
with no change in prevalence.

``` r

depth <- setNames(runif(nrow(samples), 0.5, 2), samples$sample_id)
sp06_case_hit <- x$exist == 1 & x$group == "case" &
  x$peptide_id %in% library_tbl$peptide_id[library_tbl$species == "sp06"]
mu <- ifelse(x$exist == 1, 200, 2) * depth[x$sample_id] *
  ifelse(sp06_case_hit, 3, 1)
x$counts_hit <- rnbinom(nrow(x), size = 2, mu = mu)
x <- add_cpm(x)
summary(x$cpm)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#>      0.00     62.51    165.14   2500.00    383.52 137635.83
```

``` r

set.seed(1)
res_cpm <- compute_delta2(
  x,
  rank_cols          = "species",
  group_cols         = "group",
  value_col          = "cpm",
  peptide_library    = library_tbl,
  propensity_formula = ~age,
  B_permutations     = 500L
)
res_cpm$meta$value_type
#> [1] "count"
tc <- res_cpm$terms
data.frame(
  feature = tc$feature,
  T_cpm = round(tc$T_group, 2),
  p_cpm = tc$p_group,
  p_presence = adj$terms$p_group[match(tc$feature, adj$terms$feature)]
)
#>    feature T_cpm p_cpm p_presence
#> 1     sp01  3.61 0.001     0.0005
#> 2     sp02  6.56 0.001     0.0005
#> 3     sp03  4.60 0.001     0.0005
#> 4     sp04 -2.23 0.010     0.5140
#> 5     sp05  1.90 0.032     0.0005
#> 6     sp06  3.92 0.002     0.2690
#> 7     sp07 -2.04 0.052     0.6990
#> 8     sp08 -3.29 0.001     0.8860
#> 9     sp09 -1.17 0.210     0.1620
#> 10    sp10 -2.66 0.010     0.5300
#> 11    sp11 -1.91 0.040     0.6530
#> 12    sp12  0.63 0.474     0.0120
#> 13    sp13 -2.83 0.002     0.1830
#> 14    sp14 -0.73 0.384     0.6370
#> 15    sp15 -3.34 0.001     0.1440
#> 16    sp16 -2.34 0.018     0.9080
#> 17    sp17 -2.14 0.016     0.3170
#> 18    sp18 -2.16 0.020     0.3450
#> 19    sp19 -3.39 0.004     0.7460
#> 20    sp20 -0.52 0.590     0.7600
```

`sp06` is found by its counts although its prevalence does not change
(`p_presence` is the propensity-adjusted 0/1 run above), and
`sp01`-`sp03` and `sp05` by the higher mean CPM that their higher
prevalence brings.

Most species without any effect come out *lower* in cases, some of them
significantly. That is not a flaw of the test but a property of CPM: it
is a share of each sample’s reads, so the reads that the responding
species gain in cases are lost by every other peptide. Here a quarter of
the library responds, which shifts the rest visibly; with few responding
peptides in a large library the shift is small, but strong responses can
take a large share of a sample’s reads. Read a negative count shift
together with the other species before calling it a loss.

`max_delta_group` is now a difference in mean CPM. The prevalence
plotters show a count result as mean CPM on log axes:

``` r

deltaplot(res_cpm, point_size = 1)
#> [13:23:15] INFO  Preparing delta prevalence plot.
```

![](delta2-analysis_files/figure-html/counts-plot-1.png)

### Enrichment scores: `neglogp`

The normalisation that calls the hits also scores every peptide:
`neglogp` is \\-\log\_{10}\\ of its p-value under the sample’s own
background model (ZIGP). It measures how strong a response is, and since
each sample’s background is fitted to that sample, it is less affected
than CPM by the reads that other peptides take. Its values look like
counts, so the type is never read from them and has to be given:

``` r

res_nlp <- compute_delta2(
  x,
  rank_cols       = "species",
  group_cols      = "group",
  value_col       = "neglogp",
  value_type      = "neglogp",
  peptide_library = library_tbl
)
```

neglogp is tested as counts are: means, the group term and the pairs
studentised by each level’s own variance, equal weights and no
prevalence strata. A peptide missing from a sample counts as 0,
e.g. below the cut-off of files that list only peptides with neglogp of
at least 2. An infinite neglogp (a p-value of 0 under the fitted
background) is set to the largest finite neglogp of its sample.

------------------------------------------------------------------------

## Plotting a `delta2_result`

The delta plotters accept a `delta2_result` directly. `term` picks what
to plot, and `group_col` picks the group column when there are several.

### Forest plot of a term

[`forestplot()`](https://polymerase3.github.io/phiper/reference/forestplot.md)
shows the most extreme features of a rank, ranked by the term’s signed
statistic. The arrow labels default to the term’s levels:

``` r

forestplot(adj,
  rank_of_interest = "species", term = "group",
  n_neg_each = 5, n_pos_each = 5, use_diverging_colors = TRUE
)$plot
```

![](delta2-analysis_files/figure-html/forest-1.png)

Terms with one degree of freedom have a sign and can be plotted
(`"group"`, `"time"`, `"interaction"`). An omnibus term (three or more
levels) is a sum of squares; plot its pairs with `term = "pairwise"` and
`group_pair_values = c(g1, g2)`, or test a scored trend (`group_scores`)
instead.

``` r

forestplot(adj,
  rank_of_interest = "species", term = "interaction",
  n_neg_each = 5, n_pos_each = 5
)$plot
```

![](delta2-analysis_files/figure-html/forest-time-1.png)

### Per-peptide prevalence

[`deltaplot()`](https://polymerase3.github.io/phiper/reference/deltaplot.md)
and
[`ecdf_plot()`](https://polymerase3.github.io/phiper/reference/ecdf_plot.md)
read the `$peptides` table. Group levels use each subject’s share of
positive samples, averaged over subjects, so subjects with more samples
do not count more. `adjusted = TRUE` uses the inverse-propensity
weighted prevalences:

``` r

deltaplot(adj, adjusted = TRUE, point_size = 1)
#> [13:23:17] INFO  Preparing delta prevalence plot.
```

![](delta2-analysis_files/figure-html/deltaplot-1.png)

``` r

deltaplot(adj, term = "time", point_size = 1)
#> [13:23:18] INFO  Preparing delta prevalence plot.
```

![](delta2-analysis_files/figure-html/deltaplot-time-1.png)

``` r

ecdf_plot(adj, adjusted = TRUE)
```

![](delta2-analysis_files/figure-html/ecdf-1.png)

The interactive versions
([`forestplot_interactive()`](https://polymerase3.github.io/phiper/reference/forestplot_interactive.md),
[`deltaplot_interactive()`](https://polymerase3.github.io/phiper/reference/deltaplot_interactive.md),
[`ecdf_plot_interactive()`](https://polymerase3.github.io/phiper/reference/ecdf_plot_interactive.md))
take the same arguments.

------------------------------------------------------------------------

## Session info

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] phiper_0.8.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] utf8_1.2.6         sass_0.5.0         future_1.83.0      generics_0.1.4    
#>  [5] tidyr_1.3.2        lattice_0.23-1     listenv_1.1.0      digest_0.6.39     
#>  [9] magrittr_2.0.5     evaluate_1.0.5     grid_4.6.2         RColorBrewer_1.1-3
#> [13] fastmap_1.2.0      Matrix_1.7-6       jsonlite_2.0.0     DBI_1.4.0         
#> [17] mgcv_1.9-4         purrr_1.2.2        scales_1.4.0       codetools_0.2-20  
#> [21] textshaping_1.1.0  jquerylib_0.1.4    cli_3.6.6          rlang_1.3.0       
#> [25] chk_0.11.0         phiperio_0.6.4     parallelly_1.50.0  splines_4.6.2     
#> [29] withr_3.0.3        cachem_1.1.0       yaml_2.3.12        otel_0.3.0        
#> [33] tools_4.6.2        parallel_4.6.2     dplyr_1.2.1        ggplot2_4.0.5     
#> [37] globals_0.20.0     vctrs_0.7.3        R6_2.6.1           lifecycle_1.0.5   
#> [41] fs_2.1.0           htmlwidgets_1.6.4  ragg_1.5.2         pkgconfig_2.0.3   
#> [45] desc_1.4.3         pkgdown_2.2.1      RcppParallel_6.2.1 pillar_1.11.1     
#> [49] bslib_0.12.0       gtable_0.3.6       glue_1.8.1         Rcpp_1.1.2        
#> [53] systemfonts_1.3.5  xfun_0.63          tibble_3.3.1       tidyselect_1.2.1  
#> [57] knitr_1.52         farver_2.1.2       nlme_3.1-171       htmltools_0.5.9   
#> [61] labeling_0.4.3     rmarkdown_2.32     compiler_4.6.2     S7_1.0.1
```
