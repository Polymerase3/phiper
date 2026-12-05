# Beta Diversity Analysis in PhIP-seq

## Overview

Beta diversity quantifies **between-sample** dissimilarity of antibody
reactivity profiles. In PhIP-seq, each sample is represented by a vector
of peptide presence/absence calls or continuous enrichment scores.
Comparing these vectors reveals how similar or different individual
immune repertoires are — and whether those differences are explained by
group membership, disease status, or timepoint.

This vignette walks through the complete beta diversity workflow in
**phiper**:

1.  Computing pairwise distances with
    [`compute_distance()`](https://polymerase3.github.io/phiper/reference/compute_distance.md)
2.  Unconstrained ordination (PCoA) with
    [`compute_pcoa()`](https://polymerase3.github.io/phiper/reference/compute_pcoa.md),
    [`plot_pcoa()`](https://polymerase3.github.io/phiper/reference/plot_pcoa.md),
    and
    [`plot_scree()`](https://polymerase3.github.io/phiper/reference/plot_scree.md)
3.  Feature–axis associations with
    [`compute_pcoa_feature_associations()`](https://polymerase3.github.io/phiper/reference/compute_pcoa_feature_associations.md)
4.  Constrained ordination (CAP / db-RDA) with
    [`compute_capscale()`](https://polymerase3.github.io/phiper/reference/compute_capscale.md)
    and
    [`plot_cap()`](https://polymerase3.github.io/phiper/reference/plot_cap.md)
5.  Permutation-based testing (PERMANOVA) with
    [`compute_permanova()`](https://polymerase3.github.io/phiper/reference/compute_permanova.md)
6.  Homogeneity of dispersion with
    [`compute_dispersion()`](https://polymerase3.github.io/phiper/reference/compute_dispersion.md)
    and
    [`plot_dispersion()`](https://polymerase3.github.io/phiper/reference/plot_dispersion.md)
7.  Non-linear embedding (t-SNE) with
    [`compute_tsne()`](https://polymerase3.github.io/phiper/reference/compute_tsne.md)
    and
    [`plot_tsne()`](https://polymerase3.github.io/phiper/reference/plot_tsne.md)

------------------------------------------------------------------------

## Setup

``` r

library(phiper)
library(dplyr)
```

Load the bundled example dataset. It contains two patient groups (`A`,
`B`) measured at two timepoints (`T1`, `T2`) across 1 000 simulated
peptides.

``` r

pd <- load_example_data()
#> [11:50:02] INFO  Constructing <phip_data> object
#>                  -> create_data()
#> [11:50:02] INFO  Fetching peptide metadata library via get_peptide_library()
#>                    - libraries: combined
#> [11:50:02] INFO  Retrieving peptide metadata into DuckDB cache
#>                  -> get_peptide_library(library = combined, force_refresh =
#>                     FALSE)
#> [11:50:02] INFO  Opened DuckDB connection
#>                    - cache dir:
#>                      /home/runner/.cache/R/phiperio/peptide_meta/phip_cache.duckdb
#>                    - tables: peptide_meta_combined
#> [11:50:02] OK    Using cached peptide_meta_combined (fast path)
#> [11:50:02] OK    Retrieving peptide metadata into DuckDB cache - done
#>                  -> elapsed: 0.055s
#> [11:50:02] OK    Peptide metadata acquired
#> [11:50:02] INFO  Validating <phip_data>
#>                  -> validate_phip_data()
#> [11:50:02] INFO  Checking structural requirements (shape & mandatory columns)
#> [11:50:02] INFO  Checking outcome family availability (exist / fold_change /
#>                  raw_counts)
#> [11:50:02] INFO  Checking collisions with reserved names
#>                    - subject_id, sample_id, timepoint, peptide_id, exist,
#>                      fold_change, counts_input, counts_hit
#> [11:50:02] INFO  Ensuring all columns are atomic (no list-cols)
#> [11:50:02] INFO  Checking key uniqueness
#> [11:50:02] INFO  Validating value ranges & types for outcomes
#> [11:50:02] INFO  Assessing sparsity (NA/zero prevalence vs threshold)
#>                    - warn threshold: 50%
#> [11:50:02] INFO  Checking peptide_id coverage against peptide_library
#> [11:50:02] INFO  Checking full grid completeness (peptide * sample)
#> [11:50:03] INFO  Counts table is not a full peptide * sample grid
#>                    - observed rows: 80000
#>                    - expected rows: 156000
#> [11:50:03] OK    Validating <phip_data> - done
#>                  -> elapsed: 0.428s
#> [11:50:03] OK    Constructing <phip_data> object - done
#>                  -> elapsed: 0.525s
pd
#> ── <phip_data> ───────────────────────────────────────────────────────────────── 
#> 
#> counts (first 5 rows): 
#> # A tibble: 5 × 9
#>   sample_id subject_id group timepoint peptide_id     exist counts_control
#>   <chr>     <chr>      <chr> <chr>     <chr>          <int>          <int>
#> 1 A_T1_1    A_1        A     T1        agilent_102300     0              7
#> 2 A_T1_1    A_1        A     T1        agilent_102431     0             25
#> 3 A_T1_1    A_1        A     T1        agilent_103785     0              4
#> 4 A_T1_1    A_1        A     T1        agilent_103792     0             35
#> 5 A_T1_1    A_1        A     T1        agilent_10384      0              0
#> # ℹ 2 more variables: counts_hits <int>, fold_change <dbl>
#> 
#> table size: 80,000 rows x 9 columns
#> 
#> peptide library preview (first 5 rows): 
#> # A tibble: 5 × 8
#>   peptide_id Fullname                    species genus family order class common
#>   <chr>      <chr>                       <chr>   <chr> <chr>  <chr> <chr> <chr> 
#> 1 agilent_1  Chromodomain-helicase-DNA-… Homo s… Homo  Homin… Prim… Mamm… Human 
#> 2 agilent_2  integral membrane protein   Mycoba… Myco… Mycob… Myco… Acti… NA    
#> 3 agilent_3  hypothetical protein (6/16… Mycoba… Myco… Mycob… Myco… Acti… NA    
#> 4 agilent_4  envelope protein (5/8) & a… Orthof… Orth… Flavi… Amar… Flas… JEV   
#> 5 agilent_5  Myosin-7 & beta-myosin hea… Homo s… Homo  Homin… Prim… Mamm… Human 
#> ... plus 40 more columns
#> 
#> library size: 357,190 rows x 48 columns
#> 
#> meta flags: 
#>   con:            <duckdb_connection>
#>   peptide_libraries: combined
#>   longitudinal:   TRUE
#>   exist:          TRUE
#>   fold_change:    TRUE
#>   raw_counts:     FALSE
#>   extra_cols:     group, counts_control, counts_hits
#>   peptide_con:    <duckdb_connection>
#>   materialise_table: TRUE
#>   finalizer_env:  <environment>
#>   full_cross:     FALSE
```

> **Note.** The example data are entirely simulated and have no
> biological meaning. They exist solely to demonstrate the API.

Extract a one-row-per-sample metadata table — you will need it to
annotate ordination plots later:

``` r

meta <- pd$data_long |>
  select(sample_id, subject_id, group, timepoint) |>
  distinct() |>
  collect()

glimpse(meta)
#> Rows: 80
#> Columns: 4
#> $ sample_id  <chr> "B_T2_1", "B_T1_13", "B_T2_17", "B_T1_7", "A_T1_1", "A_T1_1…
#> $ subject_id <chr> "B_1", "B_13", "B_17", "B_7", "A_1", "A_11", "A_14", "A_17"…
#> $ group      <chr> "B", "B", "B", "B", "A", "A", "A", "A", "A", "A", "A", "B",…
#> $ timepoint  <chr> "T2", "T1", "T2", "T1", "T1", "T1", "T1", "T2", "T2", "T1",…
```

------------------------------------------------------------------------

## Step 1 — Distance matrix

[`compute_distance()`](https://polymerase3.github.io/phiper/reference/compute_distance.md)
builds a sample × feature abundance matrix from a `phip_data` object and
computes pairwise distances between samples. The normalised abundance
matrix is attached to the returned `dist` object as the `"abundances"`
attribute — this is reused downstream by
[`compute_pcoa_feature_associations()`](https://polymerase3.github.io/phiper/reference/compute_pcoa_feature_associations.md)
and
[`compute_capscale()`](https://polymerase3.github.io/phiper/reference/compute_capscale.md).

### Choosing a distance and normalisation

The right combination depends on the type of data you want to compare:

| Scenario                | `value_col`     | `method_normalization` | `distance`  |
|-------------------------|-----------------|------------------------|-------------|
| Binary presence/absence | `"exist"`       | `"auto"` (→ `"none"`)  | `"jaccard"` |
| Continuous enrichment   | `"fold_change"` | `"hellinger"`          | `"bray"`    |
| Raw counts              | `"counts_hits"` | `"relative"`           | `"bray"`    |

We use fold-change data with Hellinger normalisation and Bray-Curtis
dissimilarity throughout this vignette.

``` r

d <- compute_distance(
  pd,
  value_col            = "fold_change",
  method_normalization = "hellinger",
  distance             = "bray"
)
#> [11:50:03] INFO  building abundance matrix from `ps` using `fold_change`.
#> [11:50:03] INFO  building pivot spec (sample_id x peptide_id).
#> [11:50:03] INFO  Collecting long table (sample_id, peptide_id, value).
#>                  -> compute_distance
#> [11:50:03] INFO  Pivoting to wide abundance matrix in R.
#>                  -> compute_distance
#> [11:50:03] INFO  abundance matrix has 80 samples and 1950 features after
#>                  preprocessing.
#> [11:50:03] INFO  computing distance: bray
#> [11:50:03] INFO  distance matrix computation complete.

class(d)                       # a standard dist object
#> [1] "dist"
attr(d, "Size")                # number of samples
#> [1] 80
dim(attr(d, "abundances"))     # rows = samples, cols = features
#> [1]   80 1950
```

Parallelised computation via the optional `parallelDist` package is
requested with `n_threads`:

``` r

d <- compute_distance(
  pd,
  value_col            = "fold_change",
  method_normalization = "hellinger",
  distance             = "bray",
  n_threads            = 4L
)
```

------------------------------------------------------------------------

## Step 2 — Unconstrained ordination (PCoA)

### Computing PCoA

[`compute_pcoa()`](https://polymerase3.github.io/phiper/reference/compute_pcoa.md)
wraps [`stats::cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) and
returns an S3 object of class `"beta_pcoa"` containing sample
coordinates, eigenvalues, variance explained, and eigenvalue
diagnostics.

``` r

pcoa_res <- compute_pcoa(d, neg_correction = "none", n_axes = 5L)
#> [11:50:03] INFO  performing principal coordinates analysis
#> [11:50:03] INFO  extracting sample coordinates.
#> [11:50:03] INFO  summarizing eigenvalues and variance explained.
#> [11:50:03] INFO  pcoa analysis complete.

names(pcoa_res)           # components of the result
#> [1] "sample_coords"     "eigenvalues"       "var_explained"    
#> [4] "eigen_diagnostics" "correction_infos"
pcoa_res$var_explained    # % variance per axis
#> # A tibble: 1 × 6
#>   `%PCoA1` `%PCoA2` `%PCoA3` `%PCoA4` `%PCoA5` `%Other`
#>      <dbl>    <dbl>    <dbl>    <dbl>    <dbl>    <dbl>
#> 1     75.4    0.485    0.473    0.467    0.453     22.7
pcoa_res$eigen_diagnostics
#> # A tibble: 1 × 6
#>   sum_negative sum_positive ratio_negative_positive min_eigenvalue n_negative
#>          <dbl>        <dbl>                   <dbl>          <dbl>      <int>
#> 1            0         21.3                       0       3.63e-16          0
#> # ℹ 1 more variable: frac_negative <dbl>
```

The `eigen_diagnostics` tibble reports how many eigenvalues are negative
and how large they are relative to the positive ones. Non-Euclidean
distances (such as Bray-Curtis) routinely produce a small fraction of
negative eigenvalues; a ratio below ~0.1 is generally acceptable. When
negative eigenvalues are substantial, apply a Lingoes or Cailliez
correction:

``` r

pcoa_corr <- compute_pcoa(d, neg_correction = "lingoes", n_axes = 5L)
pcoa_corr$correction_infos
```

### Scree plot

[`plot_scree()`](https://polymerase3.github.io/phiper/reference/plot_scree.md)
visualises how variance is distributed across axes. It helps decide how
many axes are worth inspecting.

``` r

plot_scree(pcoa_res, n_axes = 5L, type = "bar")
```

![](beta-diversity_files/figure-html/scree-bar-1.png)

``` r

plot_scree(pcoa_res, n_axes = 5L, type = "line")
```

![](beta-diversity_files/figure-html/scree-line-1.png)

### Feature associations

[`compute_pcoa_feature_associations()`](https://polymerase3.github.io/phiper/reference/compute_pcoa_feature_associations.md)
computes associations between individual features (peptides) and PCoA
axes. It needs both the `dist` object (to access the `"abundances"`
attribute) and the `pcoa_res` object. Call it **before** joining any
metadata into `pcoa_res$sample_coords`, as the function expects only
numeric coordinate columns.

``` r

feat_assoc <- compute_pcoa_feature_associations(
  dist_obj           = d,
  pcoa_result        = pcoa_res,
  top_features       = 20L,
  association_method = "correlation"
)

feat_assoc
#> # A tibble: 97 × 6
#>    feature          PCoA1    PCoA2    PCoA3    PCoA4     PCoA5
#>    <chr>            <dbl>    <dbl>    <dbl>    <dbl>     <dbl>
#>  1 agilent_106897 -0.640  -0.280   -0.226   -0.0937  -0.00554 
#>  2 agilent_108992 -0.574  -0.289   -0.120    0.0256   0.0385  
#>  3 agilent_112881 -0.890   0.0112  -0.0595   0.0538  -0.00744 
#>  4 agilent_113632 -0.0754 -0.0703  -0.0825  -0.364    0.185   
#>  5 agilent_122851  0.0480 -0.141   -0.0242   0.259    0.0973  
#>  6 agilent_123279  0.0955 -0.0477   0.0381  -0.152   -0.268   
#>  7 agilent_126134 -0.0259  0.0367  -0.272   -0.0602  -0.209   
#>  8 agilent_134360 -0.861  -0.0264   0.00224  0.00569  0.0283  
#>  9 agilent_136689 -0.588  -0.276   -0.275   -0.0980   0.000601
#> 10 agilent_142946 -0.592   0.00166  0.156    0.255    0.106   
#> # ℹ 87 more rows
```

Three association methods are available:

| Method | Description |
|----|----|
| `"weighted_average"` | Abundance-weighted centroid of sample scores |
| `"correlation"` | Pearson correlation between feature abundance and axis score |
| `"regression"` | Regression slope of axis scores on feature abundance |

### Plotting PCoA

[`plot_pcoa()`](https://polymerase3.github.io/phiper/reference/plot_pcoa.md)
requires group and/or time columns to already be present in
`pcoa_res$sample_coords`. Join the metadata table before plotting:

``` r

pcoa_res$sample_coords <- left_join(
  pcoa_res$sample_coords,
  meta,
  by = "sample_id"
)
```

#### Basic plot — colour by group

``` r

plot_pcoa(
  pcoa_res,
  group_col = "group"
)
#> [11:50:04] INFO  Plotting PCoA: n=80 | group_col=group | time_col=<none> |
#>                  centroid_by=group
#>                  -> plot_pcoa
```

![](beta-diversity_files/figure-html/plot-pcoa-group-1.png)

#### Adding a time factor

When `time_col` is supplied, points are **shaped** by time in addition
to being coloured by group.

``` r

plot_pcoa(
  pcoa_res,
  group_col = "group",
  time_col  = "timepoint"
)
#> [11:50:05] INFO  Plotting PCoA: n=80 | group_col=group | time_col=timepoint |
#>                  centroid_by=group_time
#>                  -> plot_pcoa
```

![](beta-diversity_files/figure-html/plot-pcoa-group-time-1.png)

#### Centroids and centroid trajectories

`show_centroids = TRUE` (the default) overlays centroid points for each
group × time combination. Set `connect_centroids = "group"` to draw
paths that connect centroids along time within each group — useful for
tracking longitudinal change.

``` r

plot_pcoa(
  pcoa_res,
  group_col         = "group",
  time_col          = "timepoint",
  centroid_by       = "group_time",
  connect_centroids = "group"
)
#> [11:50:05] INFO  Plotting PCoA: n=80 | group_col=group | time_col=timepoint |
#>                  centroid_by=group_time
#>                  -> plot_pcoa
```

![](beta-diversity_files/figure-html/plot-pcoa-centroids-1.png)

#### Confidence ellipses

`ellipse_by` accepts a character vector, so multiple ellipse types can
be overlaid simultaneously. Possible values are `"group"`, `"time"`, and
`"group_time"`.

``` r

plot_pcoa(
  pcoa_res,
  group_col      = "group",
  time_col       = "timepoint",
  show_centroids = FALSE,
  ellipse_by     = c("group", "group_time")
)
#> [11:50:06] INFO  Plotting PCoA: n=80 | group_col=group | time_col=timepoint |
#>                  centroid_by=group_time
#>                  -> plot_pcoa
```

![](beta-diversity_files/figure-html/plot-pcoa-ellipses-1.png)

#### Plotting alternative axes

``` r

plot_pcoa(
  pcoa_res,
  axes      = c(2, 3),
  group_col = "group"
)
#> [11:50:06] INFO  Plotting PCoA: n=80 | group_col=group | time_col=<none> |
#>                  centroid_by=group
#>                  -> plot_pcoa
```

![](beta-diversity_files/figure-html/plot-pcoa-axes23-1.png)

------------------------------------------------------------------------

## Step 3 — Constrained ordination (CAP / db-RDA)

Constrained ordination asks: **how much of the distance structure is
explained by known metadata variables?**
[`compute_capscale()`](https://polymerase3.github.io/phiper/reference/compute_capscale.md)
wraps
[`vegan::capscale()`](https://vegandevs.github.io/vegan/reference/dbrda.html)
(distance-based RDA) and runs per-term permutation tests via
[`vegan::anova.cca()`](https://vegandevs.github.io/vegan/reference/anova.cca.html).

``` r

cap_res <- compute_capscale(
  dist_obj     = d,
  ps           = pd,
  formula      = ~ group + timepoint,
  permutations = 99L
)
#> [11:50:07] INFO  building metadata from `ps$data_long`.
#> [11:50:07] INFO  fitting constrained ordination (cap/db-rda)
#>                    - formula: ~group + timepoint
#> [11:50:07] INFO  extracting constrained sample scores.
#> [11:50:07] INFO  computing variance partitioning and permutation tests.
#> [11:50:08] INFO  computing feature associations: weighted_average.
#> [11:50:08] INFO  cap analysis complete.

cap_res$variance_partition
#> # A tibble: 3 × 3
#>   component     inertia proportion
#>   <chr>           <dbl>      <dbl>
#> 1 Total           21.3       1    
#> 2 Constrained     16.2       0.757
#> 3 Unconstrained    5.18      0.243

cat(
  "R\u00b2 =", round(cap_res$r2, 3),
  "| adj. R\u00b2 =", round(cap_res$r2_adj, 3), "\n"
)
#> R² = 0.757 | adj. R² = 0.751

cap_res$perm_terms
#> # A tibble: 3 × 5
#>   term         Df SumOfSqs      F `Pr(>F)`
#>   <chr>     <dbl>    <dbl>  <dbl>    <dbl>
#> 1 group         1  16.1    239.       0.01
#> 2 timepoint     1   0.0686   1.02     0.44
#> 3 Residual     77   5.18    NA       NA
```

The `variance_partition` tibble shows how much of the total inertia is
constrained by the formula terms vs. left unconstrained. `perm_terms`
gives the per-variable permutation test results.

### Plotting CAP

As with PCoA, join metadata into `cap_res$sample_coords` before
plotting:

``` r

cap_res$sample_coords <- left_join(
  cap_res$sample_coords,
  meta,
  by = "sample_id"
)
```

``` r

plot_cap(
  cap_res,
  group_col         = "group",
  time_col          = "time",
  centroid_by       = "group_time",
  connect_centroids = "group",
  ellipse_by        = "group"
)
#> [11:50:08] INFO  CAP plot: n=80 samples | groups=2 | times=0
#>                  -> plot_cap
```

![](beta-diversity_files/figure-html/plot-cap-1.png)

[`plot_cap()`](https://polymerase3.github.io/phiper/reference/plot_cap.md)
accepts the same `axes`, `centroid_by`, `connect_centroids`, and
`ellipse_by` arguments as
[`plot_pcoa()`](https://polymerase3.github.io/phiper/reference/plot_pcoa.md).

------------------------------------------------------------------------

## Step 4 — PERMANOVA

PERMANOVA (permutational ANOVA) tests whether group centroids differ
significantly in multivariate distance space.
[`compute_permanova()`](https://polymerase3.github.io/phiper/reference/compute_permanova.md)
runs a global model and all pairwise post-hoc contrasts, with optional
BH adjustment within each contrast scope.

``` r

perm_res <- compute_permanova(
  dist_obj     = d,
  ps           = pd,
  group_col    = "group",
  time_col     = "timepoint",
  subject_col  = "subject_id",
  permutations = 99L,
  p_adjust     = "BH"
)
#> [11:50:08] INFO  preparing distance labels and metadata.
#> [11:50:08] INFO  building metadata from `ps`.
#> [11:50:08] INFO  filtering samples with missing grouping variables.
#> [11:50:08] INFO  subsetting distance matrix to complete cases.
#> [11:50:08] INFO  preparing global permanova model.
#> [11:50:08] INFO  running global permanova
#>                    - model: d_resp ~ group + timepoint + group * timepoint
#>                    - permutations stratified by subject
#> [11:50:08] INFO  running pairwise permanova contrasts.

perm_res
#> # A tibble: 5 × 8
#>   scope          contrast term            F_stat      R2 p_value p_adjust n_perm
#>   <chr>          <chr>    <chr>            <dbl>   <dbl>   <dbl>    <dbl>  <int>
#> 1 global         <global> group           239.   0.754      0.32     0.4      99
#> 2 global         <global> timepoint         1.02 0.00322    0.4      0.4      99
#> 3 global         <global> group:timepoint   1.02 0.00323    0.34     0.4      99
#> 4 group_pairwise A vs B   group           239.   0.754      0.01     0.01     99
#> 5 time_pairwise  T1 vs T2 timepoint         1.02 0.00322    0.45     0.45     99
```

The `scope` column distinguishes three levels of inference:

| `scope`            | Meaning                                       |
|--------------------|-----------------------------------------------|
| `"global"`         | Full model (group, time, interaction)         |
| `"group_pairwise"` | All pairwise comparisons between group levels |
| `"time_pairwise"`  | All pairwise comparisons between time levels  |

`p_adjust` is applied **within** each scope separately, so global and
pairwise p-values are adjusted independently.

> **Repeated measures.** When `subject_col` is provided and subjects
> appear at multiple timepoints, permutations for time contrasts are
> stratified by subject. This is a simplified approximation; complex
> longitudinal designs may require custom permutation schemes via
> [`permute::how()`](https://gavinsimpson.github.io/permute/reference/how.html).

------------------------------------------------------------------------

## Step 5 — Beta dispersion

PERMANOVA assumes homogeneous within-group dispersion (equal spread
around centroids). If groups differ in dispersion rather than in
location, a significant PERMANOVA result can be misleading.
[`compute_dispersion()`](https://polymerase3.github.io/phiper/reference/compute_dispersion.md)
tests this assumption using
[`vegan::betadisper()`](https://vegandevs.github.io/vegan/reference/betadisper.html)
and
[`vegan::permutest()`](https://vegandevs.github.io/vegan/reference/anova.cca.html).

``` r

disp_res <- compute_dispersion(
  dist_obj     = d,
  ps           = pd,
  group_col    = "group",
  time_col     = "timepoint",
  permutations = 99L,
  p_adjust     = "BH"
)
#> [11:50:08] INFO  preparing distance labels and metadata.
#> [11:50:08] INFO  building metadata from `ps`.
#> [11:50:08] INFO  filtering samples with missing grouping variables.
#> [11:50:08] INFO  computing global dispersion tests.
#> [11:50:09] INFO  running pairwise dispersion contrasts.

disp_res$tests        # permutation test results per scope
#> # A tibble: 5 × 6
#>   scope      contrast term       p_value p_adjust n_perm
#>   <chr>      <chr>    <chr>        <dbl>    <dbl>  <int>
#> 1 group      <global> dispersion    0.64     0.71     99
#> 2 time       <global> dispersion    0.91     0.92     99
#> 3 group:time <global> dispersion    0.98     0.98     99
#> 4 group      A vs B   dispersion    0.71     0.71     99
#> 5 time       T1 vs T2 dispersion    0.92     0.92     99
head(disp_res$distances)  # per-sample distances to centroid
#> # A tibble: 6 × 5
#>   sample_id distance level scope contrast
#>   <chr>        <dbl> <chr> <chr> <chr>   
#> 1 A_T1_1       0.266 A     group <global>
#> 2 A_T2_1       0.253 A     group <global>
#> 3 A_T1_10      0.274 A     group <global>
#> 4 A_T2_10      0.254 A     group <global>
#> 5 A_T1_11      0.242 A     group <global>
#> 6 A_T2_11      0.272 A     group <global>
```

The returned object is of class `"beta_dispersion"` and contains two
tibbles:

| Component    | Content                                              |
|--------------|------------------------------------------------------|
| `$tests`     | Permutation test p-values per scope and contrast     |
| `$distances` | Per-sample distance-to-centroid, scope, and contrast |

### Plotting dispersion

[`plot_dispersion()`](https://polymerase3.github.io/phiper/reference/plot_dispersion.md)
overlays violins, boxplots, and jittered points. Select a `scope` and
`contrast` that appear in `disp_res$distances`.

#### Group dispersion

``` r

plot_dispersion(
  disp_res,
  scope    = "group",
  contrast = "<global>"
)
#> [11:50:09] INFO  Plotting dispersion for scope = 'group', contrast = '<global>'
#>                  (n = 80).
#>                  -> plot_dispersion
```

![](beta-diversity_files/figure-html/plot-dispersion-group-1.png)

#### Time dispersion

``` r

plot_dispersion(
  disp_res,
  scope    = "time",
  contrast = "<global>"
)
#> [11:50:09] INFO  Plotting dispersion for scope = 'time', contrast = '<global>'
#>                  (n = 80).
#>                  -> plot_dispersion
```

![](beta-diversity_files/figure-html/plot-dispersion-time-1.png)

Layer visibility is controlled individually:

``` r

plot_dispersion(
  disp_res,
  scope       = "group",
  contrast    = "<global>",
  show_violin = FALSE,
  show_box    = TRUE,
  show_points = TRUE
)
#> [11:50:10] INFO  Plotting dispersion for scope = 'group', contrast = '<global>'
#>                  (n = 80).
#>                  -> plot_dispersion
```

![](beta-diversity_files/figure-html/plot-dispersion-style-1.png)

------------------------------------------------------------------------

## Step 6 — t-SNE

t-SNE is a non-linear embedding method that preserves local
neighbourhood structure. It is useful for spotting clusters that linear
methods miss. **Axes are not interpretable** and embeddings vary with
the random seed and the `perplexity` parameter — always set a `seed`.

``` r

tsne_res <- compute_tsne(
  ps         = pd,
  dist_obj   = d,
  dims       = 3L,         # compute 3 dimensions for both 2D and 3D views
  perplexity = 15,
  meta_cols  = c("group", "timepoint"),
  seed       = 42L
)
#> [11:50:10] INFO  Running t-SNE with dims = 3, perplexity = 15 on 80 samples
#>                  (distance input).
#> [11:50:10] INFO  Attaching metadata columns to t-SNE result: group, timepoint
#> [11:50:11] INFO  t-SNE embedding computation finished.

head(tsne_res)
#> # A tibble: 6 × 6
#>   sample_id tSNE1  tSNE2  tSNE3 group timepoint
#>   <chr>     <dbl>  <dbl>  <dbl> <chr> <chr>    
#> 1 A_T1_1    -35.6 -12.2  -3.45  A     T1       
#> 2 A_T2_1    -31.1  -7.43  3.06  A     T2       
#> 3 A_T1_10   -38.6  -6.52  1.15  A     T1       
#> 4 A_T2_10   -35.9  -7.45 -0.386 A     T2       
#> 5 A_T1_11   -32.8 -10.4   0.134 A     T1       
#> 6 A_T2_11   -35.6  -5.99  5.28  A     T2
attr(tsne_res, "tsne_params")
#> $dims
#> [1] 3
#> 
#> $perplexity
#> [1] 15
#> 
#> $theta
#> [1] 0.5
#> 
#> $max_iter
#> [1] 1000
#> 
#> $seed
#> [1] 42
#> 
#> $check_dup
#> [1] FALSE
#> 
#> $call
#> compute_tsne(ps = pd, dist_obj = d, dims = 3L, perplexity = 15, 
#>     meta_cols = c("group", "timepoint"), seed = 42L)
```

### 2D plot

``` r

plot_tsne(tsne_res, view = "2d", colour = "group")
#> [11:50:11] INFO  Creating 2D t-SNE plot (ggplot2).
#>                  -> plot_tsne
```

![](beta-diversity_files/figure-html/plot-tsne-2d-group-1.png)

``` r

plot_tsne(tsne_res, view = "2d", colour = "timepoint")
#> [11:50:11] INFO  Creating 2D t-SNE plot (ggplot2).
#>                  -> plot_tsne
```

![](beta-diversity_files/figure-html/plot-tsne-2d-time-1.png)

Axis labels (`t-SNE 1`, `t-SNE 2`) carry no quantitative meaning — do
not read them the way you would PCoA axes.

### 3D interactive plot

`view = "3d"` returns a `plotly` widget. It is best explored
interactively in an HTML report or the RStudio viewer.

``` r

plot_tsne(tsne_res, view = "3d", colour = "group")
```

------------------------------------------------------------------------

## Putting it all together

A complete beta diversity analysis from data object to inference:

``` r

library(phiper)
library(dplyr)

pd   <- load_example_data()
meta <- pd$data_long |> select(sample_id, subject_id, group, timepoint) |> distinct() |> collect()

# 1. Distances
d <- compute_distance(pd, value_col = "fold_change",
                      method_normalization = "hellinger", distance = "bray")

# 2. PCoA
pcoa_res <- compute_pcoa(d, n_axes = 5L)
plot_scree(pcoa_res)
pcoa_res$sample_coords <- left_join(pcoa_res$sample_coords, meta, by = "sample_id")
plot_pcoa(pcoa_res, group_col = "group", time_col = "time",
          centroid_by = "group_time", connect_centroids = "group")

# 3. Feature associations
compute_pcoa_feature_associations(d, pcoa_res, top_features = 30L)

# 4. CAP
cap_res <- compute_capscale(d, ps = pd, formula = ~ group + timepoint,
                             permutations = 999L)
cap_res$perm_terms
cap_res$sample_coords <- left_join(cap_res$sample_coords, meta, by = "sample_id")
plot_cap(cap_res, group_col = "group", time_col = "time")

# 5. PERMANOVA
compute_permanova(d, ps = pd, group_col = "group", time_col = "time",
                  subject_col = "subject_id", permutations = 999L, p_adjust = "BH")

# 6. Dispersion
disp_res <- compute_dispersion(d, ps = pd, group_col = "group", time_col = "time",
                                permutations = 999L, p_adjust = "BH")
disp_res$tests
plot_dispersion(disp_res, scope = "group", contrast = "<global>")

# 7. t-SNE
tsne_res <- compute_tsne(pd, d, dims = 3L, perplexity = 15, seed = 42L,
                          meta_cols = c("group", "timepoint"))
plot_tsne(tsne_res, view = "2d", colour = "group")
plot_tsne(tsne_res, view = "3d", colour = "group")
```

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
#> [1] dplyr_1.2.1   phiper_0.4.24
#> 
#> loaded via a namespace (and not attached):
#>  [1] sass_0.5.0         utf8_1.2.6         generics_0.1.4     tidyr_1.3.2       
#>  [5] lattice_0.23-1     digest_0.6.39      magrittr_2.0.5     evaluate_1.0.5    
#>  [9] grid_4.6.2         RColorBrewer_1.1-3 fastmap_1.2.0      blob_1.3.0        
#> [13] Matrix_1.7-6       jsonlite_2.0.0     DBI_1.4.0          mgcv_1.9-4        
#> [17] purrr_1.2.2        scales_1.4.0       permute_0.10-1     textshaping_1.1.0 
#> [21] jquerylib_0.1.4    duckdb_2.0.1       cli_3.6.6          rlang_1.3.0       
#> [25] chk_0.11.0         dbplyr_2.6.0       phiperio_0.6.4     splines_4.6.2     
#> [29] withr_3.0.3        cachem_1.1.0       yaml_2.3.12        vegan_2.7-8       
#> [33] otel_0.3.0         Rtsne_0.17         parallel_4.6.2     tools_4.6.2       
#> [37] ggplot2_4.0.5      vctrs_0.7.3        R6_2.6.1           lifecycle_1.0.5   
#> [41] fs_2.1.0           htmlwidgets_1.6.4  MASS_7.3-66        cluster_2.1.8.3   
#> [45] ragg_1.5.2         pkgconfig_2.0.3    desc_1.4.3         pkgdown_2.2.1     
#> [49] RcppParallel_6.2.1 pillar_1.11.1      bslib_0.12.0       gtable_0.3.6      
#> [53] glue_1.8.1         Rcpp_1.1.2         systemfonts_1.3.5  xfun_0.63         
#> [57] tibble_3.3.1       tidyselect_1.2.1   knitr_1.52         farver_2.1.2      
#> [61] nlme_3.1-171       htmltools_0.5.9    labeling_0.4.3     parallelDist_0.2.7
#> [65] rmarkdown_2.32     compiler_4.6.2     S7_1.0.0
```
