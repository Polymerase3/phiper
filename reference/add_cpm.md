# Add per-sample counts per million

Divide a count column by its sample's total and multiply by one million:
the CPM that
[`compute_delta2()`](https://polymerase3.github.io/phiper/reference/compute_delta2.md)
tests as counts.

## Usage

``` r
add_cpm(x, count_col = "counts_hit", sample_col = "sample_id", cpm_col = "cpm")
```

## Arguments

- x:

  A `phip_data` object or a data frame in long format.

- count_col:

  Name of the count column. Default `"counts_hit"`.

- sample_col:

  Name of the sample ID column. Default `"sample_id"`.

- cpm_col:

  Name of the new column. Default `"cpm"`.

## Value

`x` with the column `cpm_col` added.

## Details

The total is the sum of `count_col` over the sample's rows in `x`, so
call `add_cpm()` on the full data, before filtering peptides or samples.
On a `phip_data` object the column is added lazily, in the database.

## Examples

``` r
df <- data.frame(
  sample_id = rep(c("s1", "s2"), each = 3),
  peptide_id = rep(c("p1", "p2", "p3"), 2),
  counts_hit = c(10, 30, 60, 1, 1, 2)
)
add_cpm(df)
#>   sample_id peptide_id counts_hit    cpm
#> 1        s1         p1         10 100000
#> 2        s1         p2         30 300000
#> 3        s1         p3         60 600000
#> 4        s2         p1          1 250000
#> 5        s2         p2          1 250000
#> 6        s2         p3          2 500000
```
