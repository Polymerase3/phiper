# Internal helper: .ph_delta2_pool

Pool a per-peptide term (rows = peptides, columns = term components)
into the profile `E` (one weighted Stouffer per component) and
`T = sum(E^2)`. For a 1-df term `T` is the squared Stouffer z.

## Usage

``` r
.ph_delta2_pool(r, w = NULL)
```
