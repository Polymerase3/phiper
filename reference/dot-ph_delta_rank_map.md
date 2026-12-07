# Internal helper: .ph_delta_rank_map

Long map of the retained peptides to `(rank, feature)`, resolving the
peptide library for ranks other than `"peptide_id"` from
`peptide_library`, the `phip_data` object, or a known library.

## Usage

``` r
.ph_delta_rank_map(x, rank_cols, peptides_order, peptide_library = NULL)
```

## Value

Tibble with columns `peptide_id`, `rank`, `feature`.
