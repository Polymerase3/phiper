# Internal helper: .ph_delta2_rho

Resolve the intraclass correlation used to weight subject means in the
between-subject term.

## Usage

``` r
.ph_delta2_rho(
  rho = "pooled",
  bitset_raw,
  n_words,
  pep_cols,
  sample_rows,
  sample_subject
)
```

## Arguments

- rho:

  `"pooled"` (estimate from all peptides), `"one"` (equal weight per
  subject), `"zero"` (equal weight per sample) or a number in `[0, 1]`.

## Value

`list(rho, rho_hat, ...)`; `rho_hat` is `NA` unless estimated, and is
`NA` with `rho = 0` when no subject has repeat samples. When estimated,
also each subject's total positives (`subject_hits`), each peptide's
(`pep_tot`) and `n_samples`.
