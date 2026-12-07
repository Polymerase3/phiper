# Internal helper: .ph_resample_group

Draw `B` subject labellings with the observed group sizes from the
conditional law given the propensities.

## Usage

``` r
.ph_resample_group(
  labels,
  propensity = NULL,
  B,
  seed,
  n_swap_steps = NULL,
  max_tries = 10000L
)
```

## Arguments

- labels:

  Observed labels, integers `1..K`, one per subject.

- propensity:

  `NULL` for constant propensities (a uniform random split, v1's null),
  a vector of `P(level 2)` for `K = 2`, or an `N x K` matrix.

- B:

  Number of draws.

- seed:

  Integer seed.

- n_swap_steps:

  Steps of the swap chain per draw; default `5 * N`.

- max_tries:

  Rejection attempts per draw for `K = 2` before falling back to the
  swap chain.

## Value

`list(labels = N x B integer matrix, method, accept_rate)`, with
`method` one of `"uniform"`, `"rejection"`, `"swap"`.
