# Internal helper: .ph_delta_run_tasks

Run `run_one(i)` over the master-plan rows, sequentially or with
`future.apply` when a parallel `future` plan is set (heaviest rows
first, dynamic scheduling), with inner threading pinned to one thread.

## Usage

``` r
.ph_delta_run_tasks(work_weight, run_one)
```

## Arguments

- work_weight:

  Numeric work estimate per row.

## Value

`list(results, n_workers)`; `results` may contain `NULL`s.
