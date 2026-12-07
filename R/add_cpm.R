# ==============================================================================
# add_cpm(): per-sample counts per million
# ==============================================================================

#' @title Add per-sample counts per million
#'
#' @description Divide a count column by its sample's total and multiply by
#'   one million: the CPM that [compute_delta2()] tests as counts.
#'
#' @details The total is the sum of `count_col` over the sample's rows in
#'   `x`, so call `add_cpm()` on the full data, before filtering peptides or
#'   samples. On a `phip_data` object the column is added lazily, in the
#'   database.
#'
#' @param x A `phip_data` object or a data frame in long format.
#' @param count_col Name of the count column. Default `"counts_hit"`.
#' @param sample_col Name of the sample ID column. Default `"sample_id"`.
#' @param cpm_col Name of the new column. Default `"cpm"`.
#'
#' @return `x` with the column `cpm_col` added.
#'
#' @examples
#' df <- data.frame(
#'   sample_id = rep(c("s1", "s2"), each = 3),
#'   peptide_id = rep(c("p1", "p2", "p3"), 2),
#'   counts_hit = c(10, 30, 60, 1, 1, 2)
#' )
#' add_cpm(df)
#' @export
add_cpm <- function(x, count_col = "counts_hit", sample_col = "sample_id",
                    cpm_col = "cpm") {
  chk::chk_string(count_col)
  chk::chk_string(sample_col)
  chk::chk_string(cpm_col)
  cols <- colnames(if (inherits(x, "phip_data")) x$data_long else x)
  miss <- setdiff(c(count_col, sample_col), cols)
  if (length(miss)) {
    .ph_abort("Missing columns in x.", bullets = paste("-", miss))
  }
  count <- rlang::sym(count_col)
  dplyr::mutate(x,
    !!cpm_col := !!count * 1e6 / sum(!!count, na.rm = TRUE),
    .by = dplyr::all_of(sample_col)
  )
}
