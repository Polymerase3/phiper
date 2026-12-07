# tests/testthat/test-add_cpm.R

.cpm_df <- function() {
  data.frame(
    sample_id = rep(c("s1", "s2", "s3"), each = 4),
    peptide_id = rep(sprintf("p%d", 1:4), 3),
    counts_hit = c(10L, 30L, 60L, 0L, 1L, 1L, 2L, 4L, 0L, 5L, NA, 15L)
  )
}

test_that("add_cpm() scales counts by their sample's total", {
  df <- .cpm_df()
  out <- add_cpm(df)
  expect_identical(out[names(df)], df)
  tot <- c(s1 = 100, s2 = 8, s3 = 20)
  expect_equal(out$cpm, df$counts_hit / tot[df$sample_id] * 1e6,
    ignore_attr = TRUE
  )
  expect_equal(as.vector(tapply(out$cpm, out$sample_id, sum, na.rm = TRUE)),
    rep(1e6, 3)
  )

  names(df)[3] <- "reads"
  out <- add_cpm(df, count_col = "reads", cpm_col = "reads_cpm")
  expect_equal(out$reads_cpm[1:4], c(1e5, 3e5, 6e5, 0))
  expect_error(add_cpm(df), "Missing columns")
})

test_that("add_cpm() stays lazy on a database table and a phip_data", {
  skip_if_not_installed("duckdb")
  con <- DBI::dbConnect(duckdb::duckdb())
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  df <- .cpm_df()
  tbl <- dplyr::copy_to(con, df, "counts")
  out <- add_cpm(tbl)
  expect_s3_class(out, "tbl_lazy")
  got <- dplyr::arrange(dplyr::collect(out), sample_id, peptide_id)
  expect_equal(got$cpm, add_cpm(df)$cpm)

  pd <- structure(list(data_long = tbl), class = "phip_data")
  out_pd <- add_cpm(pd)
  expect_s3_class(out_pd, "phip_data")
  expect_s3_class(out_pd$data_long, "tbl_lazy")
  got <- dplyr::arrange(dplyr::collect(out_pd$data_long), sample_id, peptide_id)
  expect_equal(got$cpm, add_cpm(df)$cpm)
})
