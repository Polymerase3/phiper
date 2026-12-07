# tests/testthat/test-delta2_values.R
#
# compute_delta2() with values (probabilities) in place of 0/1 presence: the
# value path of the kernels against the 0/1 path, against brute-force
# enumeration of the permutation null, and on the user-facing function.

# samples of nine subjects in three groups (two or three visits)
.dv_samples <- function(time = TRUE) {
  subj <- data.frame(
    subject_id = sprintf("s%d", 1:9),
    group = rep(c("A", "B", "C"), each = 3),
    age = c(31, 45, 52, 38, 60, 41, 55, 47, 35),
    stringsAsFactors = FALSE
  )
  n_vis <- c(2, 3, 2, 2, 2, 3, 2, 3, 2)
  s <- subj[rep(seq_len(nrow(subj)), n_vis), ]
  s$timepoint <- unlist(lapply(n_vis, function(k) paste0("T", seq_len(k))))
  s$sample_id <- paste0(s$subject_id, "_", s$timepoint)
  if (!time) s$timepoint <- NULL
  rownames(s) <- NULL
  s
}

# long data from a sample table and a sample x peptide value matrix
.dv_long <- function(samples, V, col = "p_hit") {
  peps <- sprintf("p%02d", seq_len(ncol(V)))
  df <- samples[rep(seq_len(nrow(samples)), times = ncol(V)), , drop = FALSE]
  df$peptide_id <- rep(peps, each = nrow(samples))
  df[[col]] <- as.vector(V)
  rownames(df) <- NULL
  df
}

# sparse values in (0, 1], every peptide nonzero somewhere
.dv_values <- function(n, m, seed, zero = 0.45) {
  set.seed(seed)
  V <- matrix(round(stats::runif(n * m, 0.05, 1), 3), n, m)
  V[matrix(stats::runif(n * m) < zero, n, m)] <- 0
  V[1, colSums(V) == 0] <- 0.5
  V
}

# prepare + design of the "group" contrast
.dv_prep <- function(df, value_col = "p_hit", time_col = "timepoint") {
  prep <- .ph_delta2_prepare(df,
    group_cols = "group", value_col = value_col, time_col = time_col
  )
  subjects_meta <- data.frame(
    subject_id = prep$subjects_order,
    group = prep$group_levels$group[prep$subject_group$group],
    stringsAsFactors = FALSE
  )
  samples_meta <- data.frame(
    sample_id = prep$samples_order,
    subject_id = prep$subjects_order[prep$sample_subject],
    stringsAsFactors = FALSE
  )
  if (!is.null(time_col)) {
    samples_meta[[time_col]] <- prep$time_levels[prep$sample_time]
  }
  des <- .ph_delta2_design(subjects_meta, samples_meta,
    group_col = "group", time_col = time_col
  )
  list(prep = prep, des = des)
}

# per-peptide statistics of every term (values = FALSE: the 0/1 path)
.dv_score <- function(pd, group_code = pd$des$group_code,
                      time_code = pd$des$time_code, rho = 0.3,
                      covariates = NULL, values = pd$prep$values,
                      value_offsets = pd$prep$value_offsets) {
  p <- pd$prep
  d <- pd$des
  cpp_delta2_score(
    p$bitset_raw, p$bitset_words, seq_len(p$bitset_m),
    seq_along(p$samples_order), p$sample_subject, group_code, time_code,
    d$group_scores, d$time_scores, d$terms, d$n_group_levels,
    d$n_time_levels, rho, covariates, values, value_offsets
  )
}

# all labellings of a vector of labels (small n only)
.dv_perms <- function(x) {
  if (length(x) <= 1L) {
    return(list(x))
  }
  out <- list()
  for (i in seq_along(x)) {
    for (p in .dv_perms(x[-i])) out[[length(out) + 1L]] <- c(x[i], p)
  }
  unique(out)
}

test_that("values of all ones reproduce the 0/1 kernels exactly", {
  samples <- .dv_samples()
  set.seed(5)
  E <- matrix(stats::rbinom(nrow(samples) * 8, 1, 0.4), nrow(samples), 8)
  E[1, colSums(E) == 0] <- 1L
  pd <- .dv_prep(.dv_long(samples, E, "exist"), value_col = "exist")
  p <- pd$prep
  d <- pd$des
  expect_identical(p$value_type, "binary")
  expect_null(p$values)

  # the same bitset with every set bit given the value 1
  df <- .dv_long(samples, E, "exist")
  pos <- df[df$exist == 1, ]
  n_set <- tabulate(match(pos$peptide_id, p$peptides_order), p$bitset_m)
  ones <- rep(1, sum(n_set))
  offs <- c(0, cumsum(as.numeric(n_set)))
  rows <- seq_along(p$samples_order)
  cols <- seq_len(p$bitset_m)
  age <- matrix(c(31, 45, 52, 38, 60, 41, 55, 47, 35))

  expect_identical(
    .dv_score(pd, covariates = age, values = ones, value_offsets = offs),
    .dv_score(pd, covariates = age)
  )
  expect_identical(
    cpp_delta2_rho(p$bitset_raw, p$bitset_words, cols, rows,
      p$sample_subject, ones, offs),
    cpp_delta2_rho(p$bitset_raw, p$bitset_words, cols, rows, p$sample_subject)
  )
  expect_identical(
    cpp_delta2_prevalence(p$bitset_raw, p$bitset_words, cols, rows,
      p$sample_subject, d$group_code, d$time_code, d$n_group_levels,
      d$n_time_levels, numeric(0), ones, offs),
    cpp_delta2_prevalence(p$bitset_raw, p$bitset_words, cols, rows,
      p$sample_subject, d$group_code, d$time_code, d$n_group_levels,
      d$n_time_levels, numeric(0))
  )

  gd <- .ph_resample_group(d$group_code, NULL, B = 60, seed = 1)$labels
  td <- .ph_resample_time(p$sample_subject, d$time_code, d$n_time_levels,
    B = 60, seed = 2, masks = FALSE
  )$time_code
  contrast <- function(...) {
    cpp_delta2_contrast(p$bitset_raw, p$bitset_words, cols, rows,
      p$sample_subject, d$group_code, d$time_code, d$group_scores,
      d$time_scores, d$terms, d$n_group_levels, d$n_time_levels, 0.3, gd, td,
      t(utils::combn(3L, 2L)), numeric(0), "n_eff_sqrt", "stouffer", "mid_p",
      c(0.2, 0.5), 4, 0, age, ...
    )
  }
  expect_identical(contrast(values = ones, value_offsets = offs), contrast())
  expect_identical(
    contrast(standardize = "two_pass", values = ones, value_offsets = offs),
    contrast(standardize = "two_pass")
  )
})

test_that("per-peptide statistics do not move under a positive affine map", {
  # 0.5 y + 0.25 makes every value nonzero: the sparse walk over nonzero
  # values must give what the dense one gives
  samples <- .dv_samples()
  V <- .dv_values(nrow(samples), 7, seed = 8)
  sparse <- .dv_prep(.dv_long(samples, V))
  dense <- .dv_prep(.dv_long(samples, 0.5 * V + 0.25))
  expect_identical(sparse$prep$value_type, "probability")
  expect_identical(sparse$prep$peptides_order, dense$prep$peptides_order)
  expect_lt(length(sparse$prep$values), length(dense$prep$values))

  age <- matrix(c(31, 45, 52, 38, 60, 41, 55, 47, 35))
  for (cov in list(NULL, age)) {
    a <- .dv_score(sparse, covariates = cov)
    b <- .dv_score(dense, covariates = cov)
    for (tm in c("group", "time", "interaction")) {
      expect_equal(b[[tm]], a[[tm]], tolerance = 1e-9, info = tm)
    }
  }
})

test_that("with values the group term keeps its exact permutation moments", {
  samples <- .dv_samples(time = FALSE)
  samples <- samples[samples$subject_id != "s9" & samples$subject_id != "s8", ]
  samples$group <- ifelse(samples$subject_id %in% c("s1", "s4", "s6"), "A", "B")
  V <- .dv_values(nrow(samples), 5, seed = 3)
  pd <- .dv_prep(.dv_long(samples, V), time_col = NULL)
  age <- matrix(c(31, 45, 52, 38, 60, 41, 55))

  labs <- .dv_perms(pd$des$group_code)
  expect_length(labs, choose(7, 3))
  for (cov in list(NULL, age)) {
    z <- t(vapply(labs, function(L) {
      .dv_score(pd, group_code = L, rho = 0.4, covariates = cov)$group[, 1]
    }, numeric(5)))
    expect_equal(colMeans(z), rep(0, 5), tolerance = 1e-10)
    expect_equal(colMeans(z^2), rep(1, 5), tolerance = 1e-10)
  }
})

test_that("with values the time term keeps its exact permutation moments", {
  samples <- .dv_samples()
  # two timepoints: s2, s6 and s8 have T1, T2, T2; s9 is seen once
  samples$timepoint[samples$timepoint == "T3"] <- "T2"
  once <- samples$subject_id == "s9" & samples$timepoint == "T2"
  samples <- samples[!once, ]
  V <- .dv_values(nrow(samples), 4, seed = 4)
  pd <- .dv_prep(.dv_long(samples, V))
  tc <- pd$des$time_code
  by_subj <- split(seq_along(tc), pd$prep$sample_subject)

  # every within-subject relabelling of the time codes
  per_subj <- lapply(by_subj, function(ix) .dv_perms(tc[ix]))
  grid <- expand.grid(lapply(per_subj, seq_along))
  z <- t(apply(grid, 1, function(g) {
    tt <- tc
    for (s in seq_along(by_subj)) tt[by_subj[[s]]] <- per_subj[[s]][[g[s]]]
    .dv_score(pd, time_code = tt)$time[, 1]
  }))
  expect_equal(nrow(z), 2^5 * 3^3)
  expect_equal(colMeans(z), rep(0, 4), tolerance = 1e-10)
  expect_equal(colMeans(z^2), rep(1, 4), tolerance = 1e-10)
})

test_that("pooled rho with values is the one-way ANOVA of the values", {
  samples <- .dv_samples()
  V <- .dv_values(nrow(samples), 5, seed = 12)
  pd <- .dv_prep(.dv_long(samples, V))
  p <- pd$prep
  est <- cpp_delta2_rho(p$bitset_raw, p$bitset_words, seq_len(p$bitset_m),
    seq_along(p$samples_order), p$sample_subject, p$values, p$value_offsets
  )
  # the values in bitset row order, summed over peptides
  Y <- V[match(p$samples_order, samples$sample_id), , drop = FALSE]
  subj <- p$sample_subject
  ssw <- sum(apply(Y, 2, function(y) sum((y - stats::ave(y, subj))^2)))
  ssb <- sum(apply(Y, 2, function(y) sum((stats::ave(y, subj) - mean(y))^2)))
  k <- length(unique(subj))
  n <- nrow(Y)
  expect_equal(est$MSW, ssw / (n - k), tolerance = 1e-12)
  expect_equal(est$MSB, ssb / (k - 1), tolerance = 1e-12)
  expect_equal(est$pep_tot, unname(colSums(Y)), tolerance = 1e-12)
})

test_that("time draws sum the values as the observed labels do", {
  samples <- .dv_samples()
  V <- .dv_values(nrow(samples), 6, seed = 6)
  pd <- .dv_prep(.dv_long(samples, V))
  p <- pd$prep
  d <- pd$des
  td <- .ph_resample_time(p$sample_subject, d$time_code, d$n_time_levels,
    B = 40, seed = 7, masks = FALSE
  )$time_code
  time_T <- function(time_code, draws) {
    cpp_delta2_contrast(p$bitset_raw, p$bitset_words, seq_len(p$bitset_m),
      seq_along(p$samples_order), p$sample_subject, d$group_code, time_code,
      d$group_scores, d$time_scores, "time", d$n_group_levels,
      d$n_time_levels, 0, matrix(0L, 0, 0), draws, matrix(0L, 0, 2),
      numeric(0), "n_eff_sqrt", "stouffer", "mid_p", 0, 4, 0,
      values = p$values, value_offsets = p$value_offsets
    )$terms$time
  }
  # each draw's T, computed as if its labels were the observed ones
  T_b <- vapply(seq_len(ncol(td)), function(b) {
    time_T(td[, b], td[, b, drop = FALSE])$T_obs
  }, numeric(1))
  null <- time_T(d$time_code, td)
  expect_equal(null$T_null_mean, mean(T_b), tolerance = 1e-12)
  expect_equal(null$T_null_sd, stats::sd(T_b), tolerance = 1e-12)
})

test_that("compute_delta2() reads probabilities as expected prevalence", {
  samples <- .dv_samples()
  samples <- samples[samples$timepoint != "T3", ]
  V <- .dv_values(nrow(samples), 6, seed = 9)
  df <- .dv_long(samples, V)

  set.seed(1)
  res <- compute_delta2(df,
    rank_cols = "peptide_id", group_cols = "group", value_col = "p_hit",
    time_col = "timepoint", B_permutations = 200L
  )
  expect_identical(res$meta$value_type, "probability")
  expect_true(all(is.finite(c(res$terms$p_group, res$terms$p_time))))

  # group: mean over subjects of the subject's mean probability
  subj_mean <- stats::aggregate(
    p_hit ~ peptide_id + subject_id + group, df, mean
  )
  ref <- stats::aggregate(p_hit ~ peptide_id + group, subj_mean, mean)
  got <- res$peptides[res$peptides$factor == "group", ]
  got <- got[order(got$level, got$peptide_id), ]
  ref <- ref[order(ref$group, ref$peptide_id), ]
  expect_equal(got$prevalence, ref$p_hit, tolerance = 1e-12)
  # time: mean probability over the timepoint's samples
  ref_t <- stats::aggregate(p_hit ~ peptide_id + timepoint, df, mean)
  got_t <- res$peptides[res$peptides$factor == "time", ]
  got_t <- got_t[order(got_t$level, got_t$peptide_id), ]
  ref_t <- ref_t[order(ref_t$timepoint, ref_t$peptide_id), ]
  expect_equal(got_t$prevalence, ref_t$p_hit, tolerance = 1e-12)

  df$exist <- as.integer(df$p_hit > 0.5)
  set.seed(1)
  res_bin <- compute_delta2(df,
    rank_cols = "peptide_id", group_cols = "group", time_col = "timepoint",
    B_permutations = 200L
  )
  expect_identical(res_bin$meta$value_type, "binary")
})

test_that("value_col must hold one value in [0, 1] per sample and peptide", {
  samples <- .dv_samples()
  df <- .dv_long(samples, .dv_values(nrow(samples), 3, seed = 2))
  run <- function(d) {
    compute_delta2(d,
      rank_cols = "peptide_id", group_cols = "group", value_col = "p_hit",
      B_permutations = 100L
    )
  }
  counts <- df
  counts$p_hit <- counts$p_hit * 40
  expect_error(run(counts), "above 1")
  neg <- df
  neg$p_hit[3] <- -0.2
  expect_error(run(neg), "non-negative")
  dup <- rbind(df, df[df$p_hit > 0, ][1, ])
  expect_error(run(dup), "one value per sample and peptide")
})
