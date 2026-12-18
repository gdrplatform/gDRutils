# Fit slicing on several columns: apply_fit() and apply_fits() split each cell by every
# column of slicing_cols (the first filtered by slicing_values, the others over the
# values present). One column must behave exactly as before.

# ---- the earlier single-column wrapper, verbatim from gDRutils 1.13.15 -------------------
# Kept as the reference of "exactly as before"; apply_fit() runs it in place of the
# current one through a mocked binding.
.legacy_make_fit_wrapper <- function(fit_fn, slicing_cols, slicing_values,
                              on_error, fit_source, fit_args = list()) {
  function(avg_df) {
    avg_dt <- data.table::as.data.table(avg_df)
    results <- list()

    # Determine the actual values to iterate for the primary slicing column.
    # Multi-column slicing is deferred to a future iteration; for the POC the
    # profiles always supply a single slicing column.
    slice_col <- slicing_cols[1L]

    # BumpyMatrix may store slicing columns (e.g. normalization_type) as factors.
    # Coerce to character so subset comparisons and output labels are always strings.
    if (slice_col %in% names(avg_dt) && is.factor(avg_dt[[slice_col]])) {
      avg_dt[, (slice_col) := as.character(get(slice_col))]
    }

    vals <- if (!is.null(slicing_values)) {
      slicing_values
    } else if (slice_col %in% names(avg_dt)) {
      unique(avg_dt[[slice_col]])
    } else {
      NA_character_   # no slicing column present → one call on whole cell
    }

    for (val in vals) {
      sub_dt <- if (slice_col %in% names(avg_dt) && !is.na(val)) {
        avg_dt[avg_dt[[slice_col]] == val, ]
      } else {
        avg_dt
      }

      if (NROW(sub_dt) == 0L) next

      label <- if (!is.na(val)) sprintf("%s=%s", slice_col, val) else "all"
      result_dt <- tryCatch({
        res <- .call_fit_fn(fit_fn, sub_dt, fit_args)
        data.table::as.data.table(as.list(res))
      }, error = function(e) {
        if (on_error == "stop") stop(e)
        warning(sprintf("fit_fn failed for %s: %s", label, conditionMessage(e)))
        NULL
      })

      if (is.null(result_dt)) next

      # Stamp mandatory identifier columns (caller's value always wins)
      result_dt[["fit_source"]] <- fit_source
      if (!is.na(val) && !slice_col %in% names(result_dt)) {
        result_dt[[slice_col]] <- val
      }

      results[[length(results) + 1L]] <- result_dt
    }

    if (length(results) == 0L) {
      data.table::data.table()
    } else {
      data.table::rbindlist(results, fill = TRUE)
    }
  }
}


# ---- helpers ----------------------------------------------------------------------------

# A cell of an assay with three slicing columns, to exercise the generic multi-column slicing (it is not
# the layout of the time-course standard assays, which are sliced on normalization_type and period): RV rows
# at three values of a numeric column named Duration (period NA), GR rows at three windows, two of which
# end at 96 h. The potency changes with Duration, so a fit that pools the slices gives another curve than
# each slice alone.
.tc_conc <- c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10)
.tc_slices <- function() {
  data.table::rbindlist(list(
    data.table::data.table(
      normalization_type = "RV", Duration = c(24, 48, 72), period = NA_character_
    ),
    data.table::data.table(
      normalization_type = "GR", Duration = c(48, 96, 96), period = c("early", "late", "all")
    )
  ))
}

.tc_table <- function(drugs = c("DrugA", "DrugB"), cl = "CL1") {
  slices <- .tc_slices()
  slices[, period_scale := c(1, 1, 1, 1, 1, 1.2)]
  dt <- slices[, list(Concentration = .tc_conc), by = names(slices)]
  dt <- data.table::rbindlist(lapply(drugs, function(d) {
    out <- data.table::copy(dt)
    out[, row := d]
    out
  }))
  dt[, column := cl]
  ec50 <- c(DrugA = 1, DrugB = 0.3)[dt$row] * 24 / dt$Duration * dt$period_scale
  dt[, x := ifelse(
    normalization_type == "RV",
    0.05 + 0.95 / (1 + (Concentration / ec50)^1.5),
    -0.2 + 1.2 / (1 + (Concentration / ec50)^1.5)
  )]
  dt[, x_std := 0]
  dt[, period_scale := NULL]
  data.table::setcolorder(dt, c("row", "column"))
  dt[]
}

.tc_se <- function(dt = .tc_table(), factors = character()) {
  for (f in factors) data.table::set(dt, j = f, value = factor(dt[[f]]))
  data_cols <- setdiff(names(dt), c("row", "column"))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(
    dt[, data_cols, with = FALSE],
    row = dt[["row"]], col = dt[["column"]]
  )
  SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))
}

.assay_dt <- function(se, assay) {
  data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se, assay), row.field = "row", column.field = "column"
  ))
}

# an assay in a form that compares across implementations: no fit_id (it names the
# recipe, which differs between apply_fit and apply_fits), columns in name order,
# factors as character
.norm_assay <- function(se, assay) {
  dt <- .assay_dt(se, assay)
  if ("fit_id" %in% names(dt)) dt[, fit_id := NULL]
  for (j in names(dt)[vapply(dt, is.factor, logical(1))]) {
    data.table::set(dt, j = j, value = as.character(dt[[j]]))
  }
  data.table::setcolorder(dt, sort(names(dt)))
  data.table::setorderv(dt, c("row", "column"))
  dt[]
}

.key_of <- function(dt, cols) {
  do.call(paste, c(lapply(cols, function(cc) {
    v <- as.character(dt[[cc]])
    ifelse(is.na(v), "NA", v)
  }), sep = "|"))
}

# every Metrics row equals a direct call of fit_fn on the rows of its slice
.expect_rows_equal_direct <- function(metrics, input, slice_cols, fit_fn = fit_drug_response_metrics) {
  key_cols <- c("row", "column", slice_cols)
  in_key <- .key_of(input, key_cols)
  for (i in seq_len(NROW(metrics))) {
    r <- metrics[i]
    key <- .key_of(r, key_cols)
    slice_dt <- input[in_key == key, setdiff(names(input), c("row", "column")), with = FALSE]
    expect_gt(NROW(slice_dt), 0L)
    direct <- fit_fn(slice_dt)
    for (nm in names(direct)) {
      expect_equal(
        as.character(r[[nm]]), as.character(direct[[nm]]),
        info = sprintf("column %s of slice %s", nm, key),
        tolerance = 1e-12
      )
    }
  }
}

# Runs expr, muffling the warning of the fit about repeated concentrations, which a slice
# that pools frames gives; expects at least one.
.expect_repeated_conc <- function(expr) {
  n <- 0L
  out <- withCallingHandlers(expr, warning = function(w) {
    if (grepl("repeated concentration", conditionMessage(w))) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    }
  })
  expect_gt(n, 0L)
  out
}

.cheap_fn <- function(dt) list(n = NROW(dt), x_mean = mean(dt[["x"]], na.rm = TRUE))

.apply_fit_legacy <- function(...) {
  testthat::with_mocked_bindings(
    apply_fit(...),
    .make_fit_wrapper = .legacy_make_fit_wrapper,
    .package = "gDRutils"
  )
}

# ---- one column behaves as before ---------------------------------------------------------

test_that("one slicing column: apply_fit equals the single-column implementation on every golden object", {
  skip_if_not_installed("gDRtestData")
  files <- list.files(
    system.file("testdata", package = "gDRtestData"),
    pattern = "^finalMAE_.*\\.qs2$", full.names = TRUE
  )
  expect_gt(length(files), 5L)
  n_checked <- 0L
  for (f in files) {
    suppressWarnings(mae <- qs2::qs_read(f))
    for (exp_nm in names(MultiAssayExperiment::experiments(mae))) {
      se <- mae[[exp_nm]]
      if (!"Averaged" %in% SummarizedExperiment::assayNames(se)) next
      for (sv in list(NULL, "RV", c("GR", "RV"))) {
        new <- apply_fit(se, .cheap_fn, "single-agent", slicing_values = sv,
                         output_assay = "out", fit_source = "ref")
        old <- .apply_fit_legacy(se, .cheap_fn, "single-agent", slicing_values = sv,
                                 output_assay = "out", fit_source = "ref")
        expect_identical(.norm_assay(new, "out"), .norm_assay(old, "out"),
                         info = paste(basename(f), exp_nm, toString(sv)))
        # a slicing column that the data lack drops out: still one column
        withcol <- apply_fit(se, .cheap_fn, "single-agent", slicing_values = sv,
                             slicing_cols = c("normalization_type", "no_such_column"),
                             output_assay = "out", fit_source = "ref")
        expect_identical(.norm_assay(withcol, "out"), .norm_assay(old, "out"),
                         info = paste(basename(f), exp_nm, toString(sv), "absent column"))
        n_checked <- n_checked + 1L
      }
    }
  }
  expect_gt(n_checked, 15L)
})

test_that("one slicing column: apply_fits equals the single-column implementation on every golden object", {
  skip_if_not_installed("gDRtestData")
  files <- list.files(
    system.file("testdata", package = "gDRtestData"),
    pattern = "^finalMAE_.*\\.qs2$", full.names = TRUE
  )
  for (f in files) {
    suppressWarnings(mae <- qs2::qs_read(f))
    for (exp_nm in names(MultiAssayExperiment::experiments(mae))) {
      se <- mae[[exp_nm]]
      if (!"Averaged" %in% SummarizedExperiment::assayNames(se)) next
      new <- apply_fits(se, list(out = .cheap_fn), "single-agent", fit_source = "ref")
      old <- .apply_fit_legacy(se, .cheap_fn, "single-agent", output_assay = "out",
                               fit_source = "ref")
      expect_identical(.norm_assay(new, "out"), .norm_assay(old, "out"),
                       info = paste(basename(f), exp_nm))
    }
  }
})

test_that("one slicing column: the gDR curve fit is unchanged on the small golden object", {
  skip_if_not_installed("gDRtestData")
  suppressWarnings(se_small <- qs2::qs_read(
    system.file("testdata/finalMAE_small.qs2", package = "gDRtestData")
  )[["single-agent"]])
  # the golden data hold flat curves, for which the fit warns (NaNs produced)
  suppressWarnings({
    new <- apply_fit(se_small, fit_drug_response_metrics, "single-agent",
                     input_assay = "Averaged", output_assay = "M", fit_source = "gDR", native = TRUE)
    old <- .apply_fit_legacy(se_small, fit_drug_response_metrics, "single-agent",
                             input_assay = "Averaged", output_assay = "M", fit_source = "gDR", native = TRUE)
    new_s <- apply_fits(se_small, list(M = fit_drug_response_metrics), "single-agent",
                        fit_source = "gDR", native = TRUE)
  })
  expect_identical(.norm_assay(new, "M"), .norm_assay(old, "M"))
  expect_identical(.norm_assay(new_s, "M"), .norm_assay(old, "M"))
  # the recipe records the slicing as before
  recipe <- get_fit_provenance(new, "M", "gDR")
  expect_identical(recipe$slicing_cols, "normalization_type")
})

test_that("one slicing column on a time-course-like cell still pools the other keys", {
  # documents what a single column does, so that the several-column tests below
  # have a visible contrast: one row per normalization_type, all frames in one fit
  se <- .tc_se()
  out <- .expect_repeated_conc(apply_fit(se, fit_drug_response_metrics, "single-agent",
                   slicing_cols = "normalization_type", slicing_values = c("GR", "RV"),
                   output_assay = "Metrics", fit_source = "gDR", native = TRUE))
  m <- .assay_dt(out, "Metrics")
  expect_identical(NROW(m), 4L)  # 2 drugs x 2 normalization types
  expect_false(any(c("Duration", "period") %in% names(m)))
  old <- .expect_repeated_conc(.apply_fit_legacy(se, fit_drug_response_metrics, "single-agent",
                           slicing_cols = "normalization_type", slicing_values = c("GR", "RV"),
                           output_assay = "Metrics", fit_source = "gDR", native = TRUE))
  expect_identical(.norm_assay(out, "Metrics"), .norm_assay(old, "Metrics"))
})

# ---- several columns ----------------------------------------------------------------------

test_that("two slicing columns (normalization_type, Duration): one Metrics row per slice, as a direct fit", {
  input <- .tc_table()
  se <- .tc_se(data.table::copy(input))
  cols <- c("normalization_type", "Duration")
  # the GR 96 h slice pools two windows
  out <- .expect_repeated_conc(apply_fit(se, fit_drug_response_metrics, "single-agent",
                   slicing_cols = cols, slicing_values = c("GR", "RV"),
                   output_assay = "Metrics", fit_source = "gDR", native = TRUE))
  m <- .assay_dt(out, "Metrics")
  # RV at 24, 48, 72 and GR at 48, 96 (the two windows ending at 96 h share a slice here)
  expect_identical(NROW(m), 2L * 5L)
  expect_true(all(cols %in% names(m)))
  expect_identical(
    sort(unique(paste(m$normalization_type, m$Duration))),
    c("GR 48", "GR 96", "RV 24", "RV 48", "RV 72")
  )
  expect_false(anyDuplicated(paste(m$row, m$normalization_type, m$Duration)) > 0L)
  .expect_repeated_conc(.expect_rows_equal_direct(m, input, cols))
})

test_that("three slicing columns (period with NA): one Metrics row per slice, equal to a direct fit", {
  input <- .tc_table()
  se <- .tc_se(data.table::copy(input))
  cols <- c("normalization_type", "Duration", "period")
  out <- apply_fit(se, fit_drug_response_metrics, "single-agent",
                   slicing_cols = cols, slicing_values = c("GR", "RV"),
                   output_assay = "Metrics", fit_source = "gDR", native = TRUE)
  m <- .assay_dt(out, "Metrics")
  expect_identical(NROW(m), 2L * 6L)
  expect_true(all(cols %in% names(m)))
  # period is NA for every RV row and named for every GR row
  expect_true(all(is.na(m[normalization_type == "RV", period])))
  expect_false(any(is.na(m[normalization_type == "GR", period])))
  expect_identical(
    sort(unique(paste(m$normalization_type, m$Duration, m$period))),
    c("GR 48 early", "GR 96 all", "GR 96 late", "RV 24 NA", "RV 48 NA", "RV 72 NA")
  )
  .expect_rows_equal_direct(m, input, cols)

  # the pooled fit is a different number: this is what a single column used to give
  # without a word (probe: xc50 of RV 0.169 against 0.100 at 48 h)
  pooled <- .expect_repeated_conc(apply_fit(se, fit_drug_response_metrics, "single-agent",
                      slicing_cols = "normalization_type", slicing_values = "RV",
                      output_assay = "Metrics", fit_source = "gDR", native = TRUE))
  pm <- .assay_dt(pooled, "Metrics")
  per_frame <- m[normalization_type == "RV" & Duration == 48 & row == "DrugA", xc50]
  expect_length(per_frame, 1L)
  expect_gt(abs(pm[row == "DrugA", xc50] - per_frame), 0.01)
})

test_that("apply_fits slices on several columns as apply_fit does", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  one <- apply_fit(se, fit_drug_response_metrics, "single-agent",
                   slicing_cols = cols, slicing_values = c("GR", "RV"),
                   output_assay = "Metrics", fit_source = "gDR", native = TRUE)
  many <- apply_fits(se, list(Metrics = fit_drug_response_metrics), "single-agent",
                     slicing_cols = cols, slicing_values = c("GR", "RV"),
                     fit_source = "gDR", native = TRUE)
  expect_identical(NROW(.assay_dt(many, "Metrics")), 12L)
  expect_identical(.norm_assay(many, "Metrics"), .norm_assay(one, "Metrics"))

  # several functions and the multi-output pattern: every slice is stamped
  shared <- function(dt) {
    m <- mean(dt$x)
    list(a_assay = list(a = m), b_assay = list(b = 2 * m))
  }
  out <- apply_fits(se, list(a_assay = shared, b_assay = shared, n_assay = .cheap_fn),
                    "single-agent", slicing_cols = cols, slicing_values = c("GR", "RV"),
                    fit_source = "shared")
  for (assay_nm in c("a_assay", "b_assay", "n_assay")) {
    rows <- .assay_dt(out, assay_nm)
    expect_identical(NROW(rows), 12L, info = assay_nm)
    expect_true(all(cols %in% names(rows)), info = assay_nm)
    expect_identical(sum(is.na(rows$period)), 6L, info = assay_nm)
  }
  expect_equal(.assay_dt(out, "b_assay")$b, 2 * .assay_dt(out, "a_assay")$a)
})

test_that("slicing_values filters the first column only; the other columns iterate what is present", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  out <- apply_fit(se, .cheap_fn, "single-agent", slicing_cols = cols,
                   slicing_values = "GR", output_assay = "out", fit_source = "s")
  m <- .assay_dt(out, "out")
  expect_true(all(m$normalization_type == "GR"))
  expect_identical(NROW(m), 2L * 3L)
  expect_identical(sort(unique(m$period)), c("all", "early", "late"))

  # NULL: every value found, in order of first appearance, NA included
  out_all <- apply_fit(se, .cheap_fn, "single-agent", slicing_cols = cols,
                       slicing_values = NULL, output_assay = "out", fit_source = "s")
  expect_identical(NROW(.assay_dt(out_all, "out")), 12L)
  # n is the number of rows of the slice: the number of concentrations
  expect_true(all(.assay_dt(out_all, "out")$n == length(.tc_conc)))
})

test_that("a slicing column the data lack drops out; one present with factors is sliced as character", {
  input <- .tc_table()
  cols <- c("normalization_type", "Duration", "period", "no_such_column")
  out <- apply_fit(.tc_se(data.table::copy(input)), .cheap_fn, "single-agent",
                   slicing_cols = cols, slicing_values = c("GR", "RV"),
                   output_assay = "out", fit_source = "s")
  m <- .assay_dt(out, "out")
  expect_identical(NROW(m), 12L)
  expect_false("no_such_column" %in% names(m))

  fac <- apply_fit(.tc_se(data.table::copy(input), factors = c("normalization_type", "period")),
                   .cheap_fn, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "s")
  expect_identical(.norm_assay(fac, "out"), .norm_assay(out, "out"))
  fac_s <- apply_fits(.tc_se(data.table::copy(input), factors = c("normalization_type", "period")),
                      list(out = .cheap_fn), "single-agent", slicing_cols = cols,
                      slicing_values = c("GR", "RV"), fit_source = "s")
  expect_identical(.norm_assay(fac_s, "out"), .norm_assay(out, "out"))
  # the slicing values written to the output are strings, not the factor codes of the input
  for (res in list(fac, fac_s)) {
    expect_type(.assay_dt(res, "out")$period, "character")
    expect_type(.assay_dt(res, "out")$normalization_type, "character")
  }
})

test_that("a column the fit function returns itself is not overwritten by the slice value", {
  fn <- function(dt) list(Duration = -1, n = NROW(dt))
  out <- apply_fit(.tc_se(), fn, "single-agent",
                   slicing_cols = c("normalization_type", "Duration"),
                   slicing_values = "RV", output_assay = "out", fit_source = "s")
  m <- .assay_dt(out, "out")
  expect_true(all(m$Duration == -1))
  expect_identical(NROW(m), 2L * 3L)
})

# ---- empty and failing slices -------------------------------------------------------------

test_that("empty slices are skipped as before, with one or several columns", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  # a value of the first column that no cell holds: nothing is fitted, the SE is returned unchanged
  for (sc in list("normalization_type", cols)) {
    expect_identical(
      apply_fit(se, .cheap_fn, "single-agent", slicing_cols = sc, slicing_values = "NGR",
                output_assay = "out", fit_source = "s"),
      se
    )
    expect_identical(
      apply_fits(se, list(out = .cheap_fn), "single-agent", slicing_cols = sc,
                 slicing_values = "NGR", fit_source = "s"),
      se
    )
  }
  # a value present in one cell only: the other cell gives no row, no error
  dt <- .tc_table()
  dt <- dt[!(row == "DrugB" & normalization_type == "GR")]
  out <- apply_fit(.tc_se(dt), .cheap_fn, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "s")
  m <- .assay_dt(out, "out")
  expect_identical(table(m$row, m$normalization_type)["DrugA", "GR"], 3L)
  expect_identical(sum(m$row == "DrugB" & m$normalization_type == "GR"), 0L)
  expect_identical(sum(m$row == "DrugB" & m$normalization_type == "RV"), 3L)
})

test_that("a failing slice is skipped with a warning that names the slice, the others are kept", {
  cols <- c("normalization_type", "Duration", "period")
  failing <- function(dt) {
    if (dt$normalization_type[1L] == "RV" && dt$Duration[1L] == 48) stop("boom")
    list(n = NROW(dt))
  }
  expect_warning(
    out <- apply_fit(.tc_se(), failing, "single-agent", slicing_cols = cols,
                     slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "s"),
    "normalization_type=RV, Duration=48, period=NA: boom"
  )
  expect_identical(NROW(.assay_dt(out, "out")), 2L * 5L)
  expect_error(
    apply_fit(.tc_se(), failing, "single-agent", slicing_cols = cols,
              slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "s",
              on_error = "stop"),
    "boom"
  )
  expect_warning(
    out2 <- apply_fits(.tc_se(), list(out = failing), "single-agent", slicing_cols = cols,
                       slicing_values = c("GR", "RV"), fit_source = "s"),
    "fit_fn 'out' failed for normalization_type=RV, Duration=48, period=NA"
  )
  expect_identical(NROW(.assay_dt(out2, "out")), 2L * 5L)
})

# ---- the upsert key -----------------------------------------------------------------------

test_that("merge: a second call with several slicing columns replaces its own slices, NA period included", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  fn_first <- function(dt) list(val = 1)
  fn_second <- function(dt) list(val = 9.9)
  se1 <- apply_fit(se, fn_first, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "src")
  expect_identical(NROW(.assay_dt(se1, "out")), 12L)

  # the same call again: idempotent, no duplicated key
  again <- apply_fit(se1, fn_first, "single-agent", slicing_cols = cols,
                     slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "src")
  expect_identical(NROW(.assay_dt(again, "out")), 12L)
  expect_identical(.norm_assay(again, "out"), .norm_assay(se1, "out"))

  # another value for the RV slices only: the RV rows (period NA) are replaced, not
  # duplicated, and the GR rows keep their value
  se2 <- apply_fit(se1, fn_second, "single-agent", slicing_cols = cols,
                   slicing_values = "RV", output_assay = "out", fit_source = "src",
                   merge = "merge")
  m <- .assay_dt(se2, "out")
  expect_identical(NROW(m), 12L)
  expect_true(all(m[normalization_type == "RV", val] == 9.9))
  expect_true(all(m[normalization_type == "GR", val] == 1))
  expect_false(anyDuplicated(m[, c("row", "column", "fit_source", cols), with = FALSE]) > 0L)

  # a second call through apply_fits behaves the same
  se3 <- apply_fits(se1, list(out = fn_second), "single-agent", slicing_cols = cols,
                    slicing_values = "GR", fit_source = "src", merge = "merge")
  m3 <- .assay_dt(se3, "out")
  expect_identical(NROW(m3), 12L)
  expect_true(all(m3[normalization_type == "GR", val] == 9.9))
  expect_true(all(m3[normalization_type == "RV", val] == 1))
})

test_that("merge: another fit_source is appended, replace overwrites the whole assay", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  fn_first <- function(dt) list(val = 1)
  fn_second <- function(dt) list(val = 2)
  se1 <- apply_fit(se, fn_first, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "a")
  se2 <- apply_fit(se1, fn_second, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "b")
  m <- .assay_dt(se2, "out")
  expect_identical(NROW(m), 24L)
  expect_identical(sort(unique(m$fit_source)), c("a", "b"))
  expect_true(all(m[fit_source == "a", val] == 1))
  expect_true(all(m[fit_source == "b", val] == 2))

  se3 <- apply_fit(se2, fn_second, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "out", fit_source = "c",
                   merge = "replace")
  m3 <- .assay_dt(se3, "out")
  expect_identical(NROW(m3), 12L)
  expect_identical(unique(m3$fit_source), "c")
})

test_that("merge: slices of the same fit_source with other values of a slicing column are kept", {
  # the upsert key holds every slicing column: refitting one Duration does not
  # remove the other Durations of the same normalization type
  cols <- c("normalization_type", "Duration")
  fn_first <- function(dt) list(val = 1)
  fn_second <- function(dt) list(val = 5)
  se1 <- apply_fit(.tc_se(), fn_first, "single-agent", slicing_cols = cols,
                   slicing_values = "RV", output_assay = "out", fit_source = "src")
  expect_identical(NROW(.assay_dt(se1, "out")), 6L)

  # the same SE dimensions, with the 48 h frame of RV only
  se_48 <- .tc_se(.tc_table()[normalization_type == "RV" & Duration == 48])
  SummarizedExperiment::assay(se_48, "out") <- SummarizedExperiment::assay(se1, "out")
  for (fun in c("apply_fit", "apply_fits")) {
    merged <- if (fun == "apply_fit") {
      apply_fit(se_48, fn_second, "single-agent", slicing_cols = cols,
                slicing_values = "RV", output_assay = "out", fit_source = "src")
    } else {
      apply_fits(se_48, list(out = fn_second), "single-agent", slicing_cols = cols,
                 slicing_values = "RV", fit_source = "src")
    }
    mm <- .assay_dt(merged, "out")
    expect_identical(NROW(mm), 6L, info = fun)
    expect_true(all(mm[Duration == 48, val] == 5), info = fun)
    expect_true(all(mm[Duration != 48, val] == 1), info = fun)
  }
})

test_that("a slicing column that is NA in every slice is still written and is part of the key", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  fn_first <- function(dt) list(val = 1)
  fn_second <- function(dt) list(val = 2)
  for (fun in c("apply_fit", "apply_fits")) {
    fit <- function(x, fn) {
      if (fun == "apply_fit") {
        apply_fit(x, fn, "single-agent", slicing_cols = cols, slicing_values = "RV",
                  output_assay = "out", fit_source = "src")
      } else {
        apply_fits(x, list(out = fn), "single-agent", slicing_cols = cols,
                   slicing_values = "RV", fit_source = "src")
      }
    }
    one <- fit(se, fn_first)
    m <- .assay_dt(one, "out")
    expect_identical(NROW(m), 6L, info = fun)
    expect_true("period" %in% names(m), info = fun)
    expect_true(all(is.na(m$period)), info = fun)
    two <- fit(one, fn_second)
    m2 <- .assay_dt(two, "out")
    expect_identical(NROW(m2), 6L, info = fun)
    expect_true(all(m2$val == 2), info = fun)
  }
})

test_that("a several-column fit can be reproduced from its provenance", {
  se <- .tc_se()
  cols <- c("normalization_type", "Duration", "period")
  out <- apply_fit(se, fit_drug_response_metrics, "single-agent", slicing_cols = cols,
                   slicing_values = c("GR", "RV"), output_assay = "Metrics", fit_source = "gDR", native = TRUE)
  recipe <- get_fit_provenance(out, "Metrics", "gDR")
  expect_identical(recipe$slicing_cols, cols)
  refit <- refit_from_provenance(out, "Metrics", "gDR")
  expect_identical(NROW(.assay_dt(refit, "Metrics")), 12L)
  expect_identical(.norm_assay(refit, "Metrics"), .norm_assay(out, "Metrics"))
})
