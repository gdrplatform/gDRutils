suppressWarnings(
  se_small <- qs2::qs_read(
    system.file("testdata/finalMAE_small.qs2", package = "gDRtestData")
  )[["single-agent"]]
)

# Simple fit_fn that returns a fixed named list
simple_fit_fn <- function(dt) {
  list(x_mean = mean(dt[["x"]], na.rm = TRUE), ec50 = 1e-6)
}

# Helper to build a minimal SE for testing — avoids repeating CJ + split + SE pattern
.build_test_se <- function(drug_ids = "DRUG_A",
                           cl_ids = "CL_1",
                           norm_types = c("GR", "RV"),
                           conc_vals = c(0.01, 0.1, 1.0),
                           x_col = "x",
                           seed = 42L,
                           x_min = 0,
                           x_max = 1) {
  avg_rows <- data.table::CJ(
    row = drug_ids,
    column = cl_ids,
    normalization_type = norm_types,
    Concentration = conc_vals
  )
  set.seed(seed)
  avg_rows[, (x_col) := runif(.N, min = x_min, max = x_max)]

  data_cols <- setdiff(names(avg_rows), c("row", "column"))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(
    avg_rows[, data_cols, with = FALSE],
    row = avg_rows[["row"]],
    col = avg_rows[["column"]]
  )
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(Averaged = bumpy)
  )
  list(se = se, avg_rows = avg_rows)
}


test_that("apply_fit_to_se validates inputs correctly", {
  expect_error(
    apply_fit_to_se("not_an_se", simple_fit_fn),
    regexp = "se"
  )
  expect_error(
    apply_fit_to_se(se_small, "not_a_function"),
    regexp = "fit_fn"
  )
  expect_error(
    apply_fit_to_se(se_small, simple_fit_fn, normalization_types = character(0)),
    regexp = "normalization_types|slicing_values"
  )
  expect_error(
    apply_fit_to_se(se_small, simple_fit_fn, averaged_assay = "BOGUS"),
    regexp = "assay is required"
  )
  expect_error(
    apply_fit_to_se(se_small, simple_fit_fn, merge = "bad_value"),
    regexp = "merge"
  )
  expect_error(
    apply_fit_to_se(se_small, simple_fit_fn, on_error = "bad_value"),
    regexp = "on_error"
  )
})


test_that("apply_fit_to_se iterates over all (drug x cell line x normalization_type) triplets", {
  n_drugs <- NROW(se_small)
  n_cls <- NCOL(se_small)
  norm_types <- c("GR", "RV")

  call_log <- list()
  log_fn <- function(dt) {
    call_log[[length(call_log) + 1L]] <<- unique(dt[["normalization_type"]])
    list(x_mean = 0.5, ec50 = 1e-6)
  }

  suppressWarnings(result_se <- apply_fit_to_se(se_small, log_fn,
    normalization_types = norm_types, fit_source = "test"))

  # Called once per triplet (skipping empties)
  expect_lte(length(call_log), n_drugs * n_cls * length(norm_types))
  # Each call received only one normalization_type value
  lapply(call_log, function(nt) expect_length(nt, 1L))

  metrics_df <- convert_se_assay_to_dt(result_se, "Metrics",
    include_metadata = FALSE)
  new_rows <- metrics_df[metrics_df[["fit_source"]] == "test", ]
  # One row per norm_type per non-empty triplet
  expect_equal(
    sort(unique(new_rows[["normalization_type"]])),
    sort(norm_types)
  )
})


test_that("apply_fit_to_se filters by normalization_type before calling fit_fn", {
  # fit_fn receives only rows matching the requested normalization_type
  seen_types <- character(0)
  check_fn <- function(dt) {
    seen_types <<- c(seen_types, as.character(unique(dt[["normalization_type"]])))
    list(x_mean = 0.5)
  }

  suppressWarnings(apply_fit_to_se(se_small, check_fn,
    normalization_types = "GR", fit_source = "chk"))

  expect_true(all(seen_types == "GR"))
})


test_that("apply_fit_to_se calls fit_fn exactly once per triplet on a fully-populated SE", {
  drug_ids <- c("DRUG_A", "DRUG_B")
  cl_ids <- c("CL_1", "CL_2")
  norm_types <- c("GR", "RV")
  built <- .build_test_se(drug_ids, cl_ids, norm_types, c(0.1, 1.0, 10.0), seed = 7L)
  ctrl_se <- built$se

  call_count <- 0L
  count_fn <- function(dt) {
    call_count <<- call_count + 1L
    list(metric1 = 1.0)
  }

  n_expected <- length(drug_ids) * length(cl_ids) * length(norm_types)
  suppressWarnings(apply_fit_to_se(ctrl_se, count_fn,
    normalization_types = norm_types, fit_source = "exact_count_test"))

  expect_equal(call_count, n_expected)
})


test_that("apply_fit_to_se passes Averaged assay columns unmodified to fit_fn", {
  # Build a minimal SE with a custom data column to verify fit_fn receives
  # exactly those columns (no extras, no omissions).
  norm_types <- c("GR", "RV")
  built <- .build_test_se(
    drug_ids = "DRUG_X", cl_ids = "CL_X",
    norm_types = norm_types, conc_vals = c(0.01, 0.1, 1.0),
    x_col = "viability"
  )
  col_se <- built$se
  data_cols <- setdiff(names(built$avg_rows), c("row", "column"))

  captured_cols <- list()
  col_fn <- function(dt) {
    captured_cols[[length(captured_cols) + 1L]] <<- sort(names(dt))
    list(metric_a = 1.0)
  }

  suppressWarnings(apply_fit_to_se(col_se, col_fn,
    normalization_types = norm_types, fit_source = "col_check_test"))

  expected_cols <- sort(data_cols)
  expect_true(length(captured_cols) > 0L)
  lapply(captured_cols, function(cols) {
    expect_equal(cols, expected_cols)
  })
})


test_that("apply_fit_to_se records fit_source and normalization_type in output", {
  suppressWarnings(result_se <- apply_fit_to_se(se_small, simple_fit_fn,
    normalization_types = c("GR", "RV"), fit_source = "my_fit"))

  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  new_rows <- metrics_df[
    !is.na(metrics_df[["fit_source"]]) & metrics_df[["fit_source"]] == "my_fit",
  ]
  expect_true(NROW(new_rows) > 0L)
  expect_true(all(new_rows[["fit_source"]] == "my_fit"))
  expect_true(all(new_rows[["normalization_type"]] %in% c("GR", "RV")))
})


test_that("apply_fit_to_se on_error='warn' emits warning and skips failed triplet", {
  err_fn <- function(dt) stop("deliberate test error")

  warnings_caught <- character(0)
  result_se <- withCallingHandlers(
    apply_fit_to_se(se_small, err_fn, on_error = "warn"),
    warning = function(w) {
      warnings_caught <<- c(warnings_caught, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  # Warnings emitted for each failing triplet
  expect_true(length(warnings_caught) > 0L)
  expect_true(any(grepl("deliberate test error", warnings_caught)))

  # No new custom rows written (all triplets failed)
  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  expect_false("custom" %in% metrics_df[["fit_source"]])
})


test_that("apply_fit_to_se on_error='stop' propagates error immediately", {
  err_fn <- function(dt) stop("deliberate stop error")

  expect_error(
    apply_fit_to_se(se_small, err_fn, on_error = "stop"),
    regexp = "deliberate stop error"
  )
})


test_that("apply_fit_to_se merge='merge' is idempotent for same fit_source+normalization_type", {
  suppressWarnings(result_se1 <- apply_fit_to_se(se_small, simple_fit_fn,
    fit_source = "idempotent_test"))
  suppressWarnings(result_se2 <- apply_fit_to_se(result_se1, simple_fit_fn,
    fit_source = "idempotent_test"))

  metrics1 <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se1, "Metrics"),
    row.field = "row", column.field = "column"
  )
  metrics2 <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se2, "Metrics"),
    row.field = "row", column.field = "column"
  )

  expect_equal(NROW(metrics1), NROW(metrics2))
  test_rows1 <- metrics1[
    !is.na(metrics1[["fit_source"]]) &
      metrics1[["fit_source"]] == "idempotent_test",
  ]
  test_rows2 <- metrics2[
    !is.na(metrics2[["fit_source"]]) &
      metrics2[["fit_source"]] == "idempotent_test",
  ]
  expect_equal(NROW(test_rows1), NROW(test_rows2))
})


test_that("apply_fit_to_se merge='merge' preserves rows with a different fit_source", {
  existing_fit_source <- "gDR"

  suppressWarnings(result_se <- apply_fit_to_se(se_small, simple_fit_fn,
    fit_source = "new_fit"))

  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  expect_true(existing_fit_source %in% metrics_df[["fit_source"]])
  expect_true("new_fit" %in% metrics_df[["fit_source"]])
})


test_that("apply_fit_to_se merge='replace' overwrites the Metrics assay but its gDR rows", {
  suppressWarnings({
    with_other <- apply_fit_to_se(se_small, simple_fit_fn, fit_source = "other_fit")
    result_se <- apply_fit_to_se(with_other, simple_fit_fn, merge = "replace", fit_source = "replace_fit")
  })

  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  # the rows of the other custom fit are gone, the native gDR rows stay
  fit_sources <- unique(metrics_df[["fit_source"]])
  expect_setequal(fit_sources, c("gDR", "replace_fit"))
  before <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se_small, "Metrics"))
  expect_identical(sum(metrics_df[["fit_source"]] == "gDR"), sum(before[["fit_source"]] == "gDR"))
})


test_that("fit_source 'gDR' is reserved for the native fits", {
  msg <- "reserved for the fits of the gDR pipeline"
  expect_error(apply_fit(se_small, simple_fit_fn, "single-agent", output_assay = "Metrics", fit_source = "gDR"),
               msg)
  expect_error(apply_fits(se_small, list(Metrics = simple_fit_fn), "single-agent", fit_source = "gDR"), msg)
  expect_error(apply_fit_to_se(se_small, simple_fit_fn, fit_source = "gDR"), msg)
  expect_error(apply_fit(se_small, simple_fit_fn, "single-agent", output_assay = "Metrics", fit_source = "x",
                         native = NA), "native")

  # the pipeline writes them with native = TRUE
  out <- suppressWarnings(apply_fit(se_small, simple_fit_fn, "single-agent", output_assay = "Metrics",
                                    merge = "replace", fit_source = "gDR", native = TRUE))
  dt <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(out, "Metrics"))
  expect_identical(unique(dt[["fit_source"]]), "gDR")
})


test_that("a replace by a custom fit keeps the native rows and their recipe", {
  native <- suppressWarnings(apply_fit(se_small, simple_fit_fn, "single-agent", output_assay = "Metrics",
                                       merge = "replace", fit_source = "gDR", native = TRUE))
  native_id <- unique(BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(native, "Metrics"))$fit_id)
  custom_fn <- function(dt) list(x_mean = 0)
  out <- suppressWarnings(apply_fit(native, custom_fn, "single-agent", output_assay = "Metrics",
                                    merge = "replace", fit_source = "custom"))
  dt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(out, "Metrics")))
  expect_setequal(unique(dt$fit_source), c("gDR", "custom"))
  expect_identical(unique(dt[fit_source == "gDR", fit_id]), native_id)
  expect_true(native_id %in% names(get_SE_provenance(out)$fits$Metrics))
  expect_identical(get_fit_recipe(out, "Metrics", native_id)$fit_source, "gDR")

  # a native replace overwrites the whole assay, the custom rows and their recipe included
  again <- suppressWarnings(apply_fit(out, simple_fit_fn, "single-agent", output_assay = "Metrics",
                                      merge = "replace", fit_source = "gDR", native = TRUE))
  dt2 <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(again, "Metrics"))
  expect_identical(unique(dt2$fit_source), "gDR")
  recipes <- get_SE_provenance(again)$fits$Metrics
  expect_identical(unique(vapply(recipes, `[[`, character(1), "fit_source")), "gDR")
})


test_that("apply_fit_to_se warns for missing response_metrics columns in fit_fn output", {
  # fit_fn returns a list with none of the standard response_metrics columns
  incomplete_fn <- function(dt) list(my_custom_metric = 42)

  expect_warning(
    apply_fit_to_se(se_small, incomplete_fn, fit_source = "incomplete"),
    regexp = "missing"
  )
})


test_that("apply_fit_to_se returns unchanged se when no triplets produce results", {
  # Use a normalization_type that does not exist in the data so all sub_dt
  # are empty and the function returns the SE unchanged.
  result_se <- suppressWarnings(apply_fit_to_se(se_small, simple_fit_fn,
    normalization_types = "NONEXISTENT", fit_source = "empty_test"))

  # Metrics assay should be identical to the original (no new rows written)
  orig_metrics <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se_small, "Metrics"),
    row.field = "row", column.field = "column"
  )
  result_metrics <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  expect_equal(NROW(orig_metrics), NROW(result_metrics))
  expect_false("empty_test" %in% result_metrics[["fit_source"]])
})


test_that("apply_fit_to_se creates Metrics assay when not present", {
  no_metrics_se <- se_small
  SummarizedExperiment::assay(no_metrics_se, "Metrics") <- NULL

  suppressWarnings(result_se <- apply_fit_to_se(no_metrics_se, simple_fit_fn,
    fit_source = "new_metrics"))

  expect_true("Metrics" %in% SummarizedExperiment::assayNames(result_se))
  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row", column.field = "column"
  )
  expect_true("new_metrics" %in% metrics_df[["fit_source"]])
})


test_that("apply_fit_to_se end-to-end integration: minimal SE, trivial fit_fn, Metrics assay verified", {
  drug_ids <- c("DRUG_A", "DRUG_B")
  cl_ids <- c("CL_1", "CL_2")
  norm_types <- c("GR", "RV")
  conc_vals <- c(0.1, 0.3, 1.0, 3.0, 10.0)

  built <- .build_test_se(drug_ids, cl_ids, norm_types, conc_vals,
    seed = 42L, x_min = 0.3, x_max = 1.0)
  minimal_se <- built$se
  avg_rows <- built$avg_rows

  trivial_fit_fn <- function(dt) {
    list(x_mean = mean(dt[["x"]], na.rm = TRUE), ec50 = 1e-6)
  }

  result_se <- suppressWarnings(
    apply_fit_to_se(
      minimal_se,
      trivial_fit_fn,
      normalization_types = norm_types,
      fit_source = "integration_test"
    )
  )

  expect_true(is(result_se, "SummarizedExperiment"))
  expect_true("Metrics" %in% SummarizedExperiment::assayNames(result_se))

  metrics_df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(result_se, "Metrics"),
    row.field = "row",
    column.field = "column"
  )

  our_rows <- metrics_df[
    !is.na(metrics_df[["fit_source"]]) &
      metrics_df[["fit_source"]] == "integration_test",
  ]

  # One row per (drug × cell line × normalization_type) triplet: 2×2×2 = 8
  n_expected <- length(drug_ids) * length(cl_ids) * length(norm_types)
  expect_equal(NROW(our_rows), n_expected)

  # fit_source correctly stamped on every row.
  expect_true(all(our_rows[["fit_source"]] == "integration_test"))

  # Both normalization_types present in output.
  expect_equal(
    sort(unique(as.character(our_rows[["normalization_type"]]))),
    sort(norm_types)
  )

  # fit_fn output columns are present.
  expect_true("x_mean" %in% names(our_rows))
  expect_true("ec50" %in% names(our_rows))

  # ec50 is always 1e-6; x_mean is non-NA.
  expect_true(all(!is.na(our_rows[["x_mean"]])))
  expect_true(all(as.numeric(our_rows[["ec50"]]) == 1e-6))

  # Spot-check: x_mean for DRUG_A × CL_1 × GR matches the hand-computed mean.
  sub_dt <- avg_rows[
    row == "DRUG_A" & column == "CL_1" & normalization_type == "GR"
  ]
  expected_mean_val <- mean(sub_dt[["x"]])

  obs_mean_val <- as.numeric(
    our_rows[
      our_rows[["row"]] == "DRUG_A" &
        our_rows[["column"]] == "CL_1" &
        our_rows[["normalization_type"]] == "GR",
    ][["x_mean"]]
  )
  expect_equal(obs_mean_val, expected_mean_val, tolerance = 1e-10)
})


####
# fit_drug_response_metrics tests
####

test_that("fit_drug_response_metrics returns named list with expected fields", {
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = "RV"
  )
  result <- fit_drug_response_metrics(dt)

  expect_true(is.list(result))
  expected_names <- c("normalization_type", "x_mean", "x_AOC",
                      "N_conc", "maxlog10Concentration", "ec50", "xc50",
                      "h", "r2", "x_0", "x_inf", "fit_type")
  expect_true(all(expected_names %in% names(result)))
  expect_equal(result$normalization_type, "RV")
  expect_equal(result$N_conc, 5L)
  # 3-param model: x_0 fixed at 1, fit_type matches fit_SE
  expect_equal(result$x_0, 1)
  expect_equal(result$fit_type, "DRC3pHillFitModelFixS0")
})


test_that("fit_drug_response_metrics returns NA metrics for all-NA input", {
  dt <- data.table::data.table(
    Concentration = c(0.1, 1, 10),
    x = c(NA_real_, NA_real_, NA_real_),
    normalization_type = "GR"
  )
  result <- fit_drug_response_metrics(dt)

  expect_equal(result$fit_type, "DRCTooFewPointsToFit")
  expect_true(is.na(result$xc50))
  expect_true(is.na(result$h))
  expect_equal(result$N_conc, 0L)
})


test_that("fit_drug_response_metrics uses GR priors for GR normalization", {
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = "GR"
  )
  result <- fit_drug_response_metrics(dt)

  expect_equal(result$normalization_type, "GR")
  expect_true(result$fit_type %in% c("DRC3pHillFitModelFixS0", "DRCInvalidFitResult"))
})


# nolint start: ticket_ref_linter.
test_that("fit_drug_response_metrics handles factor normalization_type (regression: GDR-3352)", {
# nolint end
  # Averaged assay stores normalization_type as a factor; reading [1] from a factor
  # returns the integer level code, not the label. as.character() prevents this.
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = factor("GR", levels = c("RV", "GR"))
  )
  result <- fit_drug_response_metrics(dt)
  expect_equal(result$normalization_type, "GR")
})


test_that("fit_drug_response_metrics_4p uses 4-param model (x_0 free)", {
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = "RV"
  )
  result3 <- fit_drug_response_metrics(dt)
  result4 <- fit_drug_response_metrics_4p(dt)

  expect_equal(result3$fit_type, "DRC3pHillFitModelFixS0")
  expect_equal(result4$fit_type, "DRC4pHillFitModel")
  # 3-param: x_0 fixed; 4-param: x_0 fitted (may differ from 1)
  expect_equal(result3$x_0, 1)
  expect_true(is.numeric(result4$x_0))
  # Both should have same data-derived columns
  expect_equal(result3$N_conc, result4$N_conc)
  expect_equal(result3$maxlog10Concentration, result4$maxlog10Concentration)
})


test_that("fit_drug_response_metrics x_mean is model-predicted (not arithmetic mean)", {
  x_vals <- c(0.9, 0.7, 0.5, 0.3, 0.1)
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = x_vals,
    normalization_type = "RV"
  )
  result <- fit_drug_response_metrics(dt)

  # x_mean is predicted from the fitted curve (matches fit_SE / logisticFit)
  expect_true(is.numeric(result$x_mean))
  expect_equal(result$x_AOC, 1 - result$x_mean)
  # Should be close to arithmetic mean but not necessarily identical
  expect_lt(abs(result$x_mean - mean(x_vals)), 0.3)
})


test_that("fit_drug_response_metrics does not fit a curve to too few concentrations", {
  # Fewer unique concentrations than n_point_cutoff: no curve parameters, and xc50
  # only when every response is on the same side of 50%
  too_few <- function(x_vals) {
    dt <- data.table::data.table(Concentration = c(0.1, 1), x = x_vals, normalization_type = "RV")
    fit_drug_response_metrics(dt)
  }
  result_high <- too_few(c(0.9, 0.8))
  expect_equal(result_high$fit_type, "DRCTooFewPointsToFit")
  expect_true(all(is.na(c(result_high$ec50, result_high$h, result_high$x_inf, result_high$r2))))
  # All x > 0.5 — the response never reaches 50%, so xc50 is +Inf
  expect_equal(result_high$xc50, Inf)
  # All x <= 0.5 — already past 50% at the lowest dose, so xc50 is -Inf
  expect_equal(too_few(c(0.3, 0.1))$xc50, -Inf)

  # A clear response measured at two doses must not be reported as inactive: before,
  # this was a constant fit with xc50 = Inf from the mean of 0.55
  result_mixed <- too_few(c(0.9, 0.2))
  expect_equal(result_mixed$fit_type, "DRCTooFewPointsToFit")
  expect_true(is.na(result_mixed$xc50))
  expect_equal(result_mixed$x_mean, 0.55)
})


test_that("constant fit derives the xc50 sign from the mean, matching logisticFit", {
  # Same contract as :.set_mean_params(): sign follows the mean normalized
  # value. A flat, inactive response must not be reported as maximally potent.
  constant_fit_xc50 <- function(x_vals) {
    dt <- data.table::data.table(
      Concentration = c(0.001, 0.01, 0.1, 1, 10),
      x = x_vals,
      normalization_type = "RV"
    )
    res <- purrr::quietly(fit_drug_response_metrics)(dt)$result
    expect_equal(res$fit_type, "DRCConstantFitResult")
    res$xc50
  }

  # a single response value: nothing to fit
  expect_equal(constant_fit_xc50(rep(1, 5)), Inf)
  expect_equal(constant_fit_xc50(rep(0.51, 5)), Inf)
  # boundary: 0.5 counts as reached, so the sign flips here and not above
  expect_equal(constant_fit_xc50(rep(0.5, 5)), -Inf)
  expect_equal(constant_fit_xc50(rep(0.49, 5)), -Inf)
  expect_equal(constant_fit_xc50(rep(0, 5)), -Inf)
  # a fit that is not significant: the sign follows the mean, 0.55 and 0.45 here
  expect_equal(constant_fit_xc50(c(0.9, 0.2, 0.9, 0.2, 0.55)), Inf)
  expect_equal(constant_fit_xc50(c(0.8, 0.1, 0.8, 0.1, 0.45)), -Inf)
})


test_that("a flat response above 0.5 with enough points also yields xc50 = Inf", {
  # Second route into the constant fit: enough concentrations to attempt a curve,
  # but the fit is not significant (p >= pcutoff), so it falls back to constant.
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.97, 0.98, 0.97, 0.98, 0.97),
    normalization_type = "RV"
  )
  result <- fit_drug_response_metrics(dt)

  expect_equal(result$fit_type, "DRCConstantFitResult")
  expect_equal(result$xc50, Inf)
  expect_false(is.nan(log10(result$xc50)))
})


test_that("fit_drug_response_metrics respects x_col parameter", {
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    NormalizedGrowthRate = c(0.98, 0.82, 0.55, 0.21, 0.09),
    normalization_type = "GR"
  )
  result <- fit_drug_response_metrics(dt, x_col = "NormalizedGrowthRate")
  expect_true(is.list(result))
  expect_equal(result$normalization_type, "GR")
  expect_equal(result$N_conc, 5L)
  expect_true(is.numeric(result$ec50))
})


test_that("fit_drug_response_metrics with x_col gives same result as default col 'x'", {
  dt_x <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = "RV"
  )
  dt_custom <- data.table::copy(dt_x)
  data.table::setnames(dt_custom, "x", "RelViab")
  result_default <- fit_drug_response_metrics(dt_x)
  result_custom <- fit_drug_response_metrics(dt_custom, x_col = "RelViab")
  expect_equal(result_default$ec50, result_custom$ec50)
  expect_equal(result_default$r2, result_custom$r2)
  expect_equal(result_default$h, result_custom$h)
})


test_that("fit_drug_response_metrics errors informatively on missing x_col", {
  dt <- data.table::data.table(
    Concentration = c(0.01, 0.1, 1, 10),
    x = c(0.9, 0.6, 0.3, 0.1),
    normalization_type = "RV"
  )
  expect_error(
    fit_drug_response_metrics(dt, x_col = "NonExistent"),
    "Column 'NonExistent' not found in avg_dt"
  )
})


test_that("fit_drug_response_metrics warns about repeated concentrations and fits every point", {
  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10, 0.1, 1, 0),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1, 0.45, 0.25, 1),
    normalization_type = "RV"
  )
  expect_warning(res <- fit_drug_response_metrics(dt), "has 2 repeated concentration\\(s\\)")
  expect_equal(res$N_conc, 5L)
  expect_warning(fit_drug_response_metrics_4p(dt), "repeated concentration")

  # the points are not averaged: the fit differs from the one on averaged input
  avg <- dt[Concentration != 0, list(x = mean(x)), by = c("Concentration", "normalization_type")]
  res_avg <- expect_no_warning(fit_drug_response_metrics(avg), message = "repeated concentration")
  expect_false(isTRUE(all.equal(res$rss, res_avg$rss)))

  # concentrations dropped by the fit (NA response, NA or zero concentration) do not count
  dt_na <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10, 10, NA, NA, 0, 0),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1, NA, 0.3, 0.4, 1, 1),
    normalization_type = "RV"
  )
  expect_no_warning(fit_drug_response_metrics(dt_na), message = "repeated concentration")
})


####
# apply_fit
####

# Helper for combination SE: 2 drugs x 1 cell line, 3x3 conc grid + SA edges
.build_combo_se <- function(drug1 = "DRUG_A", drug2 = "DRUG_B",
                            cl = "CL_1",
                            norm_types = c("GR", "RV"),
                            conc1 = c(0, 0.1, 1.0),
                            conc2 = c(0, 0.1, 1.0),
                            seed = 99L) {
  dt <- data.table::CJ(
    row = drug1,
    column = cl,
    normalization_type = norm_types,
    Concentration = conc1,
    Concentration_2 = conc2
  )
  set.seed(seed)
  dt[, x := runif(.N, 0.1, 1.0)]

  data_cols <- setdiff(names(dt), c("row", "column"))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(
    dt[, data_cols, with = FALSE],
    row = dt[["row"]], col = dt[["column"]]
  )
  SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))
}


test_that("apply_fit validates output_assay is provided", {
  built <- .build_test_se()
  se <- built$se
  expect_error(
    apply_fit(se, simple_fit_fn, "single-agent", fit_source = "test"),
    regexp = "output_assay"
  )
})

test_that("apply_fit requires summary_assay when summary_fn is provided", {
  built <- .build_test_se()
  se <- built$se
  expect_error(
    apply_fit(se, simple_fit_fn, "single-agent",
                     output_assay = "out",
                     summary_fn = function(dt) list(n = NROW(dt)),
                     fit_source = "test"),
    regexp = "summary_assay"
  )
})

test_that("apply_fit single-agent produces same result as apply_fit_to_se", {
  built <- .build_test_se(seed = 11L)
  se <- built$se

  via_old <- suppressWarnings(
    apply_fit_to_se(se, simple_fit_fn, metrics_assay = "Metrics",
                    fit_source = "test")
  )
  via_new <- apply_fit(
    se, simple_fit_fn, "single-agent",
    output_assay = "Metrics",
    fit_source = "test"
  )

  df_old <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(via_old, "Metrics"),
    row.field = "row", column.field = "column"
  )
  df_new <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(via_new, "Metrics"),
    row.field = "row", column.field = "column"
  )
  expect_equal(sort(names(df_old)), sort(names(df_new)))
  expect_equal(NROW(df_old), NROW(df_new))
})

test_that("apply_fit writes to a custom-named assay", {
  built <- .build_test_se(seed = 12L)
  se <- built$se

  se_out <- apply_fit(
    se, simple_fit_fn, "single-agent",
    output_assay = "my_custom_metrics",
    fit_source = "test"
  )
  expect_true("my_custom_metrics" %in% SummarizedExperiment::assayNames(se_out))
  expect_false("Metrics" %in% SummarizedExperiment::assayNames(se_out))
})

test_that("apply_fit chaining adds two independent assays", {
  built <- .build_test_se(drug_ids = c("D1", "D2"), cl_ids = c("CL1", "CL2"),
                          seed = 13L)
  se <- built$se

  fn_a <- function(dt) list(metric_a = mean(dt$x, na.rm = TRUE))
  fn_b <- function(dt) list(metric_b = sd(dt$x, na.rm = TRUE))

  se_out <- apply_fit(se, fn_a, "single-agent", output_assay = "out_a",
                     fit_source = "src_a")
  se_out <- apply_fit(se_out, fn_b, "single-agent", output_assay = "out_b",
                     fit_source = "src_b")

  expect_true("out_a" %in% SummarizedExperiment::assayNames(se_out))
  expect_true("out_b" %in% SummarizedExperiment::assayNames(se_out))
})

test_that("apply_fit summary_fn writes to summary_assay with one row per cell", {
  built <- .build_test_se(drug_ids = c("D1", "D2"),
                          cl_ids = c("CL1", "CL2"),
                          seed = 14L)
  se <- built$se

  sum_fn <- function(fit_dt) {
    list(mean_x_mean = mean(fit_dt[["x_mean"]], na.rm = TRUE),
         n_slices = NROW(fit_dt))
  }

  se_out <- apply_fit(
    se, simple_fit_fn, "single-agent",
    output_assay = "out",
    summary_fn = sum_fn,
    summary_assay = "out_summary",
    fit_source = "test"
  )

  expect_true("out_summary" %in% SummarizedExperiment::assayNames(se_out))
  sumdf <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se_out, "out_summary"),
    row.field = "row", column.field = "column"
  )
  # One summary row per (drug x cell line) cell — 2 x 2 = 4 cells
  expect_equal(NROW(sumdf), 4L)
  expect_true("mean_x_mean" %in% names(sumdf))
  expect_true("n_slices" %in% names(sumdf))
})

test_that("apply_fit explicit slicing_cols overrides data_type default", {
  # Build SE where slicing column is "custom_group" instead of normalization_type
  dt <- data.table::CJ(
    row = "D1", column = "CL1",
    custom_group = c("A", "B"),
    Concentration = c(0.1, 1.0)
  )
  set.seed(77L)
  dt[, x := runif(.N)]
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(
    dt[, c("custom_group", "Concentration", "x")],
    row = dt$row, col = dt$column
  )
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))

  fn <- function(d) list(n = NROW(d), grp = d$custom_group[1])
  se_out <- apply_fit(
    se, fn, "single-agent",
    slicing_cols = "custom_group",
    slicing_values = c("A", "B"),
    output_assay = "grouped_out",
    fit_source = "grp_test"
  )

  df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se_out, "grouped_out"),
    row.field = "row", column.field = "column"
  )
  expect_equal(NROW(df), 2L)          # one row per group
  expect_setequal(df[["grp"]], c("A", "B"))
})

test_that("apply_fit merge upsert replaces rows with matching fit_source + slice", {
  built <- .build_test_se(seed = 15L)
  se <- built$se

  fn_first <- function(dt) list(val = 1.0)
  fn_second <- function(dt) list(val = 9.9)

  se1 <- apply_fit(se, fn_first, "single-agent",
                          output_assay = "out", fit_source = "src")
  se2 <- apply_fit(se1, fn_second, "single-agent",
                          output_assay = "out", fit_source = "src", merge = "merge")

  df <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se2, "out"),
    row.field = "row", column.field = "column"
  )
  expect_true(all(as.numeric(df[["val"]]) == 9.9))
})

test_that("apply_fit keeps the output assay when a whole row or column fails", {
  avg_rows <- data.table::CJ(
    row = c("D1", "D2", "D3"), column = c("CL1", "CL2"),
    normalization_type = c("GR", "RV"), Concentration = c(0.01, 0.1, 1)
  )
  avg_rows[, `:=`(x = 0.5, cell = paste(row, column))]
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(
    avg_rows[, c("normalization_type", "Concentration", "x", "cell")],
    row = avg_rows$row, col = avg_rows$column
  )
  se <- SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))

  fit_failing <- function(bad) {
    function(dt) {
      if (dt$cell[1] %in% bad) stop("deliberate test error")
      list(x_mean = mean(dt$x))
    }
  }
  cases <- list(
    one_cell = "D1 CL1",
    diagonal = c("D1 CL1", "D2 CL2"),
    whole_row = c("D1 CL1", "D1 CL2"),
    whole_column = c("D1 CL1", "D2 CL1", "D3 CL1")
  )
  for (case in names(cases)) {
    bad <- cases[[case]]
    se_out <- suppressWarnings(apply_fit(
      se, fit_failing(bad), "single-agent", output_assay = "out", fit_source = "test"
    ))
    expect_true("out" %in% SummarizedExperiment::assayNames(se_out), info = case)
    mx <- SummarizedExperiment::assay(se_out, "out")
    expect_identical(dimnames(mx), dimnames(se), info = case)
    df <- BumpyMatrix::unsplitAsDataFrame(mx, row.field = "row", column.field = "column")
    expect_equal(NROW(df), 2L * (6L - length(bad)), info = case)
    expect_false(any(paste(df$row, df$column) %in% bad), info = case)
    expect_equal(get_fit_provenance(se_out, "out", "test")$run$n_rows, NROW(df), info = case)
  }

  # nothing succeeded: no assay to write, the failures surface as warnings
  expect_warning(
    se_none <- apply_fit(se, fit_failing(avg_rows$cell), "single-agent",
                         output_assay = "out", fit_source = "test"),
    "deliberate test error"
  )
  expect_false("out" %in% SummarizedExperiment::assayNames(se_none))
})


####
# apply_fits (single-pass multi-fit)
####

test_that("apply_fits requires named fit_fns list", {
  built <- .build_test_se(seed = 30L)
  se <- built$se
  expect_error(
    apply_fits(se, list(simple_fit_fn), "single-agent", fit_source = "t"),
    regexp = "names"
  )
})

test_that("apply_fits produces one assay per fit_fn name", {
  built <- .build_test_se(seed = 31L)
  se <- built$se
  fn_a <- function(dt) list(metric_a = mean(dt$x, na.rm = TRUE))
  fn_b <- function(dt) list(metric_b = sd(dt$x, na.rm = TRUE))

  se_out <- apply_fits(
    se,
    fit_fns = list(assay_a = fn_a, assay_b = fn_b),
    data_type = "single-agent",
    fit_source = "test"
  )
  expect_true("assay_a" %in% SummarizedExperiment::assayNames(se_out))
  expect_true("assay_b" %in% SummarizedExperiment::assayNames(se_out))
})

test_that("apply_fits results match chained apply_fit", {
  built <- .build_test_se(drug_ids = c("D1", "D2"), cl_ids = c("CL1", "CL2"),
                          seed = 32L)
  se <- built$se
  fn_a <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
  fn_b <- function(dt) list(x_sd = sd(dt$x, na.rm = TRUE))

  # single-pass
  se_multi <- apply_fits(
    se, fit_fns = list(out_a = fn_a, out_b = fn_b),
    data_type = "single-agent", fit_source = "src"
  )

  # chained
  se_chain <- apply_fit(se, fn_a, "single-agent", output_assay = "out_a", fit_source = "src")
  se_chain <- apply_fit(se_chain, fn_b, "single-agent", output_assay = "out_b", fit_source = "src")

  extract <- function(s, nm) {
    data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
      SummarizedExperiment::assay(s, nm),
      row.field = "row", column.field = "column"
    ))
  }

  df_a_multi <- extract(se_multi, "out_a")
  df_a_chain <- extract(se_chain, "out_a")
  expect_equal(sort(as.numeric(df_a_multi$x_mean)),
               sort(as.numeric(df_a_chain$x_mean)))

  df_b_multi <- extract(se_multi, "out_b")
  df_b_chain <- extract(se_chain, "out_b")
  expect_equal(sort(as.numeric(df_b_multi$x_sd)),
               sort(as.numeric(df_b_chain$x_sd)))
})

test_that("apply_fits multi-output pattern: one fn writes two assays", {
  built <- .build_test_se(seed = 33L)
  se <- built$se

  # fit_fn returns named list of named lists → writes two assays from one pass
  combo_fn <- function(dt) {
    list(
      assay_mean = list(x_mean = mean(dt$x, na.rm = TRUE)),
      assay_sd = list(x_sd = sd(dt$x, na.rm = TRUE))
    )
  }

  se_out <- apply_fits(
    se,
    fit_fns = list(assay_mean = combo_fn, assay_sd = combo_fn),
    data_type = "single-agent",
    fit_source = "test"
  )

  expect_true("assay_mean" %in% SummarizedExperiment::assayNames(se_out))
  expect_true("assay_sd" %in% SummarizedExperiment::assayNames(se_out))

  df_mean <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se_out, "assay_mean"),
    row.field = "row", column.field = "column"
  )
  df_sd <- BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se_out, "assay_sd"),
    row.field = "row", column.field = "column"
  )
  expect_true("x_mean" %in% names(df_mean))
  expect_true("x_sd" %in% names(df_sd))
})

test_that("apply_fits on_error='warn' skips failing fn without stopping others", {
  built <- .build_test_se(seed = 35L)
  se <- built$se

  good_fn <- function(dt) list(x_good = mean(dt$x, na.rm = TRUE))
  error_fn <- function(dt) stop("deliberate failure")

  expect_warning(
    se_out <- apply_fits(
      se,
      fit_fns = list(good_assay = good_fn, bad_assay = error_fn),
      data_type = "single-agent",
      fit_source = "test",
      on_error = "warn"
    ),
    regexp = "deliberate failure"
  )
  expect_true("good_assay" %in% SummarizedExperiment::assayNames(se_out))
  expect_false("bad_assay" %in% SummarizedExperiment::assayNames(se_out))
})


#### Parity with the removed logisticFit() ####

# fit_drug_response_metrics() is the one fitting path; logisticFit(), the second copy the
# combination fits used, is removed. These tests hold the single path to what
# logisticFit() returned on a grid of curve shapes, frozen in
# fixtures/logistic_fit_reference.rds: generated by running this file on gDRutils 1.11.26
# with .logistic_fit_reference() calling logisticFit() and recording each input, result
# and warning.
#
# Infinities are compared exactly rather than within a tolerance: when the two
# implementations last diverged, every finite value still agreed to ~1e-12 and
# only the sign of an infinite xc50 moved, so a tolerance-only check would have
# stayed green.

.logistic_fit_fixture <- readRDS(test_path("fixtures", "logistic_fit_reference.rds"))

# What logisticFit() returned for this input, with RV/GR/NGR priors and bounds identical
# to fit_profiles.json, and the warnings it gave.
.logistic_fit_reference <- function(conc, x, x_std = NA, norm_type = "RV", x_0 = 1) {
  key <- paste(norm_type, sprintf("%.17g", x_0), paste(sprintf("%.17g", conc), collapse = ","),
               paste(sprintf("%.17g", x), collapse = ","), paste(sprintf("%.17g", x_std), collapse = ","),
               sep = "|")
  ref <- .logistic_fit_fixture[[key]]
  if (is.null(ref)) {
    stop("no frozen logisticFit() result for this input; regenerate ",
         "fixtures/logistic_fit_reference.rds as described above")
  }
  for (w in ref$warnings) warning(w, call. = FALSE)
  ref$result
}

.fit_parity_mismatches <- function(got, ref, cols, tolerance = 1e-6) {
  drifted <- character(0)
  for (col in cols) {
    a <- got[[col]]
    b <- ref[[col]]
    if (is.na(a) || is.na(b)) {
      ok <- is.na(a) && is.na(b)
    } else if (!is.finite(a) || !is.finite(b)) {
      ok <- identical(as.numeric(a), as.numeric(b))
    } else {
      ok <- isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance))
    }
    if (!ok) {
      drifted <- c(drifted, sprintf("%s: gDRcore=%s gDRutils=%s", col, a, b))
    }
  }
  drifted
}

.parity_metric_cols <- c("ec50", "xc50", "h", "x_inf", "x_0", "r2", "rss", "p_value",
                         "x_mean", "x_AOC", "x_AOC_range", "x_max", "x_sd_avg",
                         "N_conc", "maxlog10Concentration")

# Columns the constant-fit branch is known to disagree on; pinned in their own test.
.parity_constant_fit_gaps <- c("rss", "p_value")

.parity_conc <- 10 ^ seq(-3, 1, length.out = 8)

.parity_fitted_shapes <- list(
  "ordinary sigmoid" = c(0.98, 0.95, 0.88, 0.70, 0.45, 0.25, 0.14, 0.10),
  "shallow response, fitted but never reaching half" =
    c(0.99, 0.97, 0.96, 0.94, 0.93, 0.91, 0.90, 0.88),
  # Plateaus below zero. Only GR and NGR are allowed to follow it there; under RV
  # bounds both sides clip the asymptote to zero, which is still parity.
  "response plateauing below zero" =
    c(0.98, 0.90, 0.60, 0.10, -0.30, -0.55, -0.62, -0.62),
  # Below -1, where the GR floor starts to bind and the NGR one does not.
  "response plateauing below minus one" =
    c(0.98, 0.80, 0.30, -0.40, -1.20, -1.70, -1.85, -1.88)
)

# Flat but noisy: the significance test routes these to the constant-fit branch, which
# is where the sign of an infinite xc50 is decided. Both signs are covered.
.parity_constant_shapes <- list(
  "noisy flat response above half" = c(0.96, 0.94, 0.95, 0.93, 0.96, 0.94, 0.95, 0.93),
  "noisy flat response below half" = c(0.11, 0.09, 0.10, 0.12, 0.09, 0.11, 0.10, 0.09)
)

.parity_avg_dt <- function(x, norm_type) {
  data.table::data.table(
    Concentration = .parity_conc,
    x = x,
    x_std = rep(0.02, length(x)),
    normalization_type = norm_type
  )
}

for (norm_type in c("RV", "GR", "NGR")) {
  for (shape_nm in names(.parity_fitted_shapes)) {
    test_that(sprintf("fit_drug_response_metrics agrees with logisticFit: %s, %s",
                      shape_nm, norm_type), {
      x <- .parity_fitted_shapes[[shape_nm]]
      got <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, norm_type)))
      ref <- suppressWarnings(
        .logistic_fit_reference(.parity_conc, x, rep(0.02, length(x)), norm_type = norm_type)
      )

      # Whether a shape is fitted at all depends on the normalization type: one that
      # plateaus outside that type's bounds cannot be followed, fails the significance
      # test and is routed to the constant-fit branch by both sides. Both sides must
      # still agree on which branch was taken.
      expect_equal(got$fit_type, ref$fit_type)
      cols <- if (identical(got$fit_type, "DRCConstantFitResult")) {
        setdiff(.parity_metric_cols, .parity_constant_fit_gaps)
      } else {
        .parity_metric_cols
      }
      expect_equal(.fit_parity_mismatches(got, ref, cols), character(0))
    })
  }

  for (shape_nm in names(.parity_constant_shapes)) {
    test_that(sprintf("fit_drug_response_metrics agrees with logisticFit: %s, %s",
                      shape_nm, norm_type), {
      x <- .parity_constant_shapes[[shape_nm]]
      got <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, norm_type)))
      ref <- suppressWarnings(
        .logistic_fit_reference(.parity_conc, x, rep(0.02, length(x)), norm_type = norm_type)
      )

      expect_equal(got$fit_type, "DRCConstantFitResult")
      expect_equal(ref$fit_type, "DRCConstantFitResult")
      expect_equal(
        .fit_parity_mismatches(
          got, ref, setdiff(.parity_metric_cols, .parity_constant_fit_gaps)
        ),
        character(0)
      )
    })
  }
}


test_that("time-course NGR is not fitted with relative-viability bounds", {
  # normalization_type "NGR" is not "GR", so before this was configured it fell into
  # the else branch and was fitted with a lower bound of 0 on the asymptote. Normalized
  # growth rate is routinely negative, so the plateau was clipped away and the whole
  # curve shifted: on this input the clipped fit reports ec50 0.0165 against 0.0441.
  x <- .parity_fitted_shapes[["response plateauing below zero"]]
  ngr <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "NGR")))
  rv <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "RV")))
  gr <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "GR")))

  expect_lt(ngr$x_inf, 0)
  expect_equal(rv$x_inf, 0)
  expect_false(isTRUE(all.equal(ngr$ec50, rv$ec50)))
  # The -1 floor does not bind a plateau this shallow, so NGR and GR land on the same
  # estimate. The two are optimised under different bounds, so they agree to within
  # optimiser noise rather than exactly — four orders of magnitude tighter than the
  # 0.63 the clipped RV fit is out by, which is what this is guarding.
  expect_equal(ngr$x_inf, gr$x_inf, tolerance = 1e-4)
})


test_that("NGR follows the data past minus one, where the GR floor clips", {
  # NGR is GrowthRate / rate_0, a ratio of slopes — not Hafner's 2^(ratio) - 1, which
  # is what makes -1 meaningful for GR. A compound killing faster than the control
  # grows plateaus below -1, and only the open floor can represent it.
  x <- .parity_fitted_shapes[["response plateauing below minus one"]]
  ngr <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "NGR")))
  gr <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "GR")))

  expect_lt(ngr$x_inf, -1)
  expect_equal(gr$x_inf, -1)
  expect_gt(ngr$r2, gr$r2)
})


test_that("an unregistered normalization type keeps the relative-viability bounds", {
  # Custom profiles may register their own slicing values; they get what they got
  # before the bounds were tabulated.
  x <- .parity_fitted_shapes[["response plateauing below zero"]]
  custom <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "Ki")))
  rv <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "RV")))

  expect_equal(custom$x_inf, rv$x_inf)
  expect_equal(custom$ec50, rv$ec50)
})


test_that("the shipped fit configuration covers every declared normalization type", {
  # Every value any profile can slice by must have somewhere to read its priors from,
  # otherwise it silently falls back to relative viability — which is how time-course
  # ended up being fitted with a floor of zero on a routinely negative asymptote.
  declared <- unique(unlist(lapply(get_fit_profiles(), `[[`, "slicing_values")))
  configured <- setdiff(ls(gDRutils:::.fit_config_env), c("_note", "_default"))

  expect_setequal(declared, c("RV", "GR", "NGR"))
  expect_true(all(declared %in% configured))
  expect_true(gDRutils:::.fit_config_env[["_default"]] %in% configured)
})


test_that("fit configuration is read from the JSON, not from a copy in code", {
  # Without this the JSON could drift from the behaviour and nothing would notice.
  # Swapping NGR's floor for RV's must change the fit of a curve that plateaus below zero.
  x <- .parity_fitted_shapes[["response plateauing below zero"]]
  before <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "NGR")))

  original <- gDRutils:::.fit_config_env[["NGR"]]
  on.exit(assign("NGR", original, envir = gDRutils:::.fit_config_env), add = TRUE)
  assign("NGR", list(x_inf_prior = 0.4, lower_x_inf = 0, lower_x_0 = 0),
         envir = gDRutils:::.fit_config_env)
  after <- suppressWarnings(fit_drug_response_metrics(.parity_avg_dt(x, "NGR")))

  expect_lt(before$x_inf, 0)
  expect_equal(after$x_inf, 0)
})


test_that("the fit configuration does not leak into the profile registry", {
  expect_false("fit_config" %in% names(get_fit_profiles()))
  expect_error(get_fit_profile("fit_config"), "Unknown fit profile")
})


test_that("every supported experiment type has a fit profile", {
  expect_true(all(get_supported_experiments() %in% names(get_fit_profiles())))
  # a co-dilution experiment has the single-agent layout and is fitted the same way
  fields <- c("slicing_cols", "slicing_values", "input_assay", "nested_cols")
  expect_equal(get_fit_profile("co-dilution")[fields], get_fit_profile("single-agent")[fields])
})


test_that("the standard time-course profile is the single-agent profile sliced by window as well", {
  # RV and GR are values of a time window, so a cell of Averaged is indexed by the concentration alone,
  # as in single-agent, and the window (period) is a second slicing column; Duration is not one
  sa <- get_fit_profile("single-agent")
  tc <- get_fit_profile("time-course-standard")
  fields <- c("slicing_values", "input_assay", "nested_cols")
  expect_identical(tc[fields], sa[fields])
  expect_identical(tc$slicing_cols, c(sa$slicing_cols, "period"))
  expect_false("Duration" %in% tc$slicing_cols)
  # the legacy profile that fit_SE.timecourse() reads keeps reading LogFoldChange
  expect_identical(get_fit_profile("time-course")$input_assay, "LogFoldChange")
})


test_that("a missing normalization type is rejected by name", {
  x <- .parity_fitted_shapes[["ordinary sigmoid"]]
  dt <- .parity_avg_dt(x, NA_character_)
  expect_error(fit_drug_response_metrics(dt), "normalization_type")
})


test_that("the constant-fit branch keeps the statistics of the rejected fit", {
  # Like logisticFit(), a fit rejected at pcutoff keeps its rss and p_value, so a consumer
  # can tell how far it was from significance, and reports the flat curve: x_0 is the
  # plateau, as x_inf is.
  x <- .parity_constant_shapes[["noisy flat response above half"]]
  got <- purrr::quietly(fit_drug_response_metrics)(.parity_avg_dt(x, "RV"))$result
  ref <- purrr::quietly(.logistic_fit_reference)(.parity_conc, x, rep(0.02, length(x)))$result

  expect_equal(got$fit_type, "DRCConstantFitResult")
  expect_equal(got$p_value, ref$p_value, tolerance = 1e-6)
  expect_equal(got$rss, ref$rss, tolerance = 1e-6)
  expect_equal(got$x_0, mean(x))
  expect_equal(got$x_0, ref$x_0)
})

# The cases below used to be pinned as known differences between the two
# implementations. They now agree, so a fit_type does not depend on which path fitted
# the curve.

test_that("a response with no variance is a constant fit in both implementations", {
  # With every response identical, drc::drm() has nothing to fit; both sides catch
  # that before calling it
  x <- rep(0.95, 8)
  got <- purrr::quietly(fit_drug_response_metrics)(.parity_avg_dt(x, "RV"))$result
  ref <- purrr::quietly(.logistic_fit_reference)(.parity_conc, x, rep(0.02, length(x)))$result

  expect_equal(got$fit_type, "DRCConstantFitResult")
  expect_equal(ref$fit_type, "DRCConstantFitResult")
  expect_equal(got$xc50, ref$xc50)
  expect_equal(c(got$ec50, got$x_inf, got$r2), c(ref$ec50, ref$x_inf, ref$r2))
})


test_that("a response above the cap is capped before the fit type is decided", {
  # Capped at x_0 + cap = 1.1, both responses are one value, so both sides call them
  # constant with x_mean 1.1 instead of sending a flat curve to drc::drm()
  inputs <- list(
    "varying above the cap" = c(1.3, 1.25, 1.4, 1.35, 1.2, 1.3, 1.25, 1.4),
    "one value above the cap" = rep(1.3, 8)
  )
  for (nm in names(inputs)) {
    x <- inputs[[nm]]
    got <- purrr::quietly(fit_drug_response_metrics)(.parity_avg_dt(x, "RV"))$result
    ref <- purrr::quietly(.logistic_fit_reference)(.parity_conc, x, rep(0.02, length(x)))$result
    expect_equal(got$fit_type, "DRCConstantFitResult", info = nm)
    expect_equal(ref$fit_type, "DRCConstantFitResult", info = nm)
    expect_equal(got$x_mean, 1.1, info = nm)
    expect_equal(got$x_mean, ref$x_mean, info = nm)
    expect_equal(got$x_max, ref$x_max, info = nm)
    expect_equal(got$xc50, ref$xc50, info = nm)
  }
})


test_that("too-few-points input is labelled the same way in both implementations", {
  inputs <- list(
    "three concentrations" = list(conc = c(0.1, 1, 10), x = c(0.9, 0.6, 0.3)),
    # five measurements at two concentrations: the duplicates are averaged, two points remain
    "two concentrations with replicates" =
      list(conc = c(0.1, 0.1, 0.1, 10, 10), x = c(0.92, 0.90, 0.88, 0.22, 0.20)),
    "no response at all" = list(conc = c(0.1, 1, 10), x = rep(NA_real_, 3))
  )
  for (nm in names(inputs)) {
    i <- inputs[[nm]]
    dt <- data.table::data.table(Concentration = i$conc, x = i$x, normalization_type = "RV")
    got <- purrr::quietly(fit_drug_response_metrics)(dt)$result
    ref <- purrr::quietly(.logistic_fit_reference)(i$conc, i$x)$result
    expect_equal(got$fit_type, "DRCTooFewPointsToFit", info = nm)
    expect_equal(ref$fit_type, "DRCTooFewPointsToFit", info = nm)
    expect_true(all(is.na(c(got$ec50, got$h, got$x_inf, got$r2))), info = nm)
  }
})


test_that("a solver failure is an invalid fit in both implementations", {
  # A -Inf response makes drc::drm() stop with "0 (non-NA) cases". The solver error is
  # labelled as an invalid fit and the row kept, rather than apply_fit() dropping the cell.
  x <- c(0.98, 0.95, 0.88, -Inf, 0.45, 0.25, 0.14, 0.10)
  got <- purrr::quietly(fit_drug_response_metrics)(.parity_avg_dt(x, "RV"))$result
  ref <- purrr::quietly(.logistic_fit_reference)(.parity_conc, x, rep(0.02, length(x)))
  expect_equal(got$fit_type, "DRCInvalidFitResult")
  expect_equal(ref$result$fit_type, "DRCInvalidFitResult")
  expect_true(any(grepl("fitting failed with", ref$warnings)))
})


test_that("persist_fit_assay writes a partial result over the full SE dimensions", {
  # results for a single cell must still produce an assay shaped like the SE:
  # cells with no results come out empty, not absent. Reshaping the BumpyMatrix
  # after the fact cannot achieve this, because `[` only selects entries that
  # already exist — which is why a partial result used to abort with
  # "subscript out of bounds".
  mae <- get_synthetic_data("finalMAE_small.qs2")
  se <- mae[["single-agent"]]
  dt <- data.table::data.table(
    row = rownames(se)[1], column = colnames(se)[1],
    fit_source = "demo", x_mean = 0.5
  )

  out <- persist_fit_assay(se, dt, "merge", "custom_mean", "row", "column", "fit_source")
  mx <- SummarizedExperiment::assay(out, "custom_mean")

  expect_identical(rownames(mx), rownames(se))
  expect_identical(colnames(mx), colnames(se))
  expect_equal(NROW(mx[rownames(se)[1], colnames(se)[1]][[1]]), 1L)
  expect_equal(NROW(mx[rownames(se)[2], colnames(se)[1]][[1]]), 0L)
})


test_that("persist_fit_assay rejects row/column names absent from the SE", {
  # silently dropping them would be worse: the factor levels that shape the
  # matrix would turn an unknown name into NA and the rows would vanish
  mae <- get_synthetic_data("finalMAE_small.qs2")
  se <- mae[["single-agent"]]
  dt <- data.table::data.table(
    row = "not_a_row", column = colnames(se)[1],
    fit_source = "demo", x_mean = 0.5
  )

  expect_error(
    persist_fit_assay(se, dt, "merge", "custom_mean", "row", "column", "fit_source"),
    "absent from the SE"
  )
})


test_that("the xc50 threshold comes from fit_config, per normalization type", {
  # 0.5 everywhere for now, so this change moves no numbers — the point is that the
  # value is readable per type instead of being hardcoded in two functions
  expect_equal(.xc50_threshold_for("RV"), 0.5)
  expect_equal(.xc50_threshold_for("GR"), 0.5)
  expect_equal(.xc50_threshold_for("NGR"), 0.5)
  # an unregistered type falls back to the configured default rather than erroring
  expect_equal(.xc50_threshold_for("not_a_type"), .xc50_threshold_for("RV"))
})


test_that(".estimate_xc50_fallback honours the threshold it is given", {
  # default keeps the historical behaviour
  expect_equal(.estimate_xc50_fallback(c(0.6, 0.7)), Inf)
  expect_equal(.estimate_xc50_fallback(c(0.4, 0.5)), -Inf)
  # a different threshold moves the boundary, and 0.5 sits on the -Inf side of it
  expect_equal(.estimate_xc50_fallback(c(0.6, 0.7), threshold = 0.8), -Inf)
  expect_equal(.estimate_xc50_fallback(c(0.4, 0.5), threshold = 0.3), Inf)
  # mixed and all-NA are unchanged by the threshold
  expect_true(is.na(.estimate_xc50_fallback(c(0.4, 0.6), threshold = 0.5)))
  expect_true(is.na(.estimate_xc50_fallback(c(NA_real_, NA_real_))))
})


test_that("routing the threshold through config leaves constant-fit signs unchanged", {
  # guards the claim that this refactor is numerically inert: the same inputs that
  # produced +/-Inf before must still produce them, for every normalization type
  conc <- c(0.01, 0.1, 1, 10)
  for (nt in c("RV", "GR", "NGR")) {
    inactive <- .constant_fit_result(nt, rep(0.9, 4), conc, rep(0.01, 4), 1, range(conc))
    active <- .constant_fit_result(nt, rep(0.1, 4), conc, rep(0.01, 4), 1, range(conc))
    expect_equal(inactive$xc50, Inf, info = nt)
    expect_equal(active$xc50, -Inf, info = nt)
  }
})


test_that("the fitting layer reads its configuration when entered cold", {
  # The configuration is read from JSON on first use, and only the three public profile
  # functions trigger that read. A caller landing on fit_drug_response_metrics() first —
  # the documented reference fit — therefore met an empty environment and an error from
  # subsetting it, not the stop() below in .fit_config_for().
  #
  # Nothing else in this file can catch that: apply_fit() resolves a profile some 600
  # lines earlier and warms the registry, so every later test runs warm. Hence the
  # explicit reset. Clearing the contents of these environments is allowed even once the
  # package is installed — locking the namespace locks its bindings, not the child
  # environments they point at.
  rm(list = ls(.fit_config_env), envir = .fit_config_env)
  rm(list = ls(.fit_profile_env), envir = .fit_profile_env)
  .fit_profile_state$loaded <- FALSE

  dt <- data.table::data.table(
    Concentration = c(0.001, 0.01, 0.1, 1, 10),
    x = c(0.95, 0.8, 0.5, 0.2, 0.1),
    normalization_type = "RV"
  )
  cold <- tryCatch(fit_drug_response_metrics(dt), error = function(e) e)

  # restore the loaded state before asserting, so a failure here does not cascade
  .ensure_fit_profiles()
  warm <- fit_drug_response_metrics(dt)

  expect_false(inherits(cold, "error"))
  expect_equal(cold, warm)
})


test_that("apply_fits calls a multi-output function once per slice", {
  shared_fn <- function(dt) {
    m <- mean(dt$x, na.rm = TRUE)
    list(a_assay = list(a = m), b_assay = list(b = 2 * m))
  }
  out <- apply_fits(
    se_small,
    fit_fns = list(a_assay = shared_fn, b_assay = shared_fn),
    data_type = "single-agent",
    fit_source = "shared"
  )
  for (assay_nm in c("a_assay", "b_assay")) {
    rows <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(out, assay_nm))
    # one row per cell and normalization type, not one per listed function
    expect_identical(NROW(rows), 2L * NROW(se_small) * NCOL(se_small))
  }
})
