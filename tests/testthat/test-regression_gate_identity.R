# The identity check of the regression gate (see helper-regression_gate_identity.R): the Metrics tables of the
# golden objects and the four fit outcomes, against the reference pinned on the base, with identical(). The
# comparison of the data is opt-in like the rest of the gate; the helpers themselves are tested always.

.identity_table <- function() {
  data.table::data.table(Gnumber = c("G1", "G2", "G3"), ec50 = c(0.1, 1, 10), fit_type = "DRC3pHillFitModelFixS0")
}

test_that("gate_identity_diff names the first column and row that differ", {
  dt <- .identity_table()
  expect_identical(gate_identity_diff(dt, data.table::copy(dt)), character(0))

  moved <- data.table::copy(dt)
  data.table::set(moved, i = 2L, j = "ec50", value = 1 * (1 + 1e-12))
  expect_match(gate_identity_diff(dt, moved), "^column 'ec50', row 2: stored 1, now 1.000000000001")

  expect_match(gate_identity_diff(dt, dt[1:2]), "row count differs: stored 3, now 2")
  expect_match(gate_identity_diff(dt, dt[, .(Gnumber, ec50)]), "^columns differ")
  expect_identical(gate_identity_diff(dt, NULL), "the assay is missing")
  as_int <- data.table::copy(dt)[, ec50 := as.integer(c(0, 1, 10))]
  expect_match(gate_identity_diff(dt, as_int), "column 'ec50': class differs")
})

test_that("gate_identity_compare lists only the units that differ, and the units missing on either side", {
  dt <- .identity_table()
  reference <- list(units = list(a = dt, b = dt))
  expect_identical(gate_identity_compare(reference, list(a = dt, b = dt)), list())
  out <- gate_identity_compare(reference, list(a = dt, c = dt))
  expect_identical(sort(names(out)), c("b", "c"))
  expect_identical(out[["b"]], "the assay is missing")
  expect_identical(out[["c"]], "the unit is not in the reference")
})

test_that("the identity check skips, and says why, on another platform", {
  reference <- list(platform = utils::modifyList(gate_identity_platform(), list(blas = "another BLAS")))
  msgs <- character(0)
  cond <- tryCatch(
    withCallingHandlers(skip_unless_identity_platform(reference), message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }),
    skip = function(s) s)
  expect_s3_class(cond, "skip")
  expect_match(msgs, "runs only on the platform of the reference")
  expect_no_condition(skip_unless_identity_platform(list(platform = gate_identity_platform())))
})

test_that("the fit-outcome unit holds the four outcomes and removes its solver", {
  fo <- gate_fit_outcomes()
  expect_identical(fo$fit_type, c("DRC3pHillFitModelFixS0", "DRCConstantFitResult", "DRCTooFewPointsToFit",
                                  "DRCInvalidFitResult"))
  expect_false("regression_gate_failing_solver" %in% names(get_solvers(available_only = FALSE)))
})

####
# The comparison of the data (opt-in, GDR_REGRESSION_GATE=true)
####

.read_identity_reference <- function() {
  require_gate_package("gDRtestData")
  path <- gate_identity_path()
  if (!file.exists(path)) {
    stop("the regression gate is on but the identity reference is missing (", path, "); it is not part of the ",
         "package tarball, so run the gate from a source checkout", call. = FALSE)
  }
  reference <- readRDS(path)
  changed <- gate_changed(gate_inputs()$golden_objects, reference$inputs$golden_objects)
  if (length(changed)) {
    gate_stop_unpinned(paste0("the golden object ", changed), paste("gDRtestData", gate_inputs()$gDRtestData),
                       paste("gDRtestData", reference$inputs$gDRtestData))
  }
  reference
}

test_that("the fit assays of the golden objects and the fit outcomes are identical to the reference", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  diffs <- gate_identity_compare(reference, gate_identity_units())
  expect(length(diffs) == 0L, paste(c("units that are not identical to the reference:",
                                      sprintf("  %s: %s", names(diffs), unlist(diffs))), collapse = "\n"))
})

test_that("the identity check catches a move of 1e-12 in one ec50 of a golden object", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  units <- gate_identity_units()
  label <- grep("^stored::finalMAE_small::single-agent::Metrics$", names(units), value = TRUE)
  expect_length(label, 1L)
  row <- which(is.finite(units[[label]]$ec50) & units[[label]]$ec50 != 0)[1]
  data.table::set(units[[label]], i = row, j = "ec50", value = units[[label]]$ec50[row] * (1 + 1e-12))
  diffs <- gate_identity_compare(reference, units)
  expect_identical(names(diffs), label)
  expect_match(diffs[[label]], sprintf("^column 'ec50', row %d:", row))
})

test_that("the identity check catches a move of 1e-12 in one score of a golden object", {
  reference <- .read_identity_reference()
  skip_unless_identity_platform(reference)
  units <- gate_identity_units()
  label <- "stored::finalMAE_combo_matrix_small::combination::scores"
  expect_true(label %in% names(units))
  dt <- units[[label]]
  col <- grep("score", names(dt)[vapply(dt, is.numeric, logical(1))], value = TRUE, ignore.case = TRUE)[1]
  row <- which(is.finite(dt[[col]]) & dt[[col]] != 0)[1]
  data.table::set(dt, i = row, j = col, value = dt[[col]][row] * (1 + 1e-12))
  units[[label]] <- dt
  diffs <- gate_identity_compare(reference, units)
  expect_identical(names(diffs), label)
  expect_match(diffs[[label]], sprintf("^column '%s', row %d:", col, row))
})
