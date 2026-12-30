# The regression gate of the pipeline outputs, run offline: the Normalized, Averaged and Metrics
# assays of the golden objects of gDRtestData, as gDRutils converts them to tables, against the
# fixture that was pinned on the base (see helper-regression_gate.R for what is compared, how to re-pin
# and how to switch the gate on). The gate is OPT-IN: every test that reads the fixture or the golden
# objects starts with require_gate_data(), which skips unless GDR_REGRESSION_GATE=true. With the gate on a
# fixture pinned on other golden objects, or data that are missing, is a failure that says what to do.
# A failure of the comparison lists the units that moved. If the move is intended, it lands as it is and
# the next commit re-pins the fixture; the fixture is never changed in the pull request that moves the
# outputs.

fixture_path <- function() test_path("fixtures", "regression_gate_stored.json")

# with the gate on, missing data is a failure, not a skip
require_gate_data <- function() {
  require_gate_package("gDRtestData")
  if (!length(gate_golden_files())) {
    stop("the regression gate is on but gDRtestData holds no golden objects, so there is nothing to compare",
         call. = FALSE)
  }
}

# The fixture was pinned on one set of golden objects. If the installed gDRtestData holds others, the units
# say nothing about the code under test: that is a failure that names the objects that changed.
stop_unless_inputs_pinned <- function(fixture, now = gate_inputs()) {
  changed <- gate_changed(now$golden_objects, fixture$inputs$golden_objects)
  if (length(changed)) {
    gate_stop_unpinned(paste0("the golden object ", changed), paste("gDRtestData", now$gDRtestData),
                       paste("gDRtestData", fixture$inputs$gDRtestData))
  }
}

####
# The switch and the failure on other inputs (no data needed)
####

test_that("the gate is off unless GDR_REGRESSION_GATE is true", {
  withr::with_envvar(c(GDR_REGRESSION_GATE = ""), {
    expect_false(gate_enabled())
    expect_condition(skip_unless_gate(), class = "skip")
  })
  for (value in c("true", "TRUE")) {
    withr::with_envvar(c(GDR_REGRESSION_GATE = value), expect_true(gate_enabled()))
  }
  for (value in c("false", "1", "yes")) {
    withr::with_envvar(c(GDR_REGRESSION_GATE = value), expect_false(gate_enabled()))
  }
})

test_that("a fixture pinned on other golden objects fails and names the objects that changed", {
  pinned <- list(gDRtestData = "1.0.0", golden_objects = list(a = "1", b = "2", c = "3"))
  now <- list(gDRtestData = "2.0.0", golden_objects = list(a = "1", b = "9", d = "4"))
  expect_identical(sort(gate_changed(now$golden_objects, pinned$golden_objects)), c("b", "c", "d"))
  expect_identical(gate_changed(pinned$golden_objects, pinned$golden_objects), character(0))
  expect_error(stop_unless_inputs_pinned(list(inputs = pinned), now),
               "other inputs than the installed ones: the golden object b, the golden object c, .*d changed.*Re-pin")
  expect_error(stop_unless_inputs_pinned(list(inputs = pinned), now),
               "installed gDRtestData 2.0.0, pinned on gDRtestData 1.0.0")
  expect_null(stop_unless_inputs_pinned(list(inputs = pinned), pinned))
})

####
# The gate (opt-in)
####

test_that("the golden objects convert to the pinned tables, within the tolerance of the fixture", {
  require_gate_data()
  fixture <- gate_read_fixture(fixture_path())
  stop_unless_inputs_pinned(fixture)

  now <- gate_units()
  # the same units on both sides: a unit that appeared or vanished is a difference
  expect_identical(sort(names(now)), sort(names(fixture$units)))
  expect_identical(fixture$n_units, length(fixture$units))

  moved <- list()
  for (u in intersect(names(fixture$units), names(now))) {
    d <- gate_compare_unit(fixture$units[[u]], now[[u]], gate_tolerance(fixture, u))
    if (length(d)) moved[[u]] <- paste(d, collapse = "; ")
  }
  header <- sprintf("%d of %d units moved:", length(moved), length(fixture$units))
  expect_true(length(moved) == 0L,
              info = paste(c(header, sprintf("%s: %s", names(moved), unlist(moved))), collapse = "\n"))
})

####
# The gate can fail: each kind of change is noticed, and a change within the tolerance is not
####

# a unit of the golden objects, its summary, and a way to change the table before it is summarized
test_unit <- function() {
  require_gate_data()
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  list(se = se, fixture = gate_read_fixture(fixture_path()))
}

# `label` decides the tolerance class: a stored unit runs no fit, a regenerated one does
moved_by <- function(change, assay = "Metrics", label = paste("stored::obj::single-agent", assay, sep = "::")) {
  u <- test_unit()
  dt <- gate_assay_dt(u$se, assay)
  base <- gate_summarize_unit(dt)
  changed <- change(data.table::copy(dt))
  attr(changed, "keys") <- attr(dt, "keys")
  gate_compare_unit(base, gate_summarize_unit(changed), gate_tolerance(u$fixture, label))
}

scale_by <- function(col, factor) function(dt) data.table::set(dt, j = col, value = dt[[col]] * (1 + factor))

test_that("the gate notices a change of a number beyond the tolerance, and not one within it", {
  require_gate_data()
  tol <- gate_read_fixture(fixture_path())$tolerance
  expect_identical(moved_by(function(dt) dt, "Normalized"), character(0))
  # arithmetic (1e-8): 1e-6 is beyond the tolerance, 1e-10 within it
  expect_match(moved_by(scale_by("x", 1e-6), "Normalized"), "column 'x' differs", all = FALSE)
  expect_identical(moved_by(scale_by("x", 1e-10), "Normalized"), character(0))
  # a stored unit runs no fit and so keeps the arithmetic class, whatever its assay
  expect_match(moved_by(scale_by("ec50", 1e-5)), "column 'ec50' differs", all = FALSE)
  # a regenerated fit (1e-3): 1e-2 is beyond the tolerance, 1e-5 within it
  fit_label <- "regen::generateNoNoiseRawData::single-agent::Metrics"
  expect_match(moved_by(scale_by("ec50", 1e-2), label = fit_label), "column 'ec50' differs", all = FALSE)
  expect_identical(moved_by(scale_by("ec50", 1e-5), label = fit_label), character(0))
  # a regenerated combination fit (1e-2): 5e-2 is beyond the tolerance, 1e-3 within it
  combo_label <- "regen::generateComboMatrixSmall::combination::Metrics"
  expect_match(moved_by(scale_by("ec50", 5e-2), label = combo_label), "column 'ec50' differs", all = FALSE)
  expect_identical(moved_by(scale_by("ec50", 1e-3), label = combo_label), character(0))
  expect_identical(vapply(c("arithmetic", "fit", "fit_combination"), function(k) tol[[k]]$rtol, numeric(1)),
                   c(arithmetic = 1e-8, fit = 1e-3, fit_combination = 1e-2))
  fixture <- gate_read_fixture(fixture_path())
  expect_identical(gate_tolerance(fixture, fit_label)$kind, "fit")
  expect_identical(gate_tolerance(fixture, combo_label)$kind, "fit_combination")
  expect_identical(gate_tolerance(fixture, "regen::g::single-agent::Averaged")$kind, "arithmetic")
  expect_identical(gate_tolerance(fixture, "timecourse::fit_SE.timecourse::Metrics")$kind, "fit")
  # the assays made from the combination fits: a regenerated one has the class of those fits, a stored one is
  # only converted
  for (a in c("excess", "isobolograms", "all_iso_points", "scores")) {
    expect_identical(gate_tolerance(fixture, paste("regen::g::combination", a, sep = "::"))$kind, "fit_combination")
    expect_identical(gate_tolerance(fixture, paste("stored::g::combination", a, sep = "::"))$kind, "arithmetic")
  }
})

test_that("the stored units include the assays of the combination experiments", {
  require_gate_data()
  fixture <- gate_read_fixture(fixture_path())
  combo <- grep("^stored::finalMAE_combo_matrix_small::combination::", names(fixture$units), value = TRUE)
  expect_true(all(paste0("stored::finalMAE_combo_matrix_small::combination::",
                         c("excess", "isobolograms", "all_iso_points", "scores")) %in% combo))
})

test_that("the gate notices a change of the shape, the keys, the text, the counts and the order", {
  require_gate_data()
  expect_match(moved_by(function(dt) dt[-1L, ], "Averaged"), "row count differs", all = FALSE)
  expect_match(moved_by(function(dt) data.table::set(dt, j = "extra", value = 1), "Averaged"),
               "columns differ", all = FALSE)
  expect_match(moved_by(function(dt) data.table::setnames(dt, "x", "y"), "Averaged"), "columns differ", all = FALSE)
  # a key value
  expect_match(moved_by(scale_by("Concentration", 1), "Averaged"), "key values differ", all = FALSE)
  # a text value
  expect_match(moved_by(function(dt) data.table::set(dt, j = "Tissue", value = "other"), "Metrics"),
               "text columns differ", all = FALSE)
  # the id of the recipe of a fit names where the rows came from, not what they hold: it is not compared
  expect_identical(moved_by(function(dt) data.table::set(dt, j = "fit_id", value = "0123456789ab"), "Metrics"),
                   character(0))
  # the fit type is counted, not hashed: every row changing it is noticed (a share of the rows of a
  # fit unit is allowed, none of a stored unit)
  all_other <- function(dt) data.table::set(dt, j = "fit_type", value = "other")
  expect_match(moved_by(all_other, "Metrics"), "'fit_type'.*rows changed value", all = FALSE)
  expect_match(moved_by(all_other, "Metrics", "regen::g::single-agent::Metrics"), "'fit_type'.*rows changed value",
               all = FALSE)
  one_other <- function(dt) data.table::set(dt, i = 1L, j = "fit_type", value = "other")
  expect_match(moved_by(one_other, "Metrics"), "'fit_type'.*1 of .* rows changed value", all = FALSE)
  # a value that becomes NA, and one that becomes infinite
  expect_match(moved_by(function(dt) data.table::set(dt, i = 1L, j = "x", value = NA_real_), "Averaged"),
               "count of NA or infinite values differs", all = FALSE)
  expect_match(moved_by(function(dt) data.table::set(dt, i = 1L, j = "x", value = Inf), "Averaged"),
               "count of NA or infinite values differs", all = FALSE)
  # two values swapped between rows: the plain sum is the same, the position-weighted sum is not
  swapped <- moved_by(function(dt) {
    x <- dt$x
    data.table::set(dt, j = "x", value = replace(x, c(1L, NROW(dt)), x[c(NROW(dt), 1L)]))
  }, "Averaged")
  expect_match(swapped, "position-weighted sum", all = FALSE)
  expect_false(any(grepl("(sum: ", swapped, fixed = TRUE)))
  # a missing assay
  expect_identical(gate_compare_unit(list(), NULL, list(rtol = 0, atol = 0)), "the assay is missing")
})

test_that("a column that is listed as unreproducible is not compared, the others of the unit are", {
  u <- test_unit()
  dt <- gate_assay_dt(u$se, "Metrics")
  base <- gate_summarize_unit(dt)
  changed <- data.table::copy(dt)
  data.table::set(changed, j = "ec50", value = changed$ec50 * 2)
  attr(changed, "keys") <- attr(dt, "keys")
  tol <- gate_tolerance(u$fixture, "stored::obj::single-agent::Metrics")
  expect_identical(tol$ignore, character(0))
  expect_match(gate_compare_unit(base, gate_summarize_unit(changed), tol), "column 'ec50' differs", all = FALSE)
  tol$ignore <- "ec50"
  expect_identical(gate_compare_unit(base, gate_summarize_unit(changed), tol), character(0))
  data.table::set(changed, j = "h", value = changed$h * 2)
  expect_match(gate_compare_unit(base, gate_summarize_unit(changed), tol), "column 'h' differs", all = FALSE)
})

test_that("the fixture states its tolerance, its inputs and the rule for re-pinning", {
  require_gate_data()
  fixture <- gate_read_fixture(fixture_path())
  expect_true(all(c("comment", "note", "pinned", "numeric_fields", "tolerance", "inputs", "units") %in% names(fixture)))
  expect_match(fixture$comment, "Re-pin only")
  expect_identical(as.character(unlist(fixture$numeric_fields)), .GATE_NUMERIC_FIELDS)
  expect_true(all(c("arithmetic", "fit", "fit_assays") %in% names(fixture$tolerance)))
  expect_true(all(grepl("^stored::", names(fixture$units))))
})
