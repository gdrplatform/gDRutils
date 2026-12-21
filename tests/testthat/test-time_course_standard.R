####
# The standard assays of a time-course SE: the fit profile, the record and the validators
####
#
# The hand-computed plate: an exponential plate, vehicle wells that double every 24 h,
# a drug that reduces the growth rate by the fraction E(c) = c / (c + potency), so that
#   RV per frame   = 2^(-E(c) t / 24)    (treated readout over the vehicle readout of the same frame)
#   RV of a window = the mean of the RV of the frames in the window [start, end), well by well
#   GR of a window = 2^(1 - E(c)) - 1    (the window slope over the control slope, for every window)
# DrugA has the potency 0.1: at c = 0.1, E = 0.5, so RV(48 h) = 0.5 per frame and GR = 2^0.5 - 1 = 0.4142.
# Normalized, Averaged and Metrics hold the values of the windows only: a column period names the window,
# and there is no Duration (Duration stays the nested time key of RawTreated, Controls and LogFoldChange).

.tcs_conc <- c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10)
.tcs_potency <- 0.1
.tcs_E <- function(conc, potency = .tcs_potency) conc / (conc + potency)
.tcs_RV_frame <- function(conc, t) 2^(-.tcs_E(conc) * t / 24)

# the frames of the plate (hours) and the two windows [start, end): the frame at the start belongs to the
# window, the frame at the end does not (120 h is in no window, 0 h in no window that starts later)
.tcs_frames <- c(0, 24, 48, 72, 96, 120)
.tcs_windows <- list(early = c(24, 72), late = c(72, 120))
.tcs_window_frames <- function(window) .tcs_frames[.tcs_frames >= window[[1]] & .tcs_frames < window[[2]]]

# The RV of a window: the mean over its frames of the RV of the frame. A frame without a value (no vehicle
# at that frame) is left out of the mean and the window has no value when no frame has one: the rule of
# the pipeline and of the description of the RV normalization in the time-course record.
.tcs_window_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
.tcs_RV <- function(conc, window) {
  frames <- .tcs_window_frames(window)
  vapply(conc, function(cc) .tcs_window_mean(.tcs_RV_frame(cc, frames)), numeric(1))
}
.tcs_GR <- function(conc) 2^(1 - .tcs_E(conc)) - 1

# the slices of the standard assays: RV and GR of each window, labelled by the window
.tcs_slices <- function(windows = .tcs_windows) {
  data.table::CJ(normalization_type = c("RV", "GR"), period = names(windows), sorted = FALSE)
}

# the cells of Normalized (as the standard pipeline would write them, one row per well) and Averaged
.tcs_values <- function(se, std = FALSE, windows = .tcs_windows) {
  slices <- .tcs_slices(windows)
  dt <- slices[, list(Concentration = .tcs_conc), by = names(slices)]
  dt[, x := if (normalization_type[1] == "RV") {
    .tcs_RV(Concentration, windows[[period[1]]])
  } else {
    .tcs_GR(Concentration)
  }, by = list(normalization_type, period)]
  if (std) dt[, x_std := 0]
  cells <- data.table::CJ(rId = rownames(se), cId = colnames(se), sorted = FALSE)
  out <- cells[, dt[], by = list(rId, cId)]
  out[]
}

.tcs_bumpy <- function(dt, se) {
  BumpyMatrix::splitAsBumpyMatrix(
    S4Vectors::DataFrame(dt[, setdiff(names(dt), c("rId", "cId")), with = FALSE]),
    row = factor(dt$rId, levels = rownames(se)), column = factor(dt$cId, levels = colnames(se))
  )
}

# the time-course SE of the fixture (RawTreated, Controls and LogFoldChange, as stored objects have them)
.tcs_legacy_se <- function() {
  readRDS(test_path("fixtures", "time_course_mae.rds"))[["time-course"]]
}

# the same SE with the standard assays: Normalized, Averaged and the Metrics that apply_fit() writes
.tcs_standard_se <- function(se = .tcs_legacy_se(), assays = c("Normalized", "Averaged", "Metrics"),
                             windows = .tcs_windows) {
  if ("Normalized" %in% assays) {
    SummarizedExperiment::assay(se, "Normalized") <- .tcs_bumpy(.tcs_values(se, windows = windows), se)
  }
  if (any(c("Averaged", "Metrics") %in% assays)) {
    se_avg <- se
    SummarizedExperiment::assay(se_avg, "Averaged") <- .tcs_bumpy(.tcs_values(se, std = TRUE, windows = windows), se)
    if ("Metrics" %in% assays) {
      se_avg <- suppressWarnings(apply_fit(
        se_avg, fit_drug_response_metrics, data_type = "time-course-standard",
        output_assay = "Metrics", fit_source = "gDR", native = TRUE
      ))
    }
    for (a in intersect(c("Averaged", "Metrics"), assays)) {
      SummarizedExperiment::assay(se, a) <- SummarizedExperiment::assay(se_avg, a)
    }
  }
  se
}

# a copy of an assay of the SE with the columns changed by `fun` (a function of the data.table)
.tcs_edit <- function(se, assay_name, fun) {
  dt <- data.table::as.data.table(BumpyMatrix::unsplitAsDataFrame(
    SummarizedExperiment::assay(se, assay_name), row.field = "rId", column.field = "cId"
  ))
  dt <- fun(dt)
  dt[, `:=`(rId = as.character(rId), cId = as.character(cId))]
  SummarizedExperiment::assay(se, assay_name) <- .tcs_bumpy(dt, se)
  se
}

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")


####
# The fit profile
####

test_that("the profile time-course-standard reads Averaged and slices on normalization_type and period", {
  p <- get_fit_profile("time-course-standard")
  expect_identical(p$input_assay, "Averaged")
  # two slicing columns: the type (RV, GR) and the window; Duration is not one of them
  expect_identical(p$slicing_cols, c("normalization_type", "period"))
  # slicing_values filter the first slicing column; the window iterates over the values present
  expect_identical(p$slicing_values, c("GR", "RV"))
  # the cells of the standard assays are indexed by the concentration alone, as in single-agent; the
  # nested_roles of the record list one more role, the duration, which the cells of RawTreated, Controls and
  # LogFoldChange nest (and the pipeline reads from the record): the record is the profile plus the duration
  expect_identical(p$nested_cols, "concentration")
  expect_identical(get_experiment_type("time-course")$nested_roles, c(p$nested_cols, "duration"))
  expect_true(all(p$nested_cols %in% names(get_default_identifiers())))
  expect_false("Duration" %in% p$slicing_cols)
  # the fit configuration of both slicing values exists: none is added for the standard profile
  cfg <- names(gDRutils:::.fit_config_env)
  expect_true(all(p$slicing_values %in% cfg))
  expect_identical(get_experiment_type("time-course")$fit_profiles[[1]], "time-course-standard")
})


test_that("the legacy profiles of fit_SE.timecourse() are untouched", {
  # gDRcore fit_SE.timecourse() and the Incucyte report read get_fit_profile("time-course")$input_assay
  # (LogFoldChange) and the profile time-course-metrics (GrowthRates, NGR): changing them would break the
  # legacy path as soon as this reaches gDRutils main
  tc <- get_fit_profile("time-course")
  expect_identical(tc$input_assay, "LogFoldChange")
  expect_identical(tc$slicing_cols, "normalization_type")
  expect_null(tc$slicing_values)
  expect_identical(tc$nested_cols, c("concentration", "duration"))
  tcm <- get_fit_profile("time-course-metrics")
  expect_identical(tcm$input_assay, "GrowthRates")
  expect_identical(tcm$slicing_cols, "normalization_type")
  expect_identical(tcm$slicing_values, "NGR")
  expect_identical(tcm$nested_cols, "concentration")
  # the NGR fit configuration stays, for the old recipes
  expect_true("NGR" %in% names(gDRutils:::.fit_config_env))
})


test_that("the standard profile fits one curve per normalization_type and window, rows indexed by concentration", {
  se <- .tcs_standard_se(assays = c("Averaged", "Metrics"))
  m <- convert_se_assay_to_dt(se, "Metrics")
  cells <- NROW(se) * NCOL(se)
  slices <- .tcs_slices()
  # one row per slice of each cell: the RV and the GR of each window, and nothing pooled over the windows
  expect_identical(NROW(m), cells * NROW(slices))
  expect_identical(unique(m[, .N, by = list(rId, cId)]$N), NROW(slices))
  expect_setequal(paste(m$normalization_type, m$period), paste(slices$normalization_type, slices$period))
  expect_false("Duration" %in% names(m))
  expect_true(all(m$fit_source == "gDR"))
  expect_true(all(m$N_conc == length(.tcs_conc)))

  # each row is the fit of its slice alone (the same as fitting the Averaged rows of the slice directly)
  avg <- convert_se_assay_to_dt(se, "Averaged")
  expect_false("Duration" %in% names(avg))
  cell <- list(rId = rownames(se)[[1]], cId = colnames(se)[[1]])
  for (i in seq_len(NROW(slices))) {
    s <- slices[i]
    rows <- avg[rId == cell$rId & cId == cell$cId & normalization_type == s$normalization_type & period == s$period]
    expect_identical(NROW(rows), length(.tcs_conc))
    direct <- fit_drug_response_metrics(rows)
    got <- m[rId == cell$rId & cId == cell$cId & normalization_type == s$normalization_type & period == s$period]
    expect_identical(NROW(got), 1L)
    expect_equal(got$xc50, direct$xc50, tolerance = 1e-8, info = i)
    expect_equal(got$x_max, direct$x_max, tolerance = 1e-8, info = i)
  }

  # the hand-computed plate. GR is 2^(1 - E) - 1 in every window, so it crosses 0.5 at E = 1 - log2(1.5);
  # the RV of a window is the mean of the RV of its frames, so it crosses 0.5 where that mean does, and the
  # crossing differs between the windows (a fit that pooled the windows would give neither)
  e50 <- 1 - log2(1.5)
  gr <- m[normalization_type == "GR"]
  expect_equal(gr$xc50, rep(.tcs_potency * e50 / (1 - e50), NROW(gr)), tolerance = 1e-2)
  cross <- function(window) {
    stats::uniroot(function(lc) .tcs_RV(10^lc, window) - 0.5, interval = c(-4, 2), tol = 1e-10)$root
  }
  for (w in names(.tcs_windows)) {
    rv <- m[normalization_type == "RV" & period == w]
    expect_equal(rv$xc50, rep(10^cross(.tcs_windows[[w]]), NROW(rv)), tolerance = 5e-2, info = w)
  }
  expect_gt(abs(log10(m[normalization_type == "RV" & period == "early", xc50][1]) -
                  log10(m[normalization_type == "RV" & period == "late", xc50][1])), 0.5)
})


test_that("fit_fn receives one data.table per normalization_type and window, indexed by concentration only", {
  se <- .tcs_standard_se(assays = "Averaged")
  seen <- function(dt) {
    list(n_rows = NROW(dt), n_conc = data.table::uniqueN(dt$Concentration),
         n_types = data.table::uniqueN(dt$normalization_type), n_periods = data.table::uniqueN(dt$period),
         has_duration = "Duration" %in% names(dt), x_first = dt$x[[1]])
  }
  out <- apply_fit(se, seen, data_type = "time-course-standard", output_assay = "seen", fit_source = "probe")
  m <- convert_se_assay_to_dt(out, "seen")
  slices <- .tcs_slices()
  # one call per slice and cell, each on a single type and window, one row per concentration
  expect_identical(NROW(m), NROW(se) * NCOL(se) * NROW(slices))
  expect_true(all(m$n_rows == length(.tcs_conc)))
  expect_true(all(m$n_conc == length(.tcs_conc)))
  expect_true(all(m$n_types == 1L))
  expect_true(all(m$n_periods == 1L))
  expect_false(any(m$has_duration))
  expect_setequal(paste(m$normalization_type, m$period), paste(slices$normalization_type, slices$period))
  # the slice stamped on the result is the slice that was given (the first concentration is the lowest one)
  first <- m[rId == rownames(se)[1] & cId == colnames(se)[1]]
  for (i in seq_len(NROW(slices))) {
    row <- first[normalization_type == slices$normalization_type[i] & period == slices$period[i]]
    expected <- if (slices$normalization_type[i] == "RV") {
      .tcs_RV(.tcs_conc[1], .tcs_windows[[slices$period[i]]])
    } else {
      .tcs_GR(.tcs_conc[1])
    }
    expect_equal(row$x_first, expected, tolerance = 1e-12, info = i)
  }
})


test_that("the hand-computed values of the plate", {
  # E = 0.5 at the potency: per frame RV(48 h) = 0.5 (RV = 2^(-E t / 24))
  expect_equal(.tcs_E(.tcs_potency), 0.5)
  expect_equal(.tcs_RV_frame(.tcs_potency, 48), 0.5)
  # the frames of a window [start, end): the frame at the start is in, the frame at the end is out
  expect_identical(.tcs_window_frames(.tcs_windows$early), c(24, 48))
  expect_identical(.tcs_window_frames(.tcs_windows$late), c(72, 96))
  # RV of a window is the mean of the frame values, not the value at the end of the window
  expect_equal(.tcs_RV(.tcs_potency, .tcs_windows$early), (2^-0.5 + 2^-1) / 2)
  expect_equal(.tcs_RV(.tcs_potency, .tcs_windows$early), 0.6036, tolerance = 1e-4)
  expect_equal(.tcs_RV(.tcs_potency, .tcs_windows$late), (2^-1.5 + 2^-2) / 2)
  expect_equal(.tcs_RV(.tcs_potency, .tcs_windows$late), 0.3018, tolerance = 1e-4)
  # GR(0-48 h) = 0.4142 stays, in every window
  expect_equal(.tcs_GR(.tcs_potency), 0.4142, tolerance = 1e-4)
  # the values of the fixture are these numbers
  se <- .tcs_legacy_se()
  vals <- .tcs_values(se)[rId == rownames(se)[1] & cId == colnames(se)[1] & Concentration == .tcs_potency]
  expect_equal(vals[normalization_type == "RV" & period == "early", x], 0.6036, tolerance = 1e-4)
  expect_equal(vals[normalization_type == "RV" & period == "late", x], 0.3018, tolerance = 1e-4)
  expect_equal(vals[normalization_type == "GR", x], rep(0.4142, 2L), tolerance = 1e-4)
  # a frame without a value is left out of the mean; a window without any value has none
  expect_equal(.tcs_window_mean(c(1, NA, 0.5)), 0.75)
  expect_true(is.na(.tcs_window_mean(c(NA_real_, NA_real_))))
})


####
# The record
####

test_that("the time-course record declares the standard assays, RV and GR, and the standard profile", {
  rec <- get_experiment_type("time-course")
  expect_identical(rec$assays$normalized, c("LogFoldChange", "Normalized"))
  expect_identical(rec$assays$averaged, "Averaged")
  expect_identical(rec$assays$metrics, "Metrics")
  expect_identical(rec$assays$raw, "RawTreated")
  expect_identical(rec$assays$controls, "Controls")
  # the required assays are not widened: stored objects hold only these three
  expect_identical(rec$required_assays, c("RawTreated", "Controls", "LogFoldChange"))
  expect_identical(rec$fit_profiles, "time-course-standard")
  expect_identical(rec$invariant_exceptions, character(0))
  expect_identical(get_experiment_normalizations("time-course"), c("RV", "GR"))
  expect_identical(vapply(rec$normalizations, function(n) n$unit, character(1)),
                   c("dimensionless", "dimensionless"))
  # the ids are the slicing values of the profiles of the record
  expect_setequal(get_experiment_normalizations("time-course"),
                  unlist(lapply(rec$fit_profiles, function(p) get_fit_profile(p)$slicing_values)))
  # the same Metrics columns as single-agent (they come from the same code), with no unit
  expect_identical(rec$metrics, get_experiment_type("single-agent")$metrics)
  expect_false(any(vapply(rec$metrics, function(m) "unit" %in% names(m), logical(1))))
})


test_that("the time-course record is stored with an object and read back with its standard profile", {
  rec <- get_experiment_type("time-course")
  # a built-in name is reserved, so the record is stored under another name
  entry <- with_experiment_types({
    register_experiment_type(
      name = "time-course-copy", key = "tcc", nested_roles = rec$nested_roles, assays = rec$assays,
      fit_profiles = rec$fit_profiles, required_assays = rec$required_assays,
      partner_drug_allowed = rec$partner_drug_allowed, normalizations = rec$normalizations,
      metrics = rec$metrics
    )
    gDRutils:::.experiment_type_entry("time-course-copy")
  })
  back <- gDRutils:::.read_experiment_type_entry(entry)
  expect_identical(back$fit_profiles, "time-course-standard")
  expect_identical(back$profiles[["time-course-standard"]]$slicing_cols, c("normalization_type", "period"))
  expect_identical(back$profiles[["time-course-standard"]]$slicing_values, c("GR", "RV"))
  expect_identical(back$normalizations, rec$normalizations)
  expect_identical(back$assays, rec$assays)
  # and through the JSON of the stored entry
  json <- gDRutils:::.experiment_entry_json(entry)
  parsed <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(gDRutils:::.read_experiment_type_entry(parsed), back)
  # the shipped record is its own JSON round trip
  json_rec <- gDRutils:::.experiment_record_json(rec)
  expect_identical(gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json_rec, simplifyVector = FALSE)), rec)
  # a stored record that drops a declared slicing value from its normalizations is refused
  forged <- entry
  forged$record$normalizations <- forged$record$normalizations[1]
  forged$record_id <- gDRutils:::.experiment_record_id(gDRutils:::.normalize_experiment_record(forged$record))
  expect_error(gDRutils:::.read_experiment_type_entry(forged), "GR")
})


####
# The validators
####

test_that("a time-course SE with Normalized, Averaged and Metrics of the standard kind validates", {
  se <- .tcs_standard_se()
  expect_setequal(SummarizedExperiment::assayNames(se),
                  c("RawTreated", "Controls", "LogFoldChange", "Normalized", "Averaged", "Metrics"))
  expect_null(validate_SE(se, data_type = "time-course"))
  # the experiment type decides: without it the end-point assays are the required ones, and they are there
  expect_false(fails(validate_SE(se)))
  # the standard assays hold RV and GR, labelled by the window; they have no Duration (the nested time key
  # of RawTreated, Controls and LogFoldChange only)
  for (a in c("Normalized", "Averaged", "Metrics")) {
    dt <- convert_se_assay_to_dt(se, a)
    expect_setequal(unique(dt$normalization_type), c("RV", "GR"))
    expect_setequal(unique(dt$period), names(.tcs_windows))
    expect_false("Duration" %in% names(dt))
  }
  expect_true("fit_source" %in% names(convert_se_assay_to_dt(se, "Metrics")))
  # and as an experiment of a MultiAssayExperiment
  mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  mae[["time-course"]] <- se
  expect_null(validate_MAE(mae))
})


test_that("a time-course SE of the stored kind (three assays) still validates, the standard ones are optional", {
  se <- .tcs_legacy_se()
  expect_setequal(SummarizedExperiment::assayNames(se), c("RawTreated", "Controls", "LogFoldChange"))
  expect_null(validate_SE(se, data_type = "time-course"))
  expect_null(validate_MAE(readRDS(test_path("fixtures", "time_course_mae.rds"))))
  # each of the three standard assays is optional on its own
  for (a in c("Normalized", "Averaged", "Metrics")) {
    expect_null(validate_SE(.tcs_standard_se(assays = a), data_type = "time-course"), info = a)
  }
  # the record and the validator agree on what is required and what is only validated
  rec <- get_experiment_type("time-course")
  expect_identical(rec$required_assays, c("RawTreated", "Controls", "LogFoldChange"))
  expect_setequal(setdiff(unlist(rec$assays, use.names = FALSE), rec$required_assays),
                  gDRutils:::.TIME_COURSE_STANDARD_ASSAYS)
  # a required assay is still required when the standard ones are there
  no_lfc <- .tcs_standard_se()
  SummarizedExperiment::assay(no_lfc, "LogFoldChange") <- NULL
  expect_true(fails(validate_SE(no_lfc, data_type = "time-course")))
})


test_that("a standard assay with a normalization_type that the record does not declare is refused", {
  for (a in c("Normalized", "Averaged", "Metrics")) {
    se <- .tcs_standard_se()
    for (bad in c("NGR", "RATE", "rv")) {
      broken <- .tcs_edit(se, a, function(dt) {
        dt[, normalization_type := as.character(normalization_type)]
        dt[normalization_type == "GR", normalization_type := bad]
        dt
      })
      expect_error(validate_SE(broken, data_type = "time-course"), bad, info = paste(a, bad))
    }
    # only RV or only GR is still valid: the record allows both, it does not demand both
    only_rv <- .tcs_edit(se, a, function(dt) dt[normalization_type == "RV"])
    expect_null(validate_SE(only_rv, data_type = "time-course"))
  }
})


test_that("a standard assay without the period key, normalization_type or fit_source is refused", {
  se <- .tcs_standard_se()
  for (a in c("Normalized", "Averaged", "Metrics")) {
    no_period <- .tcs_edit(se, a, function(dt) dt[, period := NULL])
    expect_error(validate_SE(no_period, data_type = "time-course"), "period", info = a)
    # a Duration is not the key of a window
    with_duration <- .tcs_edit(se, a, function(dt) dt[, `:=`(Duration = 48, period = NULL)])
    expect_error(validate_SE(with_duration, data_type = "time-course"), "period", info = a)
    no_type <- .tcs_edit(se, a, function(dt) dt[, normalization_type := NULL])
    expect_error(validate_SE(no_type, data_type = "time-course"), "normalization_type", info = a)
  }
  # the key must be in the cells: a period in the rowData is not it
  in_rowdata <- .tcs_edit(se, "Normalized", function(dt) dt[, period := NULL])
  SummarizedExperiment::rowData(in_rowdata)$period <- c("early", "late")
  expect_true("period" %in% names(convert_se_assay_to_dt(in_rowdata, "Normalized")))
  expect_error(validate_SE(in_rowdata, data_type = "time-course"), "period")
  no_source <- .tcs_edit(se, "Metrics", function(dt) dt[, fit_source := NULL])
  expect_error(validate_SE(no_source, data_type = "time-course"), "fit_source")
  # Averaged and Normalized do not carry a fit_source, and are not asked for one
  expect_false("fit_source" %in% names(convert_se_assay_to_dt(se, "Averaged", include_metadata = FALSE)))
  expect_null(validate_SE(se, data_type = "time-course"))
  # a Duration column is refused, in every standard assay: its rows would be values of frames, and the fit of
  # time-course-standard, which slices on normalization_type and period, would pool the frames into one curve
  # (a real window label on each row does not prevent it)
  for (a in c("Normalized", "Averaged", "Metrics")) {
    with_duration <- .tcs_edit(se, a, function(dt) dt[, Duration := 48])
    expect_error(validate_SE(with_duration, data_type = "time-course"), "'Duration'", info = a)
    expect_error(validate_SE(with_duration, data_type = "time-course"), a, info = a)
    # a row without a window is refused as well: NA would be a slice of its own that pools the frames
    na_period <- .tcs_edit(se, a, function(dt) dt[1L, period := NA_character_])
    expect_error(validate_SE(na_period, data_type = "time-course"), "without a value in the column 'period'",
                 info = a)
    expect_error(validate_SE(na_period, data_type = "time-course"), a, info = a)
  }
  # only the assay that has the fault is named, and the other two are not asked: one faulty assay is enough
  expect_error(validate_SE(.tcs_edit(se, "Averaged", function(dt) dt[, Duration := 48]), data_type = "time-course"),
               "'Averaged'")
  # the same through a MultiAssayExperiment: validate_MAE() applies the validator per experiment
  mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  mae[["time-course"]] <- .tcs_edit(se, "Normalized", function(dt) dt[, period := NULL])
  expect_error(validate_MAE(mae), "period")
})


test_that("a window object validates with the default window all and with two windows", {
  # the two windows of the fixture, and the single window named all that covers the whole series (the default
  # of a pipeline that is given no window)
  windows <- list(two = .tcs_windows, all = list(all = c(0, Inf)))
  mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  for (nm in names(windows)) {
    se <- .tcs_standard_se(windows = windows[[nm]])
    for (a in c("Normalized", "Averaged", "Metrics")) {
      dt <- convert_se_assay_to_dt(se, a, include_metadata = FALSE)
      expect_setequal(unique(dt$period), names(windows[[nm]]))
      expect_false(anyNA(dt$period))
      expect_false("Duration" %in% names(dt))
    }
    expect_null(validate_SE(se, data_type = "time-course"), info = nm)
    mae[["time-course"]] <- se
    expect_null(validate_MAE(mae), info = nm)
  }
  # RawTreated and LogFoldChange keep their Duration, their nested time key: it is never refused there
  for (a in c("RawTreated", "LogFoldChange")) {
    expect_true("Duration" %in% names(convert_se_assay_to_dt(.tcs_standard_se(), a, include_metadata = FALSE)),
                info = a)
  }
})


test_that("the dimnames of every standard assay are validated, as those of the required assays", {
  # assay(se, name) returns the assay under the dimnames of the SE, so a wrong dimname cannot be built;
  # the call of validate_dimnames() is pinned instead: one per assay the SE holds
  n_calls <- function(se) {
    n <- 0L
    testthat::local_mocked_bindings(validate_dimnames = function(...) n <<- n + 1L, .package = "gDRutils")
    validate_SE(se, data_type = "time-course")
    n
  }
  expect_identical(n_calls(.tcs_legacy_se()), 3L)
  for (a in c("Normalized", "Averaged", "Metrics")) {
    expect_identical(n_calls(.tcs_standard_se(assays = a)), 4L, info = a)
  }
  expect_identical(n_calls(.tcs_standard_se()), 6L)
})
