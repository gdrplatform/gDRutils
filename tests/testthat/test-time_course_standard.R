####
# The standard assays of a time-course SE: the fit profile, the record and the validators
####
#
# The hand-computed plate of the design note: an exponential plate, vehicle wells that grow by a factor
# 2 per 24 h, a drug that reduces the growth rate by the fraction E(c) = c / (c + potency), so that
#   RV(c, t)  = 2^(-E(c) t / 24)           (treated readout over the vehicle readout at the same frame)
#   GR(c)     = 2^(1 - E(c)) - 1           (the window slope over the control slope, for every window)
# DrugA has the potency 0.1: at c = 0.1, E = 0.5, so RV(48 h) = 0.5 and GR = 2^0.5 - 1 = 0.4142.

.tcs_conc <- c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10)
.tcs_potency <- 0.1
.tcs_E <- function(conc, potency = .tcs_potency) conc / (conc + potency)
.tcs_RV <- function(conc, t) 2^(-.tcs_E(conc) * t / 24)
.tcs_GR <- function(conc) 2^(1 - .tcs_E(conc)) - 1

# the frames of RV and the windows of GR (Duration is the end of the window, period its name)
.tcs_slices <- function() {
  data.table::data.table(
    normalization_type = c("RV", "RV", "GR", "GR"),
    Duration = c(24, 48, 48, 96),
    period = c(NA, NA, "early", "late")
  )
}

# the cells of Normalized (as the standard pipeline would write them, one row per well) and Averaged
.tcs_values <- function(se, std = FALSE) {
  slices <- .tcs_slices()
  dt <- slices[, list(Concentration = .tcs_conc), by = names(slices)]
  dt[, x := ifelse(normalization_type == "RV", .tcs_RV(Concentration, Duration), .tcs_GR(Concentration))]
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
.tcs_standard_se <- function(se = .tcs_legacy_se(), assays = c("Normalized", "Averaged", "Metrics")) {
  if ("Normalized" %in% assays) {
    SummarizedExperiment::assay(se, "Normalized") <- .tcs_bumpy(.tcs_values(se), se)
  }
  if (any(c("Averaged", "Metrics") %in% assays)) {
    se_avg <- se
    SummarizedExperiment::assay(se_avg, "Averaged") <- .tcs_bumpy(.tcs_values(se, std = TRUE), se)
    if ("Metrics" %in% assays) {
      se_avg <- suppressWarnings(apply_fit(
        se_avg, fit_drug_response_metrics, data_type = "time-course-standard",
        output_assay = "Metrics", fit_source = "gDR"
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

test_that("the profile time-course-standard reads Averaged and slices on normalization_type, Duration, period", {
  p <- get_fit_profile("time-course-standard")
  expect_identical(p$input_assay, "Averaged")
  expect_identical(p$slicing_cols, c("normalization_type", "Duration", "period"))
  # slicing_values filter the first slicing column; the other two iterate over the values present
  expect_identical(p$slicing_values, c("GR", "RV"))
  # the rows of the cells of a time-course SE are indexed by the concentration and the duration, the
  # nested_roles of the record (and the roles are those of the identifiers)
  expect_identical(p$nested_cols, c("concentration", "duration"))
  expect_identical(p$nested_cols, get_experiment_type("time-course")$nested_roles)
  expect_true(all(p$nested_cols %in% names(get_default_identifiers())))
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


test_that("the standard profile fits one curve per normalization_type, Duration and period", {
  se <- .tcs_standard_se(assays = c("Averaged", "Metrics"))
  m <- convert_se_assay_to_dt(se, "Metrics")
  cells <- NROW(se) * NCOL(se)
  slices <- .tcs_slices()
  # one row per slice of each cell: the RV of every frame and the GR of every window, and nothing pooled
  expect_identical(NROW(m), cells * NROW(slices))
  expect_identical(unique(m[, .N, by = list(rId, cId)]$N), NROW(slices))
  expect_setequal(paste(m$normalization_type, m$Duration, m$period),
                  paste(slices$normalization_type, slices$Duration, slices$period))
  expect_true(all(m$fit_source == "gDR"))
  expect_true(all(m$N_conc == length(.tcs_conc)))

  # each row is the fit of its slice alone (the same as fitting the Averaged rows of the slice directly)
  avg <- convert_se_assay_to_dt(se, "Averaged")
  cell <- list(rId = rownames(se)[[1]], cId = colnames(se)[[1]])
  for (i in seq_len(NROW(slices))) {
    s <- slices[i]
    rows <- avg[rId == cell$rId & cId == cell$cId & normalization_type == s$normalization_type &
                  Duration == s$Duration & period %in% s$period]
    direct <- fit_drug_response_metrics(rows)
    got <- m[rId == cell$rId & cId == cell$cId & normalization_type == s$normalization_type &
               Duration == s$Duration & period %in% s$period]
    expect_identical(NROW(got), 1L)
    expect_equal(got$xc50, direct$xc50, tolerance = 1e-8, info = i)
    expect_equal(got$x_max, direct$x_max, tolerance = 1e-8, info = i)
  }

  # the hand-computed plate: RV(48 h) crosses 0.5 at the potency of DrugA, E = 0.5 there; the GR of
  # 2^(1 - E) - 1 crosses 0.5 at E = 1 - log2(1.5), whatever the window
  rv48 <- m[normalization_type == "RV" & Duration == 48]
  expect_equal(rv48$xc50, rep(.tcs_potency, NROW(rv48)), tolerance = 1e-2)
  e50 <- 1 - log2(1.5)
  gr <- m[normalization_type == "GR"]
  expect_equal(gr$xc50, rep(.tcs_potency * e50 / (1 - e50), NROW(gr)), tolerance = 1e-2)
  # the potency depends on the frame, so that a fit pooling the frames would give another curve
  expect_gt(abs(m[normalization_type == "RV" & Duration == 24, xc50][1] - rv48$xc50[1]), 0)
  expect_equal(.tcs_RV(.tcs_potency, 48), 0.5)
  expect_equal(.tcs_GR(.tcs_potency), 0.4142, tolerance = 1e-4)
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
  expect_identical(back$profiles[["time-course-standard"]]$slicing_cols, c("normalization_type", "Duration", "period"))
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
  # the Normalized and Averaged assays of the standard pipeline hold RV and GR, with the Duration key
  for (a in c("Normalized", "Averaged", "Metrics")) {
    dt <- convert_se_assay_to_dt(se, a)
    expect_setequal(unique(dt$normalization_type), c("RV", "GR"))
    expect_true("Duration" %in% names(dt))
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


test_that("a standard assay without the Duration key, normalization_type or fit_source is refused", {
  se <- .tcs_standard_se()
  for (a in c("Normalized", "Averaged", "Metrics")) {
    no_duration <- .tcs_edit(se, a, function(dt) dt[, Duration := NULL])
    expect_error(validate_SE(no_duration, data_type = "time-course"), "Duration", info = a)
    no_type <- .tcs_edit(se, a, function(dt) dt[, normalization_type := NULL])
    expect_error(validate_SE(no_type, data_type = "time-course"), "normalization_type", info = a)
  }
  # the key must be in the cells: a Duration in the rowData (where the end-point types keep it) is not it
  in_rowdata <- .tcs_edit(se, "Normalized", function(dt) dt[, Duration := NULL])
  SummarizedExperiment::rowData(in_rowdata)$Duration <- c(24, 48)
  expect_true("Duration" %in% names(convert_se_assay_to_dt(in_rowdata, "Normalized")))
  expect_error(validate_SE(in_rowdata, data_type = "time-course"), "Duration")
  no_source <- .tcs_edit(se, "Metrics", function(dt) dt[, fit_source := NULL])
  expect_error(validate_SE(no_source, data_type = "time-course"), "fit_source")
  # Averaged and Normalized do not carry a fit_source, and are not asked for one
  expect_false("fit_source" %in% names(convert_se_assay_to_dt(se, "Averaged", include_metadata = FALSE)))
  expect_null(validate_SE(se, data_type = "time-course"))
  # the same through a MultiAssayExperiment: validate_MAE() applies the validator per experiment
  mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  mae[["time-course"]] <- .tcs_edit(se, "Normalized", function(dt) dt[, Duration := NULL])
  expect_error(validate_MAE(mae), "Duration")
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
