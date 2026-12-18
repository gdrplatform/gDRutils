context("unit columns of the converted tables")

# The tables of convert_se_assay_to_dt() and convert_mae_assay_to_dt() can state, in every row, the
# unit of each drug and its source, read from the same object as the values (include_units = TRUE).
# The golden objects of gDRtestData carry no unit record: they are the legacy objects.

.uc_sa <- function() {
  get_synthetic_data("finalMAE_small")[[get_supported_experiments("sa")]]
}

.uc_combo <- function() {
  get_synthetic_data("finalMAE_combo_matrix_small")[[get_supported_experiments("combo")]]
}

.uc_triple <- function() {
  get_synthetic_data("finalMAE_combo_triple")[[get_supported_experiments("combo")]]
}

# The drugs of the object: the ids of every drug slot its row data has.
.uc_drugs <- function(se) {
  rd <- SummarizedExperiment::rowData(se)
  slots <- intersect(c("Gnumber", "Gnumber_2", "Gnumber_3"), colnames(rd))
  unique(unlist(lapply(slots, function(column) as.character(rd[[column]]))))
}

# A unit for every drug of the object, in turn.
.uc_declare <- function(se, units = c("nM", "uM", "mM")) {
  drugs <- .uc_drugs(se)
  se <- set_drug_units(se, stats::setNames(rep_len(units, length(drugs)), drugs))
  se
}

# The units of the drugs as get_drug_units() reads them, as a named vector.
.uc_units <- function(se) {
  u <- get_drug_units(se)
  stats::setNames(u$unit, u$drug)
}

# The two tables have the same columns and the same values.
.uc_expect_same_table <- function(x, y, info = NULL) {
  expect_identical(names(x), names(y), info = info)
  expect_identical(as.list(x), as.list(y), info = info)
}

.uc_unit_names <- function(dt) {
  grep("_unit(_source)?$", names(dt), value = TRUE)
}

# The warnings given by an expression, by class.
.uc_warnings <- function(expr) {
  out <- list()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      out[[length(out) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = out)
}

test_that("get_unit_columns names the columns after the concentration identifiers", {
  cols <- get_unit_columns()
  expect_identical(names(cols), c("unit", "unit_source"))
  expect_identical(cols$unit, c(
    concentration = "Concentration_unit",
    concentration2 = "Concentration_2_unit",
    concentration3 = "Concentration_3_unit"
  ))
  expect_identical(cols$unit_source, c(
    concentration = "Concentration_unit_source",
    concentration2 = "Concentration_2_unit_source",
    concentration3 = "Concentration_3_unit_source"
  ))
  expect_identical(get_unit_columns("concentration2")$unit, c(concentration2 = "Concentration_2_unit"))
  expect_identical(
    get_unit_columns(c("concentration3", "concentration"))$unit_source,
    c(concentration3 = "Concentration_3_unit_source", concentration = "Concentration_unit_source")
  )

  # the names follow the identifiers that are active
  with_identifiers(list(concentration = "Dose", concentration2 = "Dose_2"), {
    expect_identical(get_unit_columns("concentration")$unit, c(concentration = "Dose_unit"))
    expect_identical(get_unit_columns("concentration2")$unit_source, c(concentration2 = "Dose_2_unit_source"))
  })
  expect_identical(get_unit_columns("concentration")$unit, c(concentration = "Concentration_unit"))

  expect_error(get_unit_columns("drug"))
  expect_error(get_unit_columns(character(0)))
  expect_error(get_unit_columns(c("concentration", "concentration")))
  expect_error(get_unit_columns(NA_character_))
})

test_that("without the option the tables are as they are, for every assay of the objects", {
  for (se in list(.uc_sa(), .uc_combo())) {
    for (a in SummarizedExperiment::assayNames(se)) {
      base <- convert_se_assay_to_dt(se, a)
      .uc_expect_same_table(convert_se_assay_to_dt(se, a, include_units = FALSE), base, info = a)
      expect_length(.uc_unit_names(base), 0L)
    }
  }
})

test_that("the unit columns are added after the other columns of a single-experiment table, which do not change", {
  for (se in list(.uc_sa(), .uc_combo())) {
    se <- .uc_declare(se)
    for (a in SummarizedExperiment::assayNames(se)) {
      base <- convert_se_assay_to_dt(se, a)
      res <- .uc_warnings(convert_se_assay_to_dt(se, a, include_units = TRUE))
      expect_length(res$warnings, 0L)
      with <- res$value
      added <- setdiff(names(with), names(base))
      expect_identical(names(with), c(names(base), added), info = a)
      expect_true(all(added %in% .uc_unit_names(with)), info = a)
      .uc_expect_same_table(with[, names(base), with = FALSE], base, info = a)
    }
  }
})

test_that("a single-agent table has the unit of its drug in every row, for every assay", {
  se <- .uc_declare(.uc_sa())
  units <- .uc_units(se)
  expect_gt(length(unique(units)), 1L)
  for (a in SummarizedExperiment::assayNames(se)) {
    dt <- convert_se_assay_to_dt(se, a, include_units = TRUE)
    expect_setequal(.uc_unit_names(dt), c("Concentration_unit", "Concentration_unit_source"))
    expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]), info = a)
    expect_true(all(dt$Concentration_unit_source == "declared"), info = a)
    expect_false(anyNA(dt$Concentration_unit), info = a)
    expect_type(dt$Concentration_unit, "character")
  }
})

test_that("a combination table has the unit of each of its two drugs in every row, for every assay", {
  se <- .uc_declare(.uc_combo())
  units <- .uc_units(se)
  expect_gt(length(unique(units)), 1L)
  for (a in SummarizedExperiment::assayNames(se)) {
    dt <- convert_se_assay_to_dt(se, a, include_units = TRUE)
    expect_setequal(.uc_unit_names(dt), c(
      "Concentration_unit", "Concentration_unit_source",
      "Concentration_2_unit", "Concentration_2_unit_source"
    ))
    expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]), info = a)
    expect_identical(dt$Concentration_2_unit, unname(units[dt$Gnumber_2]), info = a)
    expect_true(all(dt$Concentration_unit_source == "declared"), info = a)
    expect_true(all(dt$Concentration_2_unit_source == "declared"), info = a)
  }
  # the first and the second drug differ in the unit in the same row
  dt <- convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
  expect_gt(sum(dt$Concentration_unit != dt$Concentration_2_unit), 0L)
})

test_that("the unit belongs to the drug: an id in both slots has one unit", {
  se <- .uc_combo()
  rd <- SummarizedExperiment::rowData(se)
  expect_length(intersect(as.character(rd$Gnumber), as.character(rd$Gnumber_2)), 0L)
  # the second drug of some rows gets the id of a drug of the first slot
  drug <- unique(as.character(rd$Gnumber))[[1L]]
  rd$Gnumber_2[rd$Gnumber_2 == unique(rd$Gnumber_2)[[1L]]] <- drug
  SummarizedExperiment::rowData(se) <- rd
  se <- set_drug_units(se, stats::setNames("nM", drug))
  dt <- suppressWarnings(convert_se_assay_to_dt(se, "Metrics", include_units = TRUE))
  expect_gt(sum(dt$Gnumber == drug), 0L)
  expect_gt(sum(dt$Gnumber_2 == drug), 0L)
  expect_true(all(dt$Concentration_unit[dt$Gnumber == drug] == "nM"))
  expect_true(all(dt$Concentration_2_unit[dt$Gnumber_2 == drug] == "nM"))
  expect_true(all(dt$Concentration_unit_source[dt$Gnumber == drug] == "declared"))
  expect_true(all(dt$Concentration_2_unit_source[dt$Gnumber_2 == drug] == "declared"))
})

test_that("the table of three drugs has the unit columns of the three slots", {
  se <- .uc_declare(.uc_triple())
  units <- .uc_units(se)
  dt <- convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
  expect_setequal(.uc_unit_names(dt), c(
    "Concentration_unit", "Concentration_unit_source",
    "Concentration_2_unit", "Concentration_2_unit_source",
    "Concentration_3_unit", "Concentration_3_unit_source"
  ))
  expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]))
  expect_identical(dt$Concentration_2_unit, unname(units[dt$Gnumber_2]))
  expect_identical(dt$Concentration_3_unit, unname(units[dt$Gnumber_3]))
})

test_that("the source of each unit is the source of the record", {
  se <- .uc_sa()
  drugs <- .uc_drugs(se)[1:3]
  se <- set_drug_units(se, stats::setNames(c("nM", "uM", "mM"), drugs), source = c("declared", "read", "assumed"))
  se <- set_drug_units(se, stats::setNames("uM", drugs[[2L]]), source = "converted", converted_from = "nM")
  rest <- setdiff(.uc_drugs(se), drugs)
  se <- set_drug_units(se, stats::setNames(rep("uM", length(rest)), rest))
  dt <- convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
  units <- c("nM", "uM", "mM")
  sources <- c("declared", "converted", "assumed")
  for (i in seq_along(drugs)) {
    rows <- dt[Gnumber == drugs[[i]]]
    expect_gt(NROW(rows), 0L)
    expect_true(all(rows$Concentration_unit == units[[i]]))
    expect_true(all(rows$Concentration_unit_source == sources[[i]]))
  }
  expect_true(all(dt[!Gnumber %in% drugs, Concentration_unit_source] == "declared"))
})

test_that("a legacy object gives uM, assumed, with the warning of get_drug_units once per session", {
  .reset_units_warning()
  se <- .uc_sa()
  expect_null(S4Vectors::metadata(se)[["drug_units"]])
  res <- .uc_warnings(convert_se_assay_to_dt(se, "Averaged", include_units = TRUE))
  expect_length(res$warnings, 1L)
  expect_s3_class(res$warnings[[1L]], "gDR_units_legacy_assumed")
  expect_s3_class(res$warnings[[1L]], "gDR_units_assumed")
  expect_match(conditionMessage(res$warnings[[1L]]), "read as uM (assumed, not declared)", fixed = TRUE)
  dt <- res$value
  expect_true(all(dt$Concentration_unit == get_default_concentration_unit()))
  expect_true(all(dt$Concentration_unit == "uM"))
  expect_true(all(dt$Concentration_unit_source == "assumed"))
  expect_false("Concentration_2_unit" %in% names(dt))

  # once per session, as get_drug_units() gives it, and the object is not written
  expect_no_warning(convert_se_assay_to_dt(se, "Metrics", include_units = TRUE))
  expect_null(S4Vectors::metadata(se)[["drug_units"]])

  # a table made without the option does not warn and does not spend the warning
  .reset_units_warning()
  expect_no_warning(convert_se_assay_to_dt(se, "Averaged"))
  expect_warning(convert_se_assay_to_dt(se, "Averaged", include_units = TRUE), class = "gDR_units_legacy_assumed")
})

test_that("a legacy combination reads uM, assumed, for both drugs", {
  .reset_units_warning()
  dt <- suppressWarnings(convert_se_assay_to_dt(.uc_combo(), "Metrics", include_units = TRUE))
  expect_true(all(dt$Concentration_unit == "uM" & dt$Concentration_2_unit == "uM"))
  expect_true(all(dt$Concentration_unit_source == "assumed" & dt$Concentration_2_unit_source == "assumed"))
})

test_that("a drug that the record does not list is read as get_drug_units() reads it", {
  .reset_units_warning()
  se <- set_drug_units(.uc_sa(), c(G00002 = "nM"))
  res <- .uc_warnings(convert_se_assay_to_dt(se, "Averaged", include_units = TRUE))
  expect_length(res$warnings, 1L)
  expect_s3_class(res$warnings[[1L]], "gDR_units_assumed")
  expect_match(conditionMessage(res$warnings[[1L]]), "has no entry for some of its drugs", fixed = TRUE)
  dt <- res$value
  expect_true(all(dt[Gnumber == "G00002", Concentration_unit] == "nM"))
  expect_true(all(dt[Gnumber == "G00002", Concentration_unit_source] == "declared"))
  expect_true(all(dt[Gnumber != "G00002", Concentration_unit] == "uM"))
  expect_true(all(dt[Gnumber != "G00002", Concentration_unit_source] == "assumed"))

  # the same rows as the getter reads
  .reset_units_warning()
  got <- suppressWarnings(get_drug_units(se))
  expect_identical(
    unique(dt[, .(drug = Gnumber, unit = Concentration_unit, unit_source = Concentration_unit_source)])[order(drug)],
    got[, .(drug, unit, unit_source)][order(drug)]
  )
})

test_that("the default unit is the one the getter assumes", {
  .reset_units_warning()
  testthat::local_mocked_bindings(get_default_concentration_unit = function() "nM", .package = "gDRutils")
  dt <- suppressWarnings(convert_se_assay_to_dt(.uc_sa(), "Metrics", include_units = TRUE))
  expect_true(all(dt$Concentration_unit == "nM"))
  expect_true(all(dt$Concentration_unit_source == "assumed"))
})

test_that("the unit columns do not depend on include_metadata", {
  se <- .uc_declare(.uc_combo())
  units <- .uc_units(se)
  rd <- SummarizedExperiment::rowData(se)
  for (a in c("Metrics", "Averaged", "excess")) {
    dt <- convert_se_assay_to_dt(se, a, include_metadata = FALSE, include_units = TRUE)
    expect_false("Gnumber" %in% names(dt))
    row_of <- match(dt$rId, rownames(se))
    expect_identical(dt$Concentration_unit, unname(units[as.character(rd$Gnumber)[row_of]]), info = a)
    expect_identical(dt$Concentration_2_unit, unname(units[as.character(rd$Gnumber_2)[row_of]]), info = a)
    base <- convert_se_assay_to_dt(se, a, include_metadata = FALSE)
    .uc_expect_same_table(dt[, names(base), with = FALSE], base, info = a)
  }
})

test_that("the unit columns survive the wide structure", {
  se <- .uc_declare(.uc_sa())
  units <- .uc_units(se)
  for (a in c("Averaged", "Normalized")) {
    base <- convert_se_assay_to_dt(se, a, wide_structure = TRUE)
    dt <- convert_se_assay_to_dt(se, a, wide_structure = TRUE, include_units = TRUE)
    expect_identical(NROW(dt), NROW(base), info = a)
    expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]), info = a)
    expect_true(all(dt$Concentration_unit_source == "declared"), info = a)
    .uc_expect_same_table(dt[, names(base), with = FALSE], base, info = a)
  }
})

test_that("the unit is that of the drug id of the object, not of the names the table is given", {
  se <- .uc_declare(.uc_sa()[1:4, ])
  units <- .uc_units(se)
  # unify_metadata changes the drug names of the table
  rd <- SummarizedExperiment::rowData(se)
  rd$DrugName[[2L]] <- rd$DrugName[[1L]]
  SummarizedExperiment::rowData(se) <- rd
  dt <- convert_se_assay_to_dt(se, "Metrics", unify_metadata = TRUE, include_units = TRUE)
  expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]))

  # merge_additional_variables changes the drug id of the table
  ref <- matrix(runif(4), nrow = 4, ncol = 1, dimnames = list(LETTERS[1:4], "c1"))
  se2 <- SummarizedExperiment::SummarizedExperiment(
    assays = list(RefGRvalue = ref),
    rowData = S4Vectors::DataFrame(
      rId = LETTERS[1:4], Gnumber = LETTERS[1:4], DrugName = paste0("Drug_", LETTERS[1:4]),
      Plate_number = c("B1", NA, "B3", NA)
    ),
    colData = S4Vectors::DataFrame(cnames = "c1")
  )
  se2 <- suppressWarnings(set_drug_units(se2, c(A = "nM", B = "uM", C = "mM", D = "pM")))
  dt2 <- suppressWarnings(
    convert_se_assay_to_dt(se2, "RefGRvalue", merge_additional_variables = TRUE, include_units = TRUE)
  )
  expect_identical(dt2[rId == "A", Gnumber], "A (Plate_number = B1)")
  expect_identical(dt2[order(rId), Concentration_unit], c("nM", "uM", "mM", "pM"))
  expect_true(all(dt2$Concentration_unit_source == "declared"))
})

test_that("an untreated tag, a missing value and an empty id have no unit", {
  se <- .uc_declare(.uc_combo())
  rd <- SummarizedExperiment::rowData(se)
  rd$Gnumber_2 <- as.character(rd$Gnumber_2)
  rd$Gnumber_2[1:2] <- c("vehicle", "untreated")
  rd$Gnumber_2[3:4] <- c(NA, "")
  SummarizedExperiment::rowData(se) <- rd
  units <- .uc_units(se)
  expect_false(any(c("vehicle", "untreated", "") %in% names(units)))
  dt <- convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
  untreated <- dt$rId %in% rownames(se)[1:4]
  expect_gt(sum(untreated), 0L)
  expect_true(all(is.na(dt$Concentration_2_unit[untreated])))
  expect_true(all(is.na(dt$Concentration_2_unit_source[untreated])))
  expect_false(anyNA(dt$Concentration_2_unit[!untreated]))
  # the drug of the first slot of the same rows has its unit
  expect_false(anyNA(dt$Concentration_unit))
})

test_that("the columns are named after the identifiers of the object", {
  se <- .uc_declare(.uc_sa())
  S4Vectors::metadata(se)[["identifiers"]][["concentration"]] <- "Dose"
  dt <- convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
  expect_true(all(c("Dose_unit", "Dose_unit_source") %in% names(dt)))
  expect_false("Concentration_unit" %in% names(dt))
  expect_identical(get_unit_columns("concentration")$unit, c(concentration = "Concentration_unit"))
})

test_that("the names follow the identifiers of the object, not those of the session", {
  se <- .uc_declare(.uc_sa())
  units <- .uc_units(se)
  S4Vectors::metadata(se)[["identifiers"]][["concentration"]] <- "Dose"
  # the session has its own concentration identifier, which is neither the default nor the object's
  with_identifiers(list(concentration = "SessionDose"), {
    dt <- convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
    # inside the converter the object decides ...
    expect_true(all(c("Dose_unit", "Dose_unit_source") %in% names(dt)))
    expect_setequal(.uc_unit_names(dt), c("Dose_unit", "Dose_unit_source"))
    expect_identical(dt$Dose_unit, unname(units[dt$Gnumber]))
    expect_true(all(dt$Dose_unit_source == "declared"))
    # ... and outside it the names are those of the session, which the call has left as they were
    expect_identical(get_unit_columns("concentration")$unit, c(concentration = "SessionDose_unit"))
    expect_identical(get_unit_columns("concentration")$unit_source, c(concentration = "SessionDose_unit_source"))
    expect_identical(get_env_identifiers("concentration"), "SessionDose")
    expect_false(any(c("SessionDose_unit", "Concentration_unit") %in% names(dt)))
  })
  expect_identical(get_unit_columns("concentration")$unit, c(concentration = "Concentration_unit"))
  expect_identical(get_env_identifiers("concentration"), "Concentration")
})

test_that("an object with its own drug column has the units of its drugs", {
  # the drug column of the object is not Gnumber: the identifiers of the object say which one it is
  rename_drug <- function(se, to = "DrugID") {
    rd <- SummarizedExperiment::rowData(se)
    names(rd)[names(rd) == "Gnumber"] <- to
    SummarizedExperiment::rowData(se) <- rd
    ids <- S4Vectors::metadata(se)[["identifiers"]]
    ids[["drug"]] <- to
    S4Vectors::metadata(se)[["identifiers"]] <- ids
    se
  }
  se <- rename_drug(.uc_sa())
  rd <- SummarizedExperiment::rowData(se)
  expect_false("Gnumber" %in% colnames(rd))
  drugs <- unique(as.character(rd$DrugID))
  units <- stats::setNames(rep_len(c("nM", "uM", "mM"), length(drugs)), drugs)
  expect_gt(length(unique(units)), 1L)
  se <- set_drug_units(se, units)
  expect_setequal(get_drug_units(se)$drug, drugs)
  for (a in c("Averaged", "Metrics")) {
    for (metadata in c(TRUE, FALSE)) {
      info <- paste(a, "include_metadata =", metadata)
      dt <- convert_se_assay_to_dt(se, a, include_metadata = metadata, include_units = TRUE)
      expect_identical("DrugID" %in% names(dt), metadata, info = info)
      expect_setequal(.uc_unit_names(dt), c("Concentration_unit", "Concentration_unit_source"))
      row_of <- match(dt$rId, rownames(se))
      expect_identical(dt$Concentration_unit, unname(units[as.character(rd$DrugID)[row_of]]), info = info)
      expect_true(all(dt$Concentration_unit_source == "declared"), info = info)
      expect_false(anyNA(dt$Concentration_unit), info = info)
    }
  }

  # a combination: the first drug in its own column, the second in the usual one
  se <- rename_drug(.uc_combo())
  rd <- SummarizedExperiment::rowData(se)
  drugs <- unique(c(as.character(rd$DrugID), as.character(rd$Gnumber_2)))
  units <- stats::setNames(rep_len(c("nM", "uM", "mM"), length(drugs)), drugs)
  se <- set_drug_units(se, units)
  dt <- convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)
  expect_identical(dt$Concentration_unit, unname(units[dt$DrugID]))
  expect_identical(dt$Concentration_2_unit, unname(units[dt$Gnumber_2]))
  expect_true(all(dt$Concentration_unit_source == "declared" & dt$Concentration_2_unit_source == "declared"))

  # the identifier is read as it stands: a drug column that the object has not got is no drug column,
  # although the object has a column named Gnumber
  se <- .uc_declare(.uc_sa())
  ids <- S4Vectors::metadata(se)[["identifiers"]]
  ids[["drug"]] <- "NoSuchColumn"
  S4Vectors::metadata(se)[["identifiers"]] <- ids
  expect_true("Gnumber" %in% colnames(SummarizedExperiment::rowData(se)))
  expect_error(suppressWarnings(convert_se_assay_to_dt(se, "Metrics", include_units = TRUE)), "no drug column")
})

test_that("an object without a drug column cannot give units", {
  ref <- matrix(runif(6), nrow = 3, ncol = 2, dimnames = list(LETTERS[1:3], c("c1", "c2")))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(RefGRvalue = ref),
    rowData = S4Vectors::DataFrame(rnames = LETTERS[1:3]),
    colData = S4Vectors::DataFrame(cnames = c("c1", "c2"))
  )
  expect_no_error(convert_se_assay_to_dt(se, "RefGRvalue"))
  expect_error(suppressWarnings(convert_se_assay_to_dt(se, "RefGRvalue", include_units = TRUE)), "no drug column")
})

test_that("a table that has a column of the unit already is refused", {
  se <- .uc_declare(.uc_sa())
  testthat::local_mocked_bindings(
    .convert_se_assay_to_dt = function(...) {
      data.table::data.table(rId = rownames(se)[1L], cId = colnames(se)[1L], Concentration_unit = "x")
    },
    .package = "gDRutils"
  )
  expect_error(convert_se_assay_to_dt(se, "Metrics", include_metadata = FALSE, include_units = TRUE), "already")
})

test_that("an empty table has the unit columns too", {
  se <- .uc_declare(.uc_sa())
  testthat::local_mocked_bindings(
    .convert_se_assay_to_dt = function(...) data.table::data.table(rId = character(0), cId = character(0)),
    .package = "gDRutils"
  )
  for (metadata in c(TRUE, FALSE)) {
    dt <- convert_se_assay_to_dt(se, "Metrics", include_metadata = metadata, include_units = TRUE)
    expect_identical(NROW(dt), 0L)
    expect_true(all(c("Concentration_unit", "Concentration_unit_source") %in% names(dt)))
    expect_type(dt$Concentration_unit, "character")
  }
  dt <- convert_se_assay_to_dt(se, "Metrics")
  expect_identical(NROW(dt), 0L)
  expect_false("Concentration_unit" %in% names(dt))
})

test_that("a record of a newer schema is refused when the units are asked for", {
  se <- .uc_sa()
  S4Vectors::metadata(se)[["drug_units"]] <- list(schema_version = 99L, units = list())
  expect_error(convert_se_assay_to_dt(se, "Metrics", include_units = TRUE), "update gDRutils")
  expect_no_error(convert_se_assay_to_dt(se, "Metrics"))
})

test_that("the time-course assays carry the unit columns", {
  tc <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  se <- tc[[get_supported_experiments("time-course")]]
  # a second drug: half of the rows get an id of their own
  rd <- SummarizedExperiment::rowData(se)
  second <- seq_len(NROW(rd)) %% 2L == 0L
  rd$Gnumber[second] <- paste0(rd$Gnumber[second], "_b")
  SummarizedExperiment::rowData(se) <- rd
  drugs <- .uc_drugs(se)
  expect_gt(length(drugs), 1L)
  se <- set_drug_units(se, stats::setNames(rep_len(c("nM", "uM"), length(drugs)), drugs))
  units <- .uc_units(se)
  # the assays of the standard time-course kind are bumpy matrices like the others
  SummarizedExperiment::assay(se, "Averaged") <- SummarizedExperiment::assay(se, "LogFoldChange")
  for (a in SummarizedExperiment::assayNames(se)) {
    base <- convert_se_assay_to_dt(se, a)
    dt <- convert_se_assay_to_dt(se, a, include_units = TRUE)
    expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]), info = a)
    expect_true(all(dt$Concentration_unit_source == "declared"), info = a)
    .uc_expect_same_table(dt[, names(base), with = FALSE], base, info = a)
  }

  # a time-course object without a record is a legacy object
  .reset_units_warning()
  legacy <- tc[[get_supported_experiments("time-course")]]
  expect_warning(dt <- convert_se_assay_to_dt(legacy, "LogFoldChange", include_units = TRUE),
                 class = "gDR_units_legacy_assumed")
  expect_true(all(dt$Concentration_unit == "uM" & dt$Concentration_unit_source == "assumed"))
})

###############
# MultiAssayExperiment
###############

.uc_mae <- function(units_sa = NULL, units_combo = NULL) {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  sa <- get_supported_experiments("sa")
  combo <- get_supported_experiments("combo")
  if (!is.null(units_sa)) {
    mae[[sa]] <- set_drug_units(mae[[sa]], units_sa)
  }
  if (!is.null(units_combo)) {
    mae[[combo]] <- set_drug_units(mae[[combo]], units_combo)
  }
  mae
}

# one unit per drug, the same in both experiments
.uc_all_units <- function(mae, units = c("nM", "uM", "mM")) {
  drugs <- unique(unlist(lapply(MultiAssayExperiment::experiments(mae), .uc_drugs)))
  stats::setNames(rep_len(units, length(drugs)), drugs)
}

test_that("convert_mae_assay_to_dt without the option is as it is", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  for (a in c("Metrics", "Averaged")) {
    base <- convert_mae_assay_to_dt(mae, a)
    .uc_expect_same_table(convert_mae_assay_to_dt(mae, a, include_units = FALSE), base, info = a)
    expect_length(.uc_unit_names(base), 0L)
  }
})

test_that("the experiments of an object that agree on the units are stacked with their unit columns", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  units <- .uc_all_units(mae)
  mae <- .uc_mae(units, units)
  for (a in c("Metrics", "Averaged")) {
    base <- convert_mae_assay_to_dt(mae, a)
    dt <- convert_mae_assay_to_dt(mae, a, include_units = TRUE)
    expect_identical(NROW(dt), NROW(base), info = a)
    expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]), info = a)
    has_second <- !is.na(dt$Gnumber_2)
    expect_gt(sum(has_second), 0L)
    expect_gt(sum(!has_second), 0L)
    expect_identical(dt$Concentration_2_unit[has_second], unname(units[dt$Gnumber_2[has_second]]), info = a)
    expect_true(all(is.na(dt$Concentration_2_unit[!has_second])), info = a)
    .uc_expect_same_table(dt[, names(base), with = FALSE], base, info = a)
  }
  # one experiment of the object
  sa <- get_supported_experiments("sa")
  dt <- convert_mae_assay_to_dt(mae, "Metrics", experiment_name = sa, include_units = TRUE)
  expect_identical(dt$Concentration_unit, unname(units[dt$Gnumber]))
  expect_false("Concentration_2_unit" %in% names(dt))
})

test_that("experiments that give one drug two units are not stacked with the unit columns", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  units <- .uc_all_units(mae)
  other <- units
  other[["G00004"]] <- "pM"
  mae <- .uc_mae(units, other)
  expect_error(
    convert_mae_assay_to_dt(mae, "Metrics", include_units = TRUE),
    "different concentration units"
  )
  err <- tryCatch(convert_mae_assay_to_dt(mae, "Metrics", include_units = TRUE), error = conditionMessage)
  # the rule of the merge: the same wording, the drug and the unit of each experiment
  expect_match(err, "'G00004'", fixed = TRUE)
  expect_match(err, "differ", fixed = TRUE)
  expect_match(err, "single-agent = ", fixed = TRUE)
  expect_match(err, "combination = pM (declared)", fixed = TRUE)
  expect_match(err, "experiment_name", fixed = TRUE)
  # the conversion has its own two remedies, as two sentences, and nothing of the merge
  tail_of_conversion <- paste0(
    ". If a recorded unit is wrong, correct it with set_drug_units(). ",
    "Convert one experiment at a time with 'experiment_name'."
  )
  expect_true(endsWith(err, tail_of_conversion))
  expect_false(grepl("rescaled|import it again|convert_concentration", err))
  # the first remedy carries its condition: it is not an instruction to every user of the error
  expect_false(grepl("Set the unit of the experiment", err, fixed = TRUE))
  expect_identical(lengths(regmatches(err, gregexpr("set_drug_units()", err, fixed = TRUE))), 1L)
  # a mass concentration against a molar one: the same tail, and not the line of the merge
  mass <- units
  mass[["G00004"]] <- "ug/mL"
  err_mass <- tryCatch(
    convert_mae_assay_to_dt(.uc_mae(units, mass), "Metrics", include_units = TRUE),
    error = conditionMessage
  )
  expect_match(err_mass, "combination = ug/mL (declared)", fixed = TRUE)
  expect_true(endsWith(err_mass, tail_of_conversion))
  expect_false(grepl("never converted|inputs must share", err_mass))

  # the merge rule finds the same contradiction in the two experiments
  sa <- get_supported_experiments("sa")
  combo <- get_supported_experiments("combo")
  report <- merge_compatibility(list(a = mae[[sa]], b = mae[[combo]]))
  expect_true(any(report$issues$severity == "contradiction" & grepl("'G00004'", report$issues$detail, fixed = TRUE)))

  # one experiment at a time is a table with one unit per drug
  dt <- convert_mae_assay_to_dt(mae, "Metrics", experiment_name = combo, include_units = TRUE)
  expect_true(all(dt[Gnumber == "G00004", Concentration_unit] == "pM"))
  dt <- convert_mae_assay_to_dt(mae, "Metrics", experiment_name = sa, include_units = TRUE)
  expect_true(all(dt[Gnumber == "G00004", Concentration_unit] == units[["G00004"]]))

  # without the option the table is made
  expect_no_error(convert_mae_assay_to_dt(mae, "Metrics"))
})

test_that("only the experiments that have the assay are compared", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  units <- .uc_all_units(mae)
  other <- units
  other[["G00004"]] <- "pM"
  mae <- .uc_mae(units, other)
  # the isobolograms exist in the combination experiment only
  expect_false("isobolograms" %in% SummarizedExperiment::assayNames(mae[[get_supported_experiments("sa")]]))
  dt <- convert_mae_assay_to_dt(mae, "isobolograms", include_units = TRUE)
  expect_true(all(dt[Gnumber == "G00004", Concentration_unit] == "pM"))
})

test_that("an assumed unit in one experiment against a declared unit in the other is a contradiction", {
  .reset_units_warning()
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  units <- .uc_all_units(mae, units = "nM")
  # the single-agent experiment records nM, the combination has no record: its drugs are uM, assumed
  mae <- .uc_mae(units_sa = units)
  expect_error(suppressWarnings(convert_mae_assay_to_dt(mae, "Metrics", include_units = TRUE)),
               "different concentration units")
  # the same unit, assumed in one of the experiments, is not a contradiction
  mae <- .uc_mae(units_sa = stats::setNames(rep("uM", length(units)), names(units)))
  .reset_units_warning()
  res <- .uc_warnings(convert_mae_assay_to_dt(mae, "Metrics", include_units = TRUE))
  expect_length(res$warnings, 1L)
  expect_s3_class(res$warnings[[1L]], "gDR_units_assumed")
  dt <- res$value
  expect_true(all(dt$Concentration_unit == "uM"))
  expect_setequal(unique(dt$Concentration_unit_source), c("declared", "assumed"))
})

test_that("an object of legacy experiments is stacked with assumed units and one warning", {
  .reset_units_warning()
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  res <- .uc_warnings(convert_mae_assay_to_dt(mae, "Metrics", include_units = TRUE))
  expect_length(res$warnings, 1L)
  expect_s3_class(res$warnings[[1L]], "gDR_units_legacy_assumed")
  expect_true(all(res$value$Concentration_unit == "uM"))
  expect_true(all(res$value$Concentration_unit_source == "assumed"))
})

test_that("convert_mae_assay_to_dt takes the option as a flag", {
  mae <- get_synthetic_data("finalMAE_small")
  expect_error(convert_mae_assay_to_dt(mae, "Metrics", include_units = "yes"))
  expect_error(convert_mae_assay_to_dt(mae, "Metrics", include_units = NA))
  se <- .uc_sa()
  expect_error(convert_se_assay_to_dt(se, "Metrics", include_units = "yes"))
  expect_error(convert_se_assay_to_dt(se, "Metrics", include_units = NULL))
})

# The units of the drugs of every row of the experiments of the object, found by the row id, which
# is the row name of its experiment: independent of the drug columns that a table has.
.uc_units_by_rid <- function(mae, units) {
  data.table::rbindlist(lapply(MultiAssayExperiment::experiments(mae), function(se) {
    rd <- SummarizedExperiment::rowData(se)
    slot_unit <- function(column) {
      if (column %in% colnames(rd)) unname(units[as.character(rd[[column]])]) else rep(NA_character_, NROW(rd))
    }
    data.table::data.table(rId = rownames(se), unit = slot_unit("Gnumber"), unit2 = slot_unit("Gnumber_2"))
  }))
}

test_that("the unit columns of the MAE converter go with each of its options", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  units <- .uc_all_units(mae)
  expect_gt(length(unique(units)), 1L)
  mae <- .uc_mae(units, units)
  by_rid <- .uc_units_by_rid(mae, units)
  expect_identical(anyDuplicated(by_rid$rId), 0L)
  options <- list(
    wide_structure = list(wide_structure = TRUE),
    include_metadata = list(include_metadata = FALSE),
    merge_additional_variables = list(merge_additional_variables = TRUE),
    drop_masked = list(drop_masked = FALSE)
  )
  for (a in c("Metrics", "Averaged")) {
    long <- convert_mae_assay_to_dt(mae, a)
    for (opt in names(options)) {
      info <- paste(a, opt)
      args <- options[[opt]]
      base <- do.call(convert_mae_assay_to_dt, c(list(mae, a), args))
      res <- .uc_warnings(do.call(convert_mae_assay_to_dt, c(list(mae, a, include_units = TRUE), args)))
      expect_length(res$warnings, 0L)
      dt <- res$value
      # the option does what it does without the units, and the units are added to its table
      expect_identical(NROW(dt), NROW(base), info = info)
      .uc_expect_same_table(dt[, names(base), with = FALSE], base, info = info)
      unit_names <- unname(unlist(get_unit_columns(c("concentration", "concentration2"))))
      expect_setequal(setdiff(names(dt), names(base)), unit_names)
      if (opt == "wide_structure") expect_lt(NROW(base), NROW(long))
      if (opt == "include_metadata") expect_false("Gnumber" %in% names(dt))
      # the unit of each row is that of its drugs, whatever the table has of them
      row_of <- match(dt$rId, by_rid$rId)
      expect_false(anyNA(row_of), info = info)
      expect_identical(dt$Concentration_unit, by_rid$unit[row_of], info = info)
      expect_identical(dt$Concentration_2_unit, by_rid$unit2[row_of], info = info)
      expect_true(all(dt$Concentration_unit_source == "declared"), info = info)
      has_second <- !is.na(dt$Concentration_2_unit)
      expect_gt(sum(has_second), 0L)
      expect_gt(sum(!has_second), 0L)
      expect_true(all(dt$Concentration_2_unit_source[has_second] == "declared"), info = info)
      expect_true(all(is.na(dt$Concentration_2_unit_source[!has_second])), info = info)
    }
  }
})
