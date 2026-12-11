context("legacy objects and concentration units")

# The golden objects of gDRtestData (inst/testdata/finalMAE_*.qs2) were stored before the unit of
# a drug was recorded: they are the legacy objects. These tests pin how the package treats an
# object without a record in metadata(se)$drug_units, and what the record of an object that has one
# goes through (validation, standardisation, subsetting, rbind and cbind).

.legacy_files <- function() {
  list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$")
}

.legacy_se <- function(mae = "finalMAE_small", experiment = "single-agent") {
  get_synthetic_data(mae)[[experiment]]
}

.legacy_record <- function(se) S4Vectors::metadata(se)[["drug_units"]]

.legacy_drugs <- function(se) unique(as.character(SummarizedExperiment::rowData(se)$Gnumber))

# A record for every drug of the object, the units alternating between nM and uM.
.legacy_declare <- function(se, units = c("nM", "uM")) {
  drugs <- .legacy_drugs(se)
  set_drug_units(se, stats::setNames(rep_len(units, length(drugs)), drugs))
}

test_that("the golden objects carry no record: they are legacy objects", {
  files <- .legacy_files()
  expect_gte(length(files), 13L)
  for (f in files) {
    mae <- get_synthetic_data(f)
    for (se in unname(as.list(MultiAssayExperiment::experiments(mae)))) {
      expect_null(.legacy_record(se), info = f)
      expect_false("drug_units" %in% names(S4Vectors::metadata(se)), info = f)
    }
  }
})

test_that("a legacy object reads as assumed uM, warns once, and is not changed by the read", {
  .reset_units_warning()
  se <- .legacy_se()
  before <- S4Vectors::metadata(se)
  expect_warning(out <- get_drug_units(se), class = "gDR_units_assumed")
  expect_identical(out$drug, .legacy_drugs(se))
  expect_true(all(out$unit == "uM"))
  expect_true(all(out$unit_source == "assumed"))
  # an assumed unit is never recorded as declared, and reading does not write the record
  expect_false(any(out$unit_source == "declared"))
  expect_identical(S4Vectors::metadata(se), before)
  expect_null(.legacy_record(se))
  # once per session
  expect_no_warning(get_drug_units(se))
  expect_no_warning(get_drug_units(.legacy_se("finalMAE_combo_matrix_small", "combination")))
})

test_that("a drug of a legacy object that is named but absent is an error, not an assumed uM", {
  .reset_units_warning()
  se <- .legacy_se()
  expect_error(suppressWarnings(get_drug_units(se, "G99999")), "not in the object")
})

test_that("merge of legacy with legacy does not stop", {
  se <- .legacy_se()
  other <- .legacy_se("finalMAE_small_no_noise")
  report <- merge_compatibility(list(a = se, b = other))
  expect_identical(sum(report$issues$severity == "contradiction"), 0L)
  expect_no_error(suppressWarnings(merge_SE(list(a = se, b = other))))
  # neither input is given a record by the merge
  merged <- suppressWarnings(merge_SE(list(a = se, b = other)))
  expect_null(.legacy_record(merged))
})

test_that("merge of legacy with legacy is reported as a difference once merge handles units (U3)", {
  skip(paste("U3 (units in merge_SE and merge_compatibility) is not merged yet: complete and unskip this test",
             "with U3. It must show that two legacy objects (both assumed uM) give a 'difference', never a",
             "'contradiction', and that merge_SE does not stop"))
  se <- .legacy_se()
  other <- .legacy_se("finalMAE_small_no_noise")
  report <- merge_compatibility(list(a = se, b = other))
  expect_identical(sum(report$issues$severity == "contradiction"), 0L)
  expect_no_error(suppressWarnings(merge_SE(list(a = se, b = other))))
})

# The golden objects do not satisfy the JSON schema as they are (they lack the experiment
# metadata); this gives every experiment the metadata that the schema asks for, as the test of
# validate_mae_with_schema() does.
.legacy_schema_ready <- function(mae) {
  for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
    se <- mae[[i]]
    S4Vectors::metadata(se) <- list(
      identifiers = get_SE_identifiers(se),
      experiment_metadata = list(
        title = "tt",
        description = "dummy_desc",
        experimentalist = "doej",
        duration = 10,
        sources = list(list(id = "testId", name = "dummyName"))
      )
    )
    mae[[i]] <- se
  }
  mae
}

.legacy_schema_status <- function(mae) {
  vapply(validate_mae_with_schema(mae), isTRUE, logical(1))
}

.legacy_declare_mae <- function(mae) {
  for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
    mae[[i]] <- .legacy_declare(mae[[i]])
  }
  mae
}

test_that("validate_MAE and validate_mae_with_schema pass with and without a record", {
  .reset_units_warning()
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  expect_null(.legacy_record(mae[[1L]]))
  with_record <- .legacy_declare_mae(mae)
  expect_false(is.null(.legacy_record(with_record[[1L]])))
  expect_no_error(validate_MAE(mae))
  expect_no_error(validate_MAE(with_record))

  ready <- .legacy_schema_ready(mae)
  without <- .legacy_schema_status(ready)
  expect_true(all(without))
  ready_record <- .legacy_declare_mae(ready)
  expect_false(is.null(.legacy_record(ready_record[[1L]])))
  expect_identical(.legacy_schema_status(ready_record), without)

  # a record that has drugs from a read file, or from a conversion, is as valid
  se <- ready_record[[1L]]
  drugs <- .legacy_drugs(se)
  se <- set_drug_units(se, stats::setNames("uM", drugs[[1L]]), source = "converted", converted_from = "nM")
  se <- set_drug_units(se, stats::setNames("nM", drugs[[2L]]), source = "read")
  ready_record[[1L]] <- se
  expect_identical(.legacy_schema_status(ready_record), without)
  with_record[[1L]] <- set_drug_units(with_record[[1L]], stats::setNames("uM", drugs[[1L]]),
                                      source = "converted", converted_from = "nM")
  expect_no_error(validate_MAE(with_record))
})

test_that("the record does not change what the JSON schema says about an object that fails it", {
  mae <- get_synthetic_data("finalMAE_small")
  without <- .legacy_schema_status(mae)
  expect_false(all(without))
  expect_identical(.legacy_schema_status(.legacy_declare_mae(mae)), without)
})

test_that("validate_MAE and the schema pass for every golden object, with and without a record", {
  for (f in .legacy_files()) {
    mae <- get_synthetic_data(f)
    expect_no_error(validate_MAE(mae))
    for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
      mae[[i]] <- .legacy_declare(mae[[i]])
    }
    expect_no_error(validate_MAE(mae))
  }
})

test_that("standardize_mae keeps a record, and does not invent one for a legacy object", {
  .reset_units_warning()
  local_identifiers(get_env_identifiers(simplify = FALSE))
  mae <- get_synthetic_data("finalMAE_small")
  legacy_std <- suppressWarnings(standardize_mae(mae))
  for (se in unname(as.list(MultiAssayExperiment::experiments(legacy_std)))) {
    expect_null(.legacy_record(se))
  }

  for (i in seq_along(MultiAssayExperiment::experiments(mae))) {
    mae[[i]] <- .legacy_declare(mae[[i]])
  }
  records <- lapply(MultiAssayExperiment::experiments(mae), .legacy_record)
  std <- suppressWarnings(standardize_mae(mae))
  expect_identical(lapply(MultiAssayExperiment::experiments(std), .legacy_record), records)
  std_off <- suppressWarnings(standardize_mae(mae, use_default = FALSE))
  expect_identical(lapply(MultiAssayExperiment::experiments(std_off), .legacy_record), records)
})

test_that("the record survives [ subsetting of rows and columns", {
  .reset_units_warning()
  se <- .legacy_declare(.legacy_se())
  record <- .legacy_record(se)
  expect_identical(.legacy_record(se[1:3, ]), record)
  expect_identical(.legacy_record(se[, 1:2]), record)
  expect_identical(.legacy_record(se[1:3, 1:2]), record)
  # a legacy object stays legacy
  legacy <- .legacy_se()
  expect_null(.legacy_record(legacy[1:3, ]))
})

# Measured by Arek (GDR-3995): rbind() and cbind() of SummarizedExperiments concatenate the
# metadata lists, so the result holds one 'drug_units' entry per input (two copies) and
# metadata(x)$drug_units, which is what the getter reads, gives the FIRST. These tests document
# it: a record of the second input that differs is silently ignored.
test_that("rbind of SummarizedExperiments gives two copies of the record and the first wins", {
  .reset_units_warning()
  se <- .legacy_se()
  top <- .legacy_declare(se[1:3, ], units = "nM")
  bottom <- .legacy_declare(se[4:6, ], units = "mM")
  both <- rbind(top, bottom)
  expect_identical(sum(names(S4Vectors::metadata(both)) == "drug_units"), 2L)
  expect_identical(.legacy_record(both), .legacy_record(top))
  out <- suppressWarnings(get_drug_units(both))
  top_drugs <- .legacy_drugs(top)
  expect_true(all(out[drug %in% top_drugs, unit] == "nM"))
  # the drugs only the second input had are not in the record of the first: assumed uM, a
  # warning that says so, and never the unit of the second input
  only_bottom <- setdiff(.legacy_drugs(bottom), top_drugs)
  if (length(only_bottom)) {
    .reset_units_warning()
    expect_warning(out <- get_drug_units(both), class = "gDR_units_assumed")
    expect_true(all(out[drug %in% only_bottom, unit] == "uM"))
    expect_true(all(out[drug %in% only_bottom, unit_source] == "assumed"))
  }
})

test_that("cbind of SummarizedExperiments gives two copies of the record and the first wins", {
  .reset_units_warning()
  se <- .legacy_se()
  left <- .legacy_declare(se[, 1:2], units = "nM")
  right <- .legacy_declare(se[, 3:4], units = "mM")
  both <- cbind(left, right)
  expect_identical(sum(names(S4Vectors::metadata(both)) == "drug_units"), 2L)
  expect_identical(.legacy_record(both), .legacy_record(left))
  expect_no_warning(out <- get_drug_units(both))
  expect_true(all(out$unit == "nM"))
  expect_true(all(out$unit_source == "declared"))
})

test_that("a record of schema_version 2L is refused by the getter and the setter", {
  .reset_units_warning()
  se <- .legacy_se()
  future <- list(schema_version = 2L, units = list(G00002 = list(unit = "nM", source = "declared")))
  S4Vectors::metadata(se)[["drug_units"]] <- future
  expect_error(get_drug_units(se), "schema_version 2")
  expect_error(get_drug_units(se), "update gDRutils")
  expect_error(set_drug_units(se, c(G00003 = "nM")), "update gDRutils")
  # refused, not read as a legacy object: no assumed-uM warning in its place
  expect_no_warning(try(get_drug_units(se), silent = TRUE))
  # and the stored record is left as it was
  expect_identical(.legacy_record(se), future)
  # inside a MultiAssayExperiment too
  mae <- get_synthetic_data("finalMAE_small")
  S4Vectors::metadata(mae[[1L]])[["drug_units"]] <- future
  expect_error(get_drug_units(mae[[1L]]), "update gDRutils")
})
