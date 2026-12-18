listMAE <- lapply(list.files(system.file(package = "gDRtestData", "testdata"),
                             "final.*\\.qs2$", full.names = TRUE)[1:2], qs2::qs_read)
names(listMAE) <- c("MAE1", "MAE2")
listSE <- lapply(listMAE, function(x) x[[2]])
names(listSE) <- c("combo1", "combo2")

listMAE2 <- lapply(list.files(system.file(package = "gDRtestData", "testdata"),
                             "final.*\\.qs2$", full.names = TRUE)[1:2], qs2::qs_read)
listSE2 <- lapply(listMAE, function(x) x[[1]])
names(listSE2) <- c("combo1", "combo2")

listSE3 <- c(listSE[1], listSE2[2])

listSE4 <- c(listSE[1], ligand = qs2::qs_read(
  list.files(system.file(package = "gDRtestData", "testdata"),
             "Ligand.*\\.qs2$", full.names = TRUE)[1])[[1]])


test_that("merge_assay works as expected", {
  normalizedMerged <- merge_assay(listSE, "Normalized")
  checkmate::expect_list(normalizedMerged)
  testthat::expect_true(all(c("DT", "BM") == names(normalizedMerged)))
  checkmate::expect_data_table(normalizedMerged[[1]])
  checkmate::expect_class(normalizedMerged[[2]], "BumpyDataFrameMatrix")
})

test_that("merge_assay backfills missing fit_source to 'gDR'", {
  # drop fit_source from one SE so rbindlist(fill = TRUE) yields NA for its rows
  se2 <- listSE[[2]]
  dt2 <- convert_se_assay_to_dt(se2, "Metrics")
  dt2[, fit_source := NULL]
  SummarizedExperiment::assay(se2, "Metrics", withDimnames = FALSE) <-
    df_to_bm_assay(dt2)

  merged <- merge_assay(list(a = listSE[[1]], b = se2), "Metrics")
  expect_false(any(is.na(merged$DT$fit_source)))
  expect_identical(unique(merged$DT$fit_source), "gDR")
})

test_that("merge_metadata and identify_unique_se_metadata_fields work as expected", {
  metadata_fields <- identify_unique_se_metadata_fields(listSE)
  mergedMetadata <- merge_metadata(listSE, metadata_fields)
  expect_identical(names(mergedMetadata), metadata_fields)

  if ("experiment_metadata" %in% names(mergedMetadata)) {
    expect_true("sources" %in% names(mergedMetadata$experiment_metadata))
  }

  listSE2 <- listSE
  newMetaName <- "dummy_meta"
  S4Vectors::metadata(listSE2$combo1)[[newMetaName]] <- list()
  metadata_fields2 <- identify_unique_se_metadata_fields(listSE2)
  expect_true(newMetaName %in% metadata_fields2)
  mergedMetadata2 <- merge_metadata(listSE2, metadata_fields2)
  expect_true(newMetaName %in% names(mergedMetadata2))
})

test_that("merge_SE works as expected", {
  set_env_identifier("cellline", "CELL_LINE_ID")
  mergedSE <- purrr::quietly(merge_SE)(listSE)
  checkmate::expect_class(mergedSE$result, "SummarizedExperiment")
  S4Vectors::metadata(mergedSE$result)[["df_raw_data"]] <- list(NULL)
  validate_SE(mergedSE$result)

  additional_col_name <- "QCS"
  mergedSE2 <- purrr::quietly(merge_SE)(listSE, additional_col_name)
  assayNormalized <- convert_se_assay_to_dt(mergedSE2$result, "Metrics")
  expect_true(additional_col_name %in% names(assayNormalized))
  expect_identical(unique(assayNormalized[[additional_col_name]]), names(listSE))
  expect_identical(SummarizedExperiment::assayNames(listSE[[1]]),
                   SummarizedExperiment::assayNames(mergedSE$result))
  reset_env_identifiers()
})

test_that("merge_SE names an input without a name by its position", {
  merged <- purrr::quietly(merge_SE)(unname(listSE))$result
  expect_setequal(unique(convert_se_assay_to_dt(merged, "Metrics")$data_source), c("1", "2"))

  partly <- purrr::quietly(merge_SE)(list(a = listSE[[1]], listSE[[2]]))$result
  expect_setequal(unique(convert_se_assay_to_dt(partly, "Metrics")$data_source), c("a", "2"))
})

test_that("merge_SE keeps the identifiers it was built with in the metadata", {
  merged <- purrr::quietly(merge_SE)(listSE)$result
  expect_identical(S4Vectors::metadata(merged)$identifiers,
                   S4Vectors::metadata(listSE[[1]])$identifiers)

  # the first input has no identifiers of its own
  no_ids <- listSE[[1]]
  S4Vectors::metadata(no_ids)$identifiers <- NULL
  md <- S4Vectors::metadata(purrr::quietly(merge_SE)(list(a = no_ids, b = listSE[[2]]))$result)
  expect_false(anyNA(names(md)))
  expect_identical(md$identifiers, md$merge_report$target_identifiers)
})


test_that("merge_SE works as expected with combo matrix data", {
  mergedSE <- purrr::quietly(merge_SE)(listSE2)
  checkmate::expect_class(mergedSE$result, "SummarizedExperiment")
  S4Vectors::metadata(mergedSE$result)[["df_raw_data"]] <- list(NULL)
  validate_SE(mergedSE$result)

  additional_col_name <- "QCS"
  mergedSE2 <- purrr::quietly(merge_SE)(listSE2, additional_col_name)
  assayNormalized <- convert_se_assay_to_dt(mergedSE2$result, "Metrics")
  expect_true(additional_col_name %in% names(assayNormalized))
  expect_identical(unique(assayNormalized[[additional_col_name]]), names(listSE))
  expect_identical(SummarizedExperiment::assayNames(listSE2[[1]]),
                   SummarizedExperiment::assayNames(mergedSE$result))
})

test_that("merge_SE works as expected with mixed data types", {
  mergedSE <- purrr::quietly(merge_SE)(listSE3)
  checkmate::expect_class(mergedSE$result, "SummarizedExperiment")
  S4Vectors::metadata(mergedSE$result)[["df_raw_data"]] <- list(NULL)
  validate_SE(mergedSE$result)
})


test_that("merge_SE works with data with additional perturbations", {
  mergedSE <- purrr::quietly(merge_SE)(listSE4)
  checkmate::expect_class(mergedSE$result, "SummarizedExperiment")
  validate_SE(mergedSE$result)
  expect_equal(dim(mergedSE$result), c(10, 5))
})

test_that("merge_MAE works as expected with synthetic metadata injection", {
  custom_title <- "Unit Test Merged MAE"
  custom_source_id <- "test_dataset_001"

  mergedMAE <- purrr::quietly(merge_MAE)(
    listMAE,
    title = custom_title,
    source_id = custom_source_id
  )
  checkmate::expect_class(mergedMAE$result, "MultiAssayExperiment")
  validate_MAE(mergedMAE$result)

  mae_meta <- S4Vectors::metadata(mergedMAE$result)
  if (!is.null(mae_meta$.internal$DataSetDB$dataset)) {
    expect_equal(mae_meta$.internal$DataSetDB$dataset$title, custom_title)
    expect_equal(mae_meta$.internal$DataSetDB$dataset$sources[[1]]$id, custom_source_id)
  }

  se_meta <- S4Vectors::metadata(mergedMAE$result[[1]])$experiment_metadata
  expect_equal(se_meta$title, custom_title)
  expect_equal(se_meta$sources[[1]]$id, custom_source_id)

  expect_identical(
    SummarizedExperiment::assayNames(MultiAssayExperiment::experiments(listMAE[[1]])[[1]]),
    SummarizedExperiment::assayNames(MultiAssayExperiment::experiments(mergedMAE$result)[[1]])
  )

  listMAE_mixed <- listMAE
  MultiAssayExperiment::experiments(listMAE_mixed[[1]]) <- MultiAssayExperiment::experiments(listMAE_mixed[[1]])[2]
  mergedMAE2 <- purrr::quietly(merge_MAE)(listMAE_mixed)
  checkmate::expect_class(mergedMAE2$result, "MultiAssayExperiment")
  validate_MAE(mergedMAE2$result)
  expect_identical(
    SummarizedExperiment::assayNames(MultiAssayExperiment::experiments(listMAE_mixed[[1]])[[1]]),
    SummarizedExperiment::assayNames(MultiAssayExperiment::experiments(mergedMAE2$result)[[1]])
  )
})

test_that("merge_MAE passes additional_col_name on to merge_SE", {
  merged <- purrr::quietly(merge_MAE)(listMAE, additional_col_name = "screen")$result
  metrics <- convert_se_assay_to_dt(merged[[1]], "Metrics")
  expect_true("screen" %in% names(metrics))
  expect_false("data_source" %in% names(metrics))
  expect_setequal(unique(metrics$screen), names(listMAE))
})


###########################################################################
# Units of the drugs
###########################################################################

se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
sa_drugs <- .se_drug_ids(se_sa)

# the object with the unit of the drugs given (every drug by default), as one source
.mu <- function(se, unit = "uM", source = "declared", drugs = .se_drug_ids(se), ...) {
  set_drug_units(se, stats::setNames(rep(unit, length(drugs)), drugs), source = source, ...)
}
# the rows of the drugs given
.mu_rows <- function(se, drugs) {
  se[SummarizedExperiment::rowData(se)[[get_SE_identifiers(se, "drug")]] %in% drugs, ]
}
# the merged record of two inputs, as merge_SE() makes it
.mu_record <- function(...) {
  S4Vectors::metadata(suppressWarnings(merge_SE(list(...))))$drug_units
}
.mu_entry <- function(record, drug) record$units[[drug]]
# the warnings that an expression gives
.mu_warnings <- function(expr) {
  seen <- character(0)
  withCallingHandlers(
    expr,
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen
}

test_that("merge_SE stops when the same drug has different units", {
  uM <- .mu(se_sa)
  nM <- .mu(se_sa, "nM", drugs = sa_drugs[[1L]])

  # the line names the drug and both units, and says how to go on
  expect_error(merge_SE(list(a = uM, b = nM)), "contradict each other")
  expect_error(merge_SE(list(a = uM, b = nM)), sprintf("drug '%s'", sa_drugs[[1L]]), fixed = TRUE)
  expect_error(merge_SE(list(a = uM, b = nM)), "a = uM (declared), b = nM (declared)", fixed = TRUE)
  expect_error(merge_SE(list(a = uM, b = nM)), "set_drug_units()", fixed = TRUE)
  expect_error(merge_SE(list(a = uM, b = nM)), "convert_concentration()", fixed = TRUE)
  expect_error(merge_SE(list(a = uM, b = nM)), "not even with allow_mismatch = TRUE", fixed = TRUE)
  msg <- tryCatch(merge_SE(list(a = uM, b = nM)), error = conditionMessage)
  expect_false(grepl("convert_units|merge anyway", msg))
  # the other way round, and with three inputs
  expect_error(merge_SE(list(a = nM, b = uM)), "b = uM")
  expect_error(merge_SE(list(a = uM, b = uM, c = nM)), "c = nM")
  # an input without a name is named by its position
  expect_error(merge_SE(list(uM, nM)), "1 = uM (declared), 2 = nM (declared)", fixed = TRUE)
  # every unit conflict stops it, not only uM against another unit
  expect_error(merge_SE(list(a = .mu(se_sa, "mM"), b = .mu(se_sa, "nM"))), "contradict each other")
  expect_error(merge_SE(list(a = .mu(se_sa, "ug/mL"), b = .mu(se_sa, "ng/mL"))), "never converted")
  expect_error(merge_SE(list(a = .mu(se_sa, "ug/mL"), b = uM)), "contradict each other")

  # the same units merge, in any unit, and with any source
  expect_no_error(suppressWarnings(merge_SE(list(a = .mu(se_sa, "nM"), b = .mu(se_sa, "nM", "read")))))
  expect_no_error(suppressWarnings(merge_SE(list(a = .mu(se_sa, "ug/mL"), b = .mu(se_sa, "ug/mL")))))
  expect_no_error(suppressWarnings(merge_SE(list(
    a = .mu(se_sa, "uM", "read"),
    b = .mu(se_sa, "uM", "converted", converted_from = "nM")
  ))))
})

test_that("merge_SE stops for a legacy first input against a declared non-uM unit", {
  legacy <- se_sa
  nM <- .mu(se_sa, "nM", drugs = sa_drugs[[1L]])
  expect_error(merge_SE(list(legacy = legacy, b = nM)), "legacy = uM (assumed), b = nM (declared)", fixed = TRUE)
  expect_error(merge_SE(list(b = nM, legacy = legacy)), "b = nM (declared), legacy = uM (assumed)", fixed = TRUE)
  # an input without identifiers either
  bare <- legacy
  S4Vectors::metadata(bare)$identifiers <- NULL
  expect_error(suppressWarnings(merge_SE(list(bare = bare, b = nM))), "bare = uM (assumed)", fixed = TRUE)
  # assumed uM against declared uM, and both assumed, merge and are reported
  expect_no_error(merged <- suppressWarnings(merge_SE(list(legacy = legacy, b = .mu(se_sa)))))
  report <- S4Vectors::metadata(merged)$merge_report
  expect_identical(unique(report$issues[report$issues$topic == "units", ]$severity), "difference")
  expect_no_error(merged <- suppressWarnings(merge_SE(list(a = legacy, b = legacy))))
  report <- S4Vectors::metadata(merged)$merge_report
  expect_identical(unique(report$issues[report$issues$topic == "units", ]$severity), "difference")
})

test_that("allow_mismatch does not merge units that contradict each other", {
  uM <- .mu(se_sa)
  nM <- .mu(.mu(se_sa), "nM", drugs = sa_drugs[1:2])
  # it stops with or without the argument, with the message that says so, and warns of nothing
  for (allow in c(FALSE, TRUE)) {
    warned <- .mu_warnings(err <- tryCatch(merge_SE(list(a = uM, b = nM), allow_mismatch = allow),
                                           error = conditionMessage))
    expect_length(warned, 0L)
    expect_match(err, "contradict each other", info = allow)
    expect_match(err, sprintf("drugs '%s', '%s'", sa_drugs[[1L]], sa_drugs[[2L]]), fixed = TRUE, info = allow)
    expect_match(err, "not even with allow_mismatch = TRUE", fixed = TRUE, info = allow)
  }
  # also against an input that only assumes its unit
  expect_error(merge_SE(list(a = se_sa, b = nM), allow_mismatch = TRUE), "a = uM (assumed)", fixed = TRUE)

  # a contradiction of the fits is what allow_mismatch is for: it still merges, with a warning
  fit_with <- function(se, fn) {
    suppressWarnings(apply_fit(se, fn, "single-agent", output_assay = "hill", fit_source = "gDR", native = TRUE))
  }
  other_fn <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
  environment(other_fn) <- list2env(list(), parent = globalenv())
  fa <- fit_with(uM, fit_drug_response_metrics)
  fb <- fit_with(uM, other_fn)
  expect_error(merge_SE(list(a = fa, b = fb)), "fitted differently.*allow_mismatch = TRUE")
  expect_warning(merge_SE(list(a = fa, b = fb), allow_mismatch = TRUE), "fitted differently")
  # with both kinds of contradiction, the units are what stops it, and the message names them only
  fb_nM <- .mu(fb, "nM", drugs = sa_drugs[[1L]])
  err <- tryCatch(merge_SE(list(a = fa, b = fb_nM), allow_mismatch = TRUE), error = conditionMessage)
  expect_match(err, sprintf("drug '%s'", sa_drugs[[1L]]), fixed = TRUE)
  expect_false(grepl("fitted differently", err, fixed = TRUE))
})

test_that("the merged record is derived per drug", {
  uM <- .mu(se_sa)
  record <- .mu_record(a = uM, b = uM)
  # one record over all inputs: not one per input
  expect_identical(names(record), c("schema_version", "units"))
  expect_identical(record$schema_version, 1L)
  expect_setequal(names(record$units), sa_drugs)
  expect_false(any(c("a", "b") %in% names(S4Vectors::metadata(merge_SE(list(a = uM, b = uM))))))
  expect_true(all(vapply(record$units, function(e) identical(e$unit, "uM") && identical(e$source, "declared"),
                         logical(1))))
  merged <- merge_SE(list(a = uM, b = uM))
  .reset_units_warning()
  expect_no_warning(got <- get_drug_units(merged))
  expect_identical(got$unit_source, rep("declared", length(sa_drugs)))
  # the merged object, with its record, is a valid SE and survives a round trip
  expect_no_error(validate_SE(merged))
  f <- tempfile(fileext = ".qs2")
  qs2::qs_save(merged, f)
  expect_identical(S4Vectors::metadata(qs2::qs_read(f))$drug_units, S4Vectors::metadata(merged)$drug_units)

  # the unit of a drug is kept, in any unit
  nM <- .mu(se_sa, "nM", "read")
  record <- .mu_record(a = nM, b = nM)
  expect_identical(.mu_entry(record, sa_drugs[[1L]])$unit, "nM")
  expect_identical(.mu_entry(record, sa_drugs[[1L]])$source, "read")

  # the strongest source: declared, then read, then converted; an input that assumed it wins
  one <- function(source, from = NULL, unit = "uM") {
    .mu(se_sa, unit, source, sa_drugs[[1L]], converted_from = from)
  }
  source_of <- function(a, b) .mu_entry(.mu_record(a = a, b = b), sa_drugs[[1L]])$source
  expect_identical(source_of(one("declared"), one("declared")), "declared")
  expect_identical(source_of(one("declared"), one("read")), "declared")
  expect_identical(source_of(one("read"), one("declared")), "declared")
  expect_identical(source_of(one("read"), one("converted", "nM")), "read")
  expect_identical(source_of(one("converted", "nM"), one("declared")), "declared")
  expect_identical(source_of(one("converted", "nM"), one("converted", "nM")), "converted")
  expect_identical(source_of(one("assumed"), one("assumed")), "assumed")
  expect_identical(source_of(one("assumed"), one("declared")), "assumed")
  expect_identical(source_of(one("read"), one("assumed")), "assumed")
  expect_identical(source_of(one("converted", "nM"), one("assumed")), "assumed")
  # an assumed unit is never recorded as declared
  expect_false(any(c(source_of(one("assumed"), one("declared")),
                     source_of(one("declared"), one("assumed"))) == "declared"))
  # a drug that is converted in every input keeps where it came from
  entry <- .mu_entry(.mu_record(a = one("converted", "nM"), b = one("converted", "nM")), sa_drugs[[1L]])
  expect_identical(entry$converted_from, "nM")
  expect_null(.mu_entry(.mu_record(a = one("converted", "nM"), b = one("declared")), sa_drugs[[1L]])$converted_from)
  # the same holds for an unused drug in the other slots of an entry
  expect_named(entry, c("unit", "source", "converted_from"))
})

test_that("the merged record copies the drugs of one input and covers the drugs of all", {
  from_a <- .mu(se_sa, "nM", "converted", sa_drugs[1:6], converted_from = "pM")
  # the unit of the rest of a is left to the default
  a <- .mu_rows(from_a, sa_drugs[1:6])
  b <- .mu_rows(.mu(se_sa, "uM", "read"), sa_drugs[5:10])
  # drugs 5 and 6 are in both: nM against uM
  expect_error(merge_SE(list(a = a, b = b)), "contradict each other")
  b <- .mu_rows(.mu(se_sa, "nM", "declared"), sa_drugs[5:10])
  record <- .mu_record(a = a, b = b)
  expect_setequal(names(record$units), sa_drugs)
  # a drug of one input is the entry of that input
  expect_identical(record$units[[sa_drugs[[1L]]]],
                   list(unit = "nM", source = "converted", converted_from = "pM"))
  expect_identical(record$units[[sa_drugs[[10L]]]],
                   list(unit = "nM", source = "declared", converted_from = NULL))
  # a drug of both: the unit, the strongest source
  expect_identical(record$units[[sa_drugs[[5L]]]]$source, "declared")

  # only the drugs that are in the merged object are in the record, though the inputs'
  # records list all ten
  expect_setequal(names(S4Vectors::metadata(a)$drug_units$units), sa_drugs[1:6])
  a_all <- .mu_rows(.mu(se_sa, "nM"), sa_drugs[1:3])
  expect_setequal(names(S4Vectors::metadata(a_all)$drug_units$units), sa_drugs)
  b_all <- .mu_rows(.mu(se_sa, "nM"), sa_drugs[4:6])
  expect_setequal(names(.mu_record(a = a_all, b = b_all)$units), sa_drugs[1:6])
})

test_that("a legacy input is assumed uM in the merged record; two legacy inputs leave no record", {
  legacy_rows <- .mu_rows(se_sa, sa_drugs[1:6])
  declared_rows <- .mu_rows(.mu(se_sa, "uM", "declared"), sa_drugs[5:10])

  record <- .mu_record(legacy = legacy_rows, declared = declared_rows)
  expect_setequal(names(record$units), sa_drugs)
  sources <- vapply(record$units, `[[`, character(1), "source")
  # drugs of the legacy input, shared or not, are assumed; the other drugs are as declared
  expect_identical(unname(sources[sa_drugs[1:6]]), rep("assumed", 6L))
  expect_identical(unname(sources[sa_drugs[7:10]]), rep("declared", 4L))
  expect_true(all(vapply(record$units, function(e) identical(e$unit, "uM"), logical(1))))
  # and with the legacy object last
  record <- .mu_record(declared = declared_rows, legacy = legacy_rows)
  expect_identical(unname(vapply(record$units, `[[`, character(1), "source")[sa_drugs[5:6]]),
                   rep("assumed", 2L))

  # no input says anything about units: the merged object does not either
  merged <- suppressWarnings(merge_SE(list(a = se_sa, b = se_sa)))
  expect_null(S4Vectors::metadata(merged)$drug_units)
  expect_false("drug_units" %in% names(S4Vectors::metadata(merged)))
})

test_that("merge_SE keeps the unit record of every input under provenance$sources", {
  read <- .mu(se_sa, "uM", "read")
  nM <- .mu(se_sa, "nM", "read")
  legacy <- se_sa
  merged <- suppressWarnings(merge_SE(list(a = read, legacy = legacy)))
  sources <- get_SE_provenance(merged)$sources
  expect_identical(sources$a$metadata$drug_units, S4Vectors::metadata(read)$drug_units)
  expect_null(sources$legacy$metadata$drug_units)

  # merged again, with another input: the record of the merge is the input of the next
  again <- suppressWarnings(merge_SE(list(m = merged, c = read), additional_col_name = "origin"))
  expect_identical(get_SE_provenance(again)$sources$m$metadata$drug_units,
                   S4Vectors::metadata(merged)$drug_units)
  # and what is derived is checked again: the assumed drugs of the first merge stay assumed
  expect_error(merge_SE(list(m = merged, c = nM), additional_col_name = "origin"),
               "m = uM (assumed), c = nM (read)", fixed = TRUE)
})

test_that("merge_metadata derives the record of the drugs and nests nothing else of it", {
  a <- .mu(se_sa, "nM")
  b <- .mu(se_sa, "nM", "read")
  fields <- identify_unique_se_metadata_fields(list(a = a, b = b))
  expect_true("drug_units" %in% fields)
  merged <- merge_metadata(list(a = a, b = b), fields)
  expect_identical(names(merged$drug_units), c("schema_version", "units"))
  expect_identical(merged$drug_units, .mu_record(a = a, b = b))
  # inputs without a name
  expect_identical(names(merge_metadata(list(a, b), fields)$drug_units), c("schema_version", "units"))
  expect_identical(merge_metadata(list(se_sa, se_sa), "drug_units")$drug_units, list())
})

test_that("merge_metadata gives no record for a drug that has different units", {
  # merge_SE() stops before; a direct call has no single unit to record, and says so
  uM <- .mu(se_sa)
  nM <- .mu(se_sa, "nM", drugs = sa_drugs[1:2])
  expect_error(merge_metadata(list(a = uM, b = nM), "drug_units"),
               sprintf("units of the drugs '%s', '%s' differ", sa_drugs[[1L]], sa_drugs[[2L]]), fixed = TRUE)
  expect_no_error(merge_metadata(list(a = uM, b = uM), "drug_units"))
})

test_that("merge_assay stops for different units, as a second layer", {
  uM <- .mu(se_sa)
  nM <- .mu(se_sa, "nM", drugs = sa_drugs[[1L]])
  expect_error(merge_assay(list(a = uM, b = nM), "Metrics"), "contradict each other")
  expect_error(merge_assay(list(a = uM, b = nM), "Normalized"), sprintf("drug '%s'", sa_drugs[[1L]]), fixed = TRUE)
  expect_error(merge_assay(list(a = uM, b = nM), "Metrics"), "set_drug_units()", fixed = TRUE)
  expect_error(merge_assay(list(se_sa, .mu(se_sa, "nM")), "Metrics"),
               "1 = uM (assumed), 2 = nM (declared)", fixed = TRUE)
  # there is no way around it: the argument of merge_SE() does not exist here
  expect_false("allow_mismatch" %in% names(formals(merge_assay)))
  expect_error(merge_assay(list(a = uM, b = nM), "Metrics", allow_mismatch = TRUE), "unused argument")

  # equal units, and differences, do not stop it
  expect_no_warning(merge_assay(list(a = uM, b = uM), "Metrics"))
  expect_no_error(merge_assay(list(a = se_sa, b = uM), "Metrics"))
  expect_no_error(merge_assay(list(a = se_sa, b = se_sa), "Metrics"))
  # only the units are checked: a contradiction of the fits is merge_SE()'s to stop on
  other_fn <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
  environment(other_fn) <- list2env(list(), parent = globalenv())
  a <- suppressWarnings(apply_fit(uM, fit_drug_response_metrics, "single-agent", output_assay = "hill",
                                  fit_source = "gDR", native = TRUE))
  b <- suppressWarnings(apply_fit(uM, other_fn, "single-agent", output_assay = "hill", fit_source = "gDR",
                                  native = TRUE))
  expect_error(merge_SE(list(a = a, b = b)), "fitted differently")
  expect_no_error(merge_assay(list(a = a, b = b), "Metrics"))
})

test_that("merge_SE reports a unit contradiction once, whatever the number of assays", {
  uM <- .mu(se_sa)
  nM <- .mu(se_sa, "nM", drugs = sa_drugs[[1L]])
  expect_gt(length(SummarizedExperiment::assayNames(uM)), 1L)
  msg <- tryCatch(merge_SE(list(a = uM, b = nM), allow_mismatch = TRUE), error = conditionMessage)
  expect_length(gregexpr("contradict each other", msg, fixed = TRUE)[[1L]], 1L)
  expect_length(gregexpr(sprintf("drug '%s'", sa_drugs[[1L]]), msg, fixed = TRUE)[[1L]], 1L)
  expect_length(.mu_warnings(merge_SE(list(a = uM, b = uM))), 0L)
})

test_that("merge_MAE checks the units of every drug over all experiments of all inputs", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  experiments <- names(MultiAssayExperiment::experiments(mae))
  expect_gt(length(experiments), 1L)
  # the drugs of the experiments are the same ones: the experiments are bound into one table
  shared <- Reduce(intersect, lapply(experiments, function(e) .se_drug_ids(mae[[e]])))
  expect_gt(length(shared), 0L)

  with_units <- function(mae, unit, which = experiments, source = "declared") {
    for (e in which) {
      MultiAssayExperiment::experiments(mae)[[e]] <- .mu(mae[[e]], unit, source)
    }
    mae
  }
  uM <- with_units(mae, "uM")
  drug_of <- function(e) .se_drug_ids(mae[[e]])[[1L]]

  # one experiment in another unit stops the merge; the message names the drug, the input and the
  # experiment of each unit, and allow_mismatch does not help
  for (e in experiments) {
    nM <- with_units(uM, "nM", e)
    expect_error(merge_MAE(list(a = uM, b = nM)), "contradict each other", info = e)
    expect_error(merge_MAE(list(a = uM, b = nM)), sprintf("'%s'", drug_of(e)), fixed = TRUE, info = e)
    expect_error(merge_MAE(list(a = uM, b = nM)), sprintf("b/%s = nM (declared)", e), fixed = TRUE, info = e)
    expect_error(merge_MAE(list(a = uM, b = nM), allow_mismatch = TRUE),
                 "not even with allow_mismatch = TRUE", fixed = TRUE, info = e)
  }

  # the same drug in another unit in another experiment of the inputs: the experiments are bound
  # into one table, so this stops too, also when the experiments are in one input
  mixed <- with_units(with_units(mae, "nM", experiments[[1L]]), "uM", experiments[[2L]])
  expect_error(merge_MAE(list(a = mixed, b = mixed)), "contradict each other")
  expect_error(merge_MAE(list(a = mixed)),
               sprintf("a/%s = nM (declared), a/%s = uM (declared)", experiments[[1L]], experiments[[2L]]),
               fixed = TRUE)
  # or in different inputs, one of which does not have the experiment the other has
  first_only <- uM
  MultiAssayExperiment::experiments(first_only) <- MultiAssayExperiment::experiments(first_only)[1L]
  second_only <- with_units(uM, "nM")
  MultiAssayExperiment::experiments(second_only) <- MultiAssayExperiment::experiments(second_only)[2L]
  expect_error(merge_MAE(list(a = first_only, b = second_only)),
               sprintf("a/%s = uM (declared), b/%s = nM (declared)", experiments[[1L]], experiments[[2L]]),
               fixed = TRUE)
  # an input that does not have an experiment takes no part in its comparison, when the units agree
  second_uM <- uM
  MultiAssayExperiment::experiments(second_uM) <- MultiAssayExperiment::experiments(second_uM)[2L]
  expect_no_error(merge_MAE(list(a = uM, b = second_uM)))
  expect_no_error(merge_MAE(list(a = with_units(mae, "nM"), b = with_units(mae, "nM"))))
  # a legacy experiment against a declared nM one
  expect_error(merge_MAE(list(a = mae, b = with_units(uM, "nM"))),
               sprintf("a/%s = uM (assumed)", experiments[[1L]]), fixed = TRUE)
  # three inputs
  expect_error(merge_MAE(list(a = uM, b = uM, c = with_units(uM, "nM", experiments[[2L]]))),
               sprintf("c/%s = nM", experiments[[2L]]), fixed = TRUE)
  # unnamed inputs are named by their position
  expect_error(merge_MAE(list(uM, with_units(uM, "nM", experiments[[1L]]))),
               sprintf("2/%s = nM (declared)", experiments[[1L]]), fixed = TRUE)
  # inputs that agree merge, and the merged objects keep one record per experiment
  merged <- merge_MAE(list(a = uM, b = uM))
  expect_identical(names(MultiAssayExperiment::experiments(merged)), experiments)
})

test_that("a message of merge_SE() under merge_MAE() names the experiment", {
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  experiments <- names(MultiAssayExperiment::experiments(mae))
  other_fn <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
  environment(other_fn) <- list2env(list(), parent = globalenv())
  e <- "single-agent"
  fit_with <- function(fn) {
    out <- mae
    se <- suppressWarnings(apply_fit(mae[[e]], fn, e, output_assay = "hill", fit_source = "gDR", native = TRUE))
    MultiAssayExperiment::experiments(out)[[e]] <- se
    out
  }
  a <- fit_with(fit_drug_response_metrics)
  b <- fit_with(other_fn)
  # the contradiction of the fits is one experiment's; the error and the warning say which
  expect_error(merge_MAE(list(a = a, b = b)), sprintf("experiment '%s': the inputs contradict", e))
  expect_warning(merge_MAE(list(a = a, b = b), allow_mismatch = TRUE),
                 sprintf("experiment '%s': the inputs contradict", e))
  # the condition keeps its class
  expect_s3_class(tryCatch(merge_MAE(list(a = a, b = b)), error = identity), "simpleError")
})
