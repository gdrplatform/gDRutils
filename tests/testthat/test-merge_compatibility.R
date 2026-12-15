suppressWarnings(
  se_mc <- qs2::qs_read(
    system.file("testdata/finalMAE_small.qs2", package = "gDRtestData")
  )[["single-agent"]]
)

# the same data under another name for the drug column, with identifiers saying so
.with_drug_id <- function(se, name = "DrugID") {
  rd <- SummarizedExperiment::rowData(se)
  names(rd)[names(rd) == "Gnumber"] <- name
  SummarizedExperiment::rowData(se) <- rd
  ids <- get_SE_identifiers(se)
  ids$drug <- name
  suppressWarnings(set_SE_identifiers(se, ids))
}

.as_user_mc <- function(fn) {
  environment(fn) <- list2env(list(), parent = globalenv())
  fn
}

.fit_mc <- function(se, fit_source, fn = fit_drug_response_metrics, fit_args = list()) {
  suppressWarnings(apply_fit(
    se, fn, "single-agent", output_assay = "hill", fit_source = fit_source, fit_args = fit_args
  ))
}


test_that("merge_compatibility finds nothing to report for identical inputs", {
  report <- merge_compatibility(list(a = se_mc, b = se_mc))
  expect_s3_class(report, "merge_compatibility")
  expect_identical(NROW(report$issues), 0L)
  expect_setequal(report$identifiers$data_source, c("a", "b"))
  expect_false(any(report$identifiers$differs))
  expect_true(all(report$assays$present))
  expect_setequal(report$normalization_types$normalization_type, c("GR", "RV"))
  expect_output(print(report), "no differences")
})


test_that("merge_compatibility reports differing identifiers, assays and an input without provenance", {
  custom <- .with_drug_id(se_mc)
  fewer <- se_mc
  SummarizedExperiment::assays(fewer) <- SummarizedExperiment::assays(fewer)[
    setdiff(SummarizedExperiment::assayNames(fewer), "Controls")
  ]
  no_prov <- se_mc
  S4Vectors::metadata(no_prov)$provenance <- NULL

  report <- merge_compatibility(list(ref = se_mc, custom = custom, fewer = fewer, bare = no_prov))
  topics <- report$issues$topic
  expect_true(all(report$issues$severity == "difference"))
  expect_true("identifiers" %in% topics)
  expect_true("assays" %in% topics)
  expect_true("provenance" %in% topics)
  expect_identical(report$identifiers[report$identifiers$differs, ]$data_source, "custom")
  expect_identical(report$identifiers[report$identifiers$differs, ]$identifier, "drug")
  expect_false(report$assays[report$assays$data_source == "fewer" &
                               report$assays$assay == "Controls", ]$present)
  expect_output(print(report), "DrugID")
})


test_that("the same fit_source made by different methods is a contradiction; other settings are not", {
  other_fn <- .as_user_mc(function(dt) list(x_mean = mean(dt$x, na.rm = TRUE)))
  a <- .fit_mc(se_mc, "gDR")
  same_method <- .fit_mc(se_mc, "gDR", fit_args = list(pcutoff = 0.5))
  other_method <- .fit_mc(se_mc, "gDR", fn = other_fn)
  other_label <- .fit_mc(se_mc, "mine", fn = other_fn)

  settings <- merge_compatibility(list(a = a, b = same_method))
  expect_false("contradiction" %in% settings$issues$severity)
  expect_match(settings$issues$detail, "other settings")

  method <- merge_compatibility(list(a = a, b = other_method))
  expect_identical(method$issues[method$issues$severity == "contradiction", ]$topic, "fit_recipes")
  expect_match(method$issues[method$issues$severity == "contradiction", ]$detail, "fitted differently")

  expect_false("contradiction" %in% merge_compatibility(list(a = a, b = other_label))$issues$severity)
  expect_identical(NROW(merge_compatibility(list(a = a, b = a))$issues), 0L)
})


test_that("another function or solver from the same package is another method", {
  rec <- function(fn, solver = NULL, name = NULL) {
    list(called_by = "apply_fit", fn = .describe_fn(fn, name),
         fn_args = if (!is.null(solver)) list(solver = .describe_fn(solver)))
  }
  sig <- function(...) .recipe_signature(rec(...))

  expect_false(identical(sig(stats::median), sig(stats::quantile)))
  expect_false(identical(sig(stats::median, stats::optim), sig(stats::median, stats::nlminb)))
  expect_identical(sig(stats::median, stats::optim), sig(stats::median, stats::optim))

  # the package version is not part of the method
  other_version <- rec(stats::median)
  other_version$fn$version <- "0.0.1"
  other_version$fn$hash <- "0"
  expect_identical(.recipe_signature(other_version), sig(stats::median))

  # a function written in the session is known by its code, not by the name it was given
  user_fn <- .as_user_mc(function(x) mean(x))
  expect_identical(sig(user_fn, name = "f"), sig(user_fn, name = "g"))
})


test_that("fits of different kinds under one label are a difference, not a contradiction", {
  # e.g. the Metrics of a combination experiment come from another step than those of a
  # single-agent experiment, both labelled "gDR"
  a <- .fit_mc(se_mc, "gDR")
  step_fn <- .as_user_mc(function(se) se)
  b <- record_fit_provenance(se_mc, "hill", "gDR", step_fn)

  report <- merge_compatibility(list(a = a, b = b))
  expect_false("contradiction" %in% report$issues$severity)
  expect_true(any(grepl("different steps", report$issues$detail)))
})


test_that("merge_SE stops on a contradiction unless allow_mismatch = TRUE", {
  other_fn <- .as_user_mc(function(dt) list(x_mean = mean(dt$x, na.rm = TRUE)))
  a <- .fit_mc(se_mc, "gDR")
  b <- .fit_mc(se_mc, "gDR", fn = other_fn)

  expect_error(merge_SE(list(a = a, b = b)), "contradict each other.*fitted differently")
  expect_error(merge_SE(list(a = a, b = b)), "allow_mismatch = TRUE")
  expect_warning(
    merged <- merge_SE(list(a = a, b = b), allow_mismatch = TRUE),
    "contradict each other"
  )
  report <- S4Vectors::metadata(merged)$merge_report
  expect_true(report$allow_mismatch)
  expect_true("contradiction" %in% report$issues$severity)

  # and the same fits merge without a word
  expect_silent(merge_SE(list(a = a, b = a)))
})


test_that("merge_SE keeps its merge_report in the metadata, as plain data", {
  merged <- merge_SE(list(a = se_mc, b = se_mc))
  report <- S4Vectors::metadata(merged)$merge_report

  expect_true(all(c("identifiers", "assays", "fit_recipes", "issues", "target_identifiers",
                    "allow_mismatch") %in% names(report)))
  expect_false(report$allow_mismatch)
  expect_identical(report$target_identifiers, get_SE_identifiers(se_mc))
  expect_true(all(vapply(report[c("identifiers", "issues")], is.data.frame, logical(1))))

  f <- tempfile(fileext = ".qs2")
  qs2::qs_save(merged, f)
  expect_identical(S4Vectors::metadata(qs2::qs_read(f))$merge_report, report)
})


test_that("merge_SE renames the identifier columns of the other inputs and leaves the session alone", {
  reset_env_identifiers()
  on.exit(reset_env_identifiers(), add = TRUE)
  custom <- .with_drug_id(se_mc)

  # the first input names the columns of the result
  merged_custom_first <- merge_SE(list(custom = custom, ref = se_mc))
  expect_true("DrugID" %in% names(SummarizedExperiment::rowData(merged_custom_first)))
  expect_false("Gnumber" %in% names(SummarizedExperiment::rowData(merged_custom_first)))
  expect_identical(get_SE_identifiers(merged_custom_first, "drug"), "DrugID")
  # the session identifiers are as they were
  expect_identical(get_env_identifiers("drug"), "Gnumber")

  merged_ref_first <- merge_SE(list(ref = se_mc, custom = custom))
  expect_true("Gnumber" %in% names(SummarizedExperiment::rowData(merged_ref_first)))
  expect_false("DrugID" %in% names(SummarizedExperiment::rowData(merged_ref_first)))
  expect_identical(get_env_identifiers("drug"), "Gnumber")

  # the same data under another name merges into the same treatments, not into twice as many
  baseline <- merge_SE(list(a = se_mc, b = se_mc))
  expect_identical(dim(merged_ref_first), dim(baseline))
  expect_identical(NROW(SummarizedExperiment::rowData(merged_custom_first)),
                   NROW(SummarizedExperiment::rowData(baseline)))
  merged_dt <- convert_se_assay_to_dt(merged_ref_first, "Averaged")
  expect_false(any(is.na(merged_dt[["Gnumber"]])))

  report <- S4Vectors::metadata(merged_ref_first)$merge_report
  expect_true("identifiers" %in% report$issues$topic)
})


# the same data the way a PharmacoSet import stores it: one column for the cell line id
# and name, one for the drug id and name
.as_pset_like <- function(se) {
  cd <- SummarizedExperiment::colData(se)
  cd$Clid <- cd$CellLineName
  cd$clid <- NULL
  cd$CellLineName <- NULL
  SummarizedExperiment::colData(se) <- cd
  rd <- SummarizedExperiment::rowData(se)
  rd$Gnumber <- NULL
  SummarizedExperiment::rowData(se) <- rd
  ids <- get_SE_identifiers(se)
  ids[c("cellline", "cellline_name")] <- "Clid"
  ids[c("drug", "drug_name")] <- "DrugName"
  suppressWarnings(set_SE_identifiers(se, ids))
}


test_that(".to_target_identifiers copies a column shared by several identifiers to each target", {
  std <- list(cellline = "clid", cellline_name = "CellLineName", drug = "Gnumber", drug_name = "DrugName")
  shared <- list(cellline = "Clid", cellline_name = "Clid", drug = "DrugName", drug_name = "DrugName")

  # the shared column is renamed to one target and copied to the others
  dt <- data.table::data.table(Clid = c("A", "B"), DrugName = c("d1", "d2"), x = 1:2)
  out <- .to_target_identifiers(dt, shared, std)
  expect_setequal(names(out), c("clid", "CellLineName", "Gnumber", "DrugName", "x"))
  expect_identical(out$clid, c("A", "B"))
  expect_identical(out$CellLineName, c("A", "B"))
  expect_identical(out$Gnumber, c("d1", "d2"))
  expect_identical(out$DrugName, c("d1", "d2"))

  # the other way round: two columns onto one target name, the first identifier in the
  # target's order wins whatever the input's order, and no column is overwritten or lost
  for (own in list(std, rev(std))) {
    dt <- data.table::data.table(clid = "C1", CellLineName = "A", Gnumber = "G1", DrugName = "d1")
    out <- .to_target_identifiers(dt, own, shared)
    expect_setequal(names(out), c("Clid", "CellLineName", "Gnumber", "DrugName"))
    expect_identical(out$Clid, "C1")
    expect_identical(out$CellLineName, "A")
    expect_identical(out$DrugName, "d1")
  }

  # an identifier whose column is not in the table is skipped, the next one is used
  dt <- data.table::data.table(CellLineName = "A", Gnumber = "G1", DrugName = "d1")
  out <- .to_target_identifiers(dt, std, shared)
  expect_setequal(names(out), c("Clid", "Gnumber", "DrugName"))
  expect_identical(out$Clid, "A")

  # one-to-one renames are unchanged and an existing column is never overwritten
  dt <- data.table::data.table(DrugID = "G1", Gnumber = "other", clid = "C1")
  out <- .to_target_identifiers(dt, list(drug = "DrugID", cellline = "clid"),
                                list(drug = "Gnumber", cellline = "CellLineID"))
  expect_identical(names(out), c("DrugID", "Gnumber", "CellLineID"))
  expect_identical(out$Gnumber, "other")
})


test_that("merge_SE fills the name columns from an input whose identifiers share columns", {
  reset_env_identifiers()
  on.exit(reset_env_identifiers(), add = TRUE)
  pset <- .as_pset_like(se_mc)

  merged <- merge_SE(list(ref = se_mc, pset = pset))
  dt <- convert_se_assay_to_dt(merged, "Averaged")
  for (col in c("clid", "CellLineName", "Gnumber", "DrugName")) {
    expect_false(any(is.na(dt[[col]])), info = col)
  }
  expect_setequal(dt$CellLineName, SummarizedExperiment::colData(se_mc)$CellLineName)
  expect_setequal(dt$DrugName, SummarizedExperiment::rowData(se_mc)$DrugName)

  # the first input names the result: with the PSet-like input first, the ids and names
  # share its columns, and the columns it has not got stay empty for its rows
  merged_pset_first <- merge_SE(list(pset = pset, ref = se_mc))
  dt <- convert_se_assay_to_dt(merged_pset_first, "Averaged")
  for (col in c("Clid", "DrugName")) {
    expect_false(any(is.na(dt[[col]])), info = col)
  }
  for (col in c("CellLineName", "Gnumber")) {
    expect_true(all(is.na(dt[[col]][dt$data_source == "pset"])), info = col)
    expect_false(any(is.na(dt[[col]][dt$data_source == "ref"])), info = col)
  }
})


test_that("merge_SE keeps every input under provenance$sources, with its metadata", {
  fitted <- .fit_mc(se_mc, "mine")
  bare <- se_mc
  S4Vectors::metadata(bare)$provenance <- NULL

  merged <- suppressWarnings(merge_SE(list(fitted = fitted, bare = bare)))
  sources <- get_SE_provenance(merged)$sources

  expect_identical(names(sources), c("fitted", "bare"))
  expect_false(isTRUE(sources$fitted$recorded))
  expect_false(sources$bare$recorded)
  expect_identical(sources$bare$fits, list())
  expect_identical(sources$fitted$metadata$identifiers, S4Vectors::metadata(fitted)$identifiers)
  expect_identical(sources$fitted$metadata$fit_parameters, get_SE_fit_parameters(fitted))
  expect_identical(sources$fitted$metadata$versions, get_SE_processing_metadata(fitted)$versions)
  expect_identical(get_fit_provenance(merged, "hill", "mine", data_source = "fitted")$fit_source, "mine")
})


test_that("merge_MAE passes additional_col_name and discard_keys on to merge_SE", {
  mae <- get_synthetic_data("finalMAE_small")
  exp_name <- names(mae)[1]

  by_se <- merge_SE(list(a = mae[[exp_name]], b = mae[[exp_name]]), additional_col_name = "origin")
  by_mae <- suppressWarnings(merge_MAE(list(a = mae, b = mae), additional_col_name = "origin"))
  by_default <- suppressWarnings(merge_MAE(list(a = mae, b = mae)))

  cols <- function(se) names(convert_se_assay_to_dt(se, "Metrics"))
  expect_identical(cols(by_mae[[exp_name]]), cols(by_se))
  expect_true("origin" %in% cols(by_mae[[exp_name]]))
  expect_false("origin" %in% cols(by_default[[exp_name]]))
  expect_true("data_source" %in% cols(by_default[[exp_name]]))

  # merge_SE checks both arguments, so a bad value only errors if merge_MAE passes it on
  expect_error(suppressWarnings(merge_MAE(list(a = mae, b = mae), discard_keys = 1)), "character")
  expect_error(suppressWarnings(merge_MAE(list(a = mae, b = mae), additional_col_name = 1)), "string")
})
