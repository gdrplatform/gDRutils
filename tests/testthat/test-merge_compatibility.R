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

# The fixtures carry no unit record (they predate units): a legacy object. The same object
# with the unit of every drug declared, or of the drugs given.
.mc_units <- function(se, unit = "uM", source = "declared", drugs = .se_drug_ids(se), ...) {
  set_drug_units(se, stats::setNames(rep(unit, length(drugs)), drugs), source = source, ...)
}
se_declared <- .mc_units(se_mc)
mc_drugs <- .se_drug_ids(se_mc)

# the issues of the units of two inputs
.unit_issues_of <- function(...) {
  issues <- merge_compatibility(list(...))$issues
  issues[issues$topic == "units", ]
}


test_that("merge_compatibility finds nothing to report for identical inputs", {
  report <- merge_compatibility(list(a = se_declared, b = se_declared))
  expect_s3_class(report, "merge_compatibility")
  expect_identical(NROW(report$issues), 0L)
  expect_setequal(report$identifiers$data_source, c("a", "b"))
  expect_false(any(report$identifiers$differs))
  expect_true(all(report$assays$present))
  expect_setequal(report$normalization_types$normalization_type, c("GR", "RV"))
  expect_output(print(report), "no differences")
})


test_that("the units table has one row per input and drug", {
  one_nM <- .mc_units(se_declared, "nM", "read", mc_drugs[[1L]])
  report <- merge_compatibility(list(a = se_declared, b = one_nM, legacy = se_mc))
  expect_identical(names(report$units), c("data_source", "drug", "unit", "unit_source"))
  expect_identical(NROW(report$units), 3L * length(mc_drugs))
  expect_setequal(report$units$data_source, c("a", "b", "legacy"))

  units <- report$units
  row <- function(src, which_drug) units[units$data_source == src & units$drug == which_drug, ]
  expect_identical(row("a", mc_drugs[[1L]])$unit, "uM")
  expect_identical(row("a", mc_drugs[[1L]])$unit_source, "declared")
  expect_identical(row("b", mc_drugs[[1L]])$unit, "nM")
  expect_identical(row("b", mc_drugs[[1L]])$unit_source, "read")
  # an object without a record, and a drug the record does not list, read as uM, assumed
  expect_true(all(report$units[report$units$data_source == "legacy", ]$unit == "uM"))
  expect_true(all(report$units[report$units$data_source == "legacy", ]$unit_source == "assumed"))
  partial <- .mc_units(se_mc, "nM", "declared", mc_drugs[[1L]])
  rows <- merge_compatibility(list(a = partial))$units
  expect_identical(rows[rows$drug == mc_drugs[[2L]], ]$unit_source, "assumed")
  expect_identical(rows[rows$drug == mc_drugs[[1L]], ]$unit, "nM")

  # nothing is read through the getter: a report does not spend its once-per-session warning
  .reset_units_warning()
  expect_no_warning(merge_compatibility(list(a = se_mc, b = se_declared)))
  expect_warning(get_drug_units(se_mc), class = "gDR_units_legacy_assumed")

  # the table is printed per input
  expect_output(print(report), "units per input")
  expect_output(print(report), "legacy: uM (assumed) x 10", fixed = TRUE)
})


test_that("each rule of the unit comparison gives its severity", {
  drug <- mc_drugs[[1L]]
  # (unit, source, converted_from) of the drug in the first and the second input; every other
  # drug is declared uM in both
  rule <- function(a, b) {
    one <- function(spec) {
      .mc_units(se_declared, spec[[1L]], spec[[2L]], drug,
                converted_from = if (length(spec) > 2L) spec[[3L]])
    }
    .unit_issues_of(a = one(a), b = one(b))
  }
  cases <- list(
    # equal units, however they became known: nothing to report
    list(c("uM", "declared"), c("uM", "declared"), character(0)),
    list(c("uM", "declared"), c("uM", "read"), character(0)),
    list(c("uM", "read"), c("uM", "converted", "nM"), character(0)),
    list(c("nM", "declared"), c("nM", "declared"), character(0)),
    list(c("nM", "read"), c("nM", "converted", "pM"), character(0)),
    list(c("ug/mL", "declared"), c("ug/mL", "read"), character(0)),
    # different units, declared, read or converted on both sides
    list(c("uM", "declared"), c("nM", "declared"), "contradiction"),
    list(c("nM", "declared"), c("uM", "declared"), "contradiction"),
    list(c("uM", "read"), c("nM", "converted", "pM"), "contradiction"),
    list(c("nM", "read"), c("mM", "declared"), "contradiction"),
    list(c("M", "declared"), c("mM", "declared"), "contradiction"),
    # assumed uM against a declared unit that is not uM
    list(c("uM", "assumed"), c("nM", "declared"), "contradiction"),
    list(c("nM", "declared"), c("uM", "assumed"), "contradiction"),
    list(c("uM", "assumed"), c("nM", "read"), "contradiction"),
    # assumed uM against uM that is declared, read or converted, or against assumed uM
    list(c("uM", "assumed"), c("uM", "declared"), "difference"),
    list(c("uM", "declared"), c("uM", "assumed"), "difference"),
    list(c("uM", "assumed"), c("uM", "read"), "difference"),
    list(c("uM", "assumed"), c("uM", "converted", "nM"), "difference"),
    list(c("uM", "assumed"), c("uM", "assumed"), "difference"),
    # mass concentrations agree only when they are equal
    list(c("ug/mL", "declared"), c("ng/mL", "declared"), "contradiction"),
    list(c("ug/mL", "declared"), c("uM", "declared"), "contradiction"),
    list(c("uM", "assumed"), c("ug/mL", "declared"), "contradiction")
  )
  for (case in cases) {
    label <- sprintf("%s vs %s", paste(case[[1L]], collapse = "/"), paste(case[[2L]], collapse = "/"))
    issues <- rule(case[[1L]], case[[2L]])
    expect_identical(issues$severity, case[[3L]], info = label)
    if (length(case[[3L]])) {
      # the line names the drug and the unit of each input
      expect_match(issues$detail, drug, fixed = TRUE, info = label)
      expect_match(issues$detail, sprintf("a = %s (%s)", case[[1L]][[1L]], case[[1L]][[2L]]),
                   fixed = TRUE, info = label)
      expect_match(issues$detail, sprintf("b = %s (%s)", case[[2L]][[1L]], case[[2L]][[2L]]),
                   fixed = TRUE, info = label)
    }
  }
})


test_that("a contradiction names the drug and both units, and the remedy is a re-import", {
  nM <- .mc_units(se_declared, "nM", "declared", mc_drugs[[1L]])
  issues <- .unit_issues_of(a = se_declared, b = nM)
  expect_identical(issues$severity, "contradiction")
  expect_match(issues$detail, sprintf("drug '%s'", mc_drugs[[1L]]), fixed = TRUE)
  expect_match(issues$detail, "a = uM (declared)", fixed = TRUE)
  expect_match(issues$detail, "b = nM (declared)", fixed = TRUE)
  expect_match(issues$detail, "re-import")
  expect_match(issues$detail, "convert_units = 'uM'", fixed = TRUE)
  expect_match(issues$detail, "not rescaled")

  # a mass concentration is never converted: convert_units is not the remedy
  mass <- .mc_units(se_declared, "ug/mL", "declared", mc_drugs[[1L]])
  detail <- .unit_issues_of(a = mass, b = nM)$detail
  expect_match(detail, "never converted")
  expect_false(grepl("convert_units = 'uM'", detail, fixed = TRUE))

  # drugs with the same units in the same inputs share one line, with at most ten named
  all_nM <- .mc_units(se_declared, "nM", "declared")
  detail <- .unit_issues_of(a = se_declared, b = all_nM)$detail
  expect_length(detail, 1L)
  expect_match(detail, "drugs", fixed = TRUE)
  expect_true(all(vapply(mc_drugs, grepl, logical(1), x = detail, fixed = TRUE)))
  many <- sprintf("G%08d", 1:12)
  expect_match(.format_drugs(many), "and 2 more", fixed = TRUE)
})


test_that("the units of a legacy first input, without a record or identifiers, are compared", {
  legacy <- se_mc
  S4Vectors::metadata(legacy)$identifiers <- NULL
  expect_null(S4Vectors::metadata(legacy)$drug_units)
  nM <- .mc_units(se_declared, "nM", "declared", mc_drugs[[1L]])
  # an input without identifiers makes the identifier code warn, as it does without units;
  # the units add no warning of their own
  warned <- character(0)
  withCallingHandlers(
    merge_compatibility(list(legacy = legacy, b = se_declared)),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("identifier 'drug' not found", warned)))
  .unit_issues_of <- function(...) {
    issues <- suppressWarnings(merge_compatibility(list(...)))$issues
    issues[issues$topic == "units", ]
  }

  # legacy first, then a declared non-uM unit: the legacy object is assumed uM
  issues <- .unit_issues_of(legacy = legacy, declared = nM)
  expect_true("contradiction" %in% issues$severity)
  expect_match(issues$detail[issues$severity == "contradiction"], "legacy = uM (assumed)", fixed = TRUE)
  expect_match(issues$detail[issues$severity == "contradiction"], "declared = nM (declared)", fixed = TRUE)
  # and the other way round
  expect_true("contradiction" %in% .unit_issues_of(declared = nM, legacy = legacy)$severity)

  # legacy against declared uM, and against another legacy object: a difference
  expect_identical(unique(.unit_issues_of(legacy = legacy, declared = se_declared)$severity), "difference")
  expect_identical(unique(.unit_issues_of(a = legacy, b = se_mc)$severity), "difference")
})


test_that("only the drugs that are in two or more inputs are compared", {
  by_drug <- function(se, drugs) {
    rd <- SummarizedExperiment::rowData(se)
    se[rd[[get_SE_identifiers(se, "drug")]] %in% drugs, ]
  }
  first <- mc_drugs[1:6]
  second <- mc_drugs[5:10]
  # nM for all the drugs of the first input; the record is kept whole when the object is cut
  a <- by_drug(.mc_units(se_mc, "nM", "declared"), first)
  expect_setequal(names(S4Vectors::metadata(a)$drug_units$units), mc_drugs)
  b <- by_drug(se_declared, second)

  issues <- .unit_issues_of(a = a, b = b)
  expect_identical(issues$severity, "contradiction")
  # the two drugs that both have are named, the drugs that are in one input only are not
  for (d in mc_drugs[5:6]) expect_match(issues$detail, d, fixed = TRUE)
  for (d in mc_drugs[c(1:4, 7:10)]) expect_false(grepl(d, issues$detail, fixed = TRUE), info = d)

  # no drug in common: nothing to compare, whatever the units
  expect_identical(NROW(.unit_issues_of(a = by_drug(.mc_units(se_mc, "nM", "declared"), mc_drugs[1:4]),
                                        b = by_drug(se_declared, mc_drugs[5:10]))), 0L)
  # an input of legacy drugs that no other input has does not conflict either
  expect_identical(NROW(.unit_issues_of(a = by_drug(se_mc, mc_drugs[1:4]),
                                        b = by_drug(.mc_units(se_mc, "nM", "declared"), mc_drugs[5:10]))), 0L)
  # one drug in common, equal units: nothing; assumed on one side: a difference
  expect_identical(NROW(.unit_issues_of(a = by_drug(se_declared, mc_drugs[1:5]),
                                        b = by_drug(se_declared, mc_drugs[5:10]))), 0L)
  expect_identical(.unit_issues_of(a = by_drug(se_mc, mc_drugs[1:5]),
                                   b = by_drug(se_declared, mc_drugs[5:10]))$severity, "difference")
})


test_that("three inputs are compared drug by drug", {
  nM <- .mc_units(se_declared, "nM", "declared", mc_drugs[[1L]])
  issues <- .unit_issues_of(a = se_declared, b = se_declared, c = nM)
  expect_identical(issues$severity, "contradiction")
  expect_match(issues$detail, "a = uM (declared), b = uM (declared), c = nM (declared)", fixed = TRUE)

  # the units differ between the second and the third input only
  issues <- .unit_issues_of(a = se_declared, b = nM, c = nM)
  expect_match(issues$detail, "a = uM (declared), b = nM (declared), c = nM (declared)", fixed = TRUE)

  # the drug is in two of the three inputs
  without <- se_declared[SummarizedExperiment::rowData(se_declared)$Gnumber != mc_drugs[[1L]], ]
  issues <- .unit_issues_of(a = without, b = se_declared, c = nM)
  expect_identical(issues$severity, "contradiction")
  expect_match(issues$detail, "b = uM (declared), c = nM (declared)", fixed = TRUE)
  expect_false(grepl("a = ", issues$detail, fixed = TRUE))

  # three inputs that agree
  expect_identical(NROW(.unit_issues_of(a = se_declared, b = se_declared, c = se_declared)), 0L)
  # one input that assumes the unit among three
  issues <- .unit_issues_of(a = se_declared, b = se_declared, c = se_mc)
  expect_identical(unique(issues$severity), "difference")
})


test_that("an input without a name is named by its position in the units too", {
  nM <- .mc_units(se_declared, "nM", "declared", mc_drugs[[1L]])
  report <- merge_compatibility(list(se_declared, nM))
  expect_setequal(report$units$data_source, c("1", "2"))
  expect_match(report$issues[report$issues$topic == "units", ]$detail, "1 = uM (declared), 2 = nM (declared)",
               fixed = TRUE)
  partly <- .unit_issues_of(a = se_declared, nM)
  expect_match(partly$detail, "a = uM (declared), 2 = nM (declared)", fixed = TRUE)
})


test_that("two inputs that share a name are still two inputs", {
  nM <- .mc_units(se_declared, "nM", "declared", mc_drugs[[1L]])
  issues <- .unit_issues_of(a = se_declared, a = nM)
  expect_identical(issues$severity, "contradiction")
  expect_match(issues$detail, "a = uM (declared), a = nM (declared)", fixed = TRUE)
  expect_identical(NROW(.unit_issues_of(a = se_declared, a = se_declared)), 0L)
})


test_that("the unit follows the drug into whichever slot it is in", {
  # b has the drugs of a in the second slot; its first slot holds other drugs
  b <- se_declared
  rd <- SummarizedExperiment::rowData(b)
  rd$Gnumber_2 <- rd$Gnumber
  rd$Gnumber <- sprintf("G%08d", seq_len(NROW(rd)))
  SummarizedExperiment::rowData(b) <- rd
  S4Vectors::metadata(b)$drug_units <- NULL
  b <- .mc_units(b, "nM", "declared", unique(rd$Gnumber_2))
  expect_setequal(.se_drug_ids(b), c(sprintf("G%08d", seq_len(NROW(rd))), unique(rd$Gnumber_2)))

  issues <- .unit_issues_of(a = se_declared, b = b)
  expect_identical(issues$severity, "contradiction")
  expect_true(all(vapply(mc_drugs, grepl, logical(1), x = issues$detail, fixed = TRUE)))
})


test_that("the batch part of a drug id does not hide a conflict", {
  # merge_assay() removes the batch from the drug ids: G00000001.1-2 and G00000001.1-3 are
  # one drug in the merged object, so their units meet
  mk <- function(suffix, unit) {
    se <- se_mc
    rd <- SummarizedExperiment::rowData(se)
    rd$Gnumber <- paste0(sprintf("G%08d", match(rd$Gnumber, mc_drugs)), suffix)
    SummarizedExperiment::rowData(se) <- rd
    .mc_units(se, unit, "declared")
  }
  expect_identical(.unit_issues_of(a = mk(".1-2", "uM"), b = mk(".1-3", "uM"))$severity, character(0))
  issues <- .unit_issues_of(a = mk(".1-2", "uM"), b = mk(".1-3", "nM"))
  expect_identical(issues$severity, "contradiction")
  expect_match(issues$detail, "drugs 'G00000001', 'G00000002'", fixed = TRUE)
  expect_setequal(merge_compatibility(list(a = mk(".1-2", "uM"), b = mk(".1-3", "nM")))$units$drug,
                  sprintf("G%08d", 1:10))
})


test_that("a unit record of a newer schema stops the comparison and names the input", {
  newer <- se_declared
  S4Vectors::metadata(newer)$drug_units$schema_version <- 2L
  expect_error(merge_compatibility(list(a = se_declared, other = newer)), "input 'other'.*update gDRutils")
  expect_error(merge_SE(list(a = se_declared, other = newer)), "update gDRutils")

  # an unknown field of the record is ignored
  extra <- se_declared
  S4Vectors::metadata(extra)$drug_units$note <- "from a later writer"
  expect_identical(NROW(.unit_issues_of(a = se_declared, b = extra)), 0L)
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
  a <- .fit_mc(se_declared, "gDR")
  same_method <- .fit_mc(se_declared, "gDR", fit_args = list(pcutoff = 0.5))
  other_method <- .fit_mc(se_declared, "gDR", fn = other_fn)
  other_label <- .fit_mc(se_declared, "mine", fn = other_fn)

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
  a <- .fit_mc(se_declared, "gDR")
  step_fn <- .as_user_mc(function(se) se)
  b <- record_fit_provenance(se_mc, "hill", "gDR", step_fn)

  report <- merge_compatibility(list(a = a, b = b))
  expect_false("contradiction" %in% report$issues$severity)
  expect_true(any(grepl("different steps", report$issues$detail)))
})


test_that("merge_SE stops on a contradiction unless allow_mismatch = TRUE", {
  other_fn <- .as_user_mc(function(dt) list(x_mean = mean(dt$x, na.rm = TRUE)))
  a <- .fit_mc(se_declared, "gDR")
  b <- .fit_mc(se_declared, "gDR", fn = other_fn)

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


test_that("merge_SE keeps every input under provenance$sources, with its metadata", {
  fitted <- .fit_mc(se_declared, "mine")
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
