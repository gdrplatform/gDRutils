# Known gaps of custom column names. Each test passes while the gap exists: the desired
# behaviour is wrapped in `expect_failure()`. The ticket of the identifiers plan named in the test
# (ID-Tnn) makes it pass, so the test then fails and points here: drop `expect_failure()` and
# keep the expectation.

se_kg <- get_synthetic_data("finalMAE_small")[["single-agent"]]


test_that("known gap (ID-T05): a table converted from an SE carries no record of its names", {
  dt <- convert_se_assay_to_dt(se_kg, "Averaged")
  expect_failure(expect_false(is.null(attr(dt, "gdr_identifiers"))))
})


test_that("known gap (ID-T10): controls under another untreated tag merge as a treated drug", {
  combo <- get_synthetic_data("finalMAE_combo_2dose_nonoise")[["combination"]]
  with_tag <- function(se, tag, ids_tag) {
    rd <- SummarizedExperiment::rowData(se)
    rd$Gnumber_2[[1L]] <- tag
    SummarizedExperiment::rowData(se) <- rd
    ids <- get_SE_identifiers(se)
    ids$untreated_tag <- ids_tag
    suppressWarnings(set_SE_identifiers(se, ids))
  }
  default_tag <- with_tag(combo, "vehicle", c("vehicle", "untreated"))
  other_tag <- with_tag(combo, "DMSO", "DMSO")
  baseline <- suppressWarnings(merge_SE(list(a = default_tag, b = default_tag)))
  merged <- suppressWarnings(merge_SE(list(a = default_tag, b = other_tag)))
  expect_failure(expect_false("DMSO" %in% SummarizedExperiment::rowData(merged)$Gnumber_2))
  expect_failure(expect_identical(dim(merged), dim(baseline)))
})


test_that("known gap (ID-T12): experiments that name a role differently convert to NA-filled columns", {
  custom <- .rename_se_roles(se_kg, list(drug_name = "drug_label"))
  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(renamed = custom, default = se_kg))
  dt <- convert_mae_assay_to_dt(mae, "Averaged")
  expect_failure(expect_false(anyNA(dt[["DrugName"]])))
  expect_failure(expect_false("drug_label" %in% names(dt)))
})


test_that("known gap (ID-T07): set_unique_cl_names does nothing to a cell line column of another name", {
  dup <- se_kg
  cd <- SummarizedExperiment::colData(dup)
  cd$CellLineName <- cd$CellLineName[[1L]]
  SummarizedExperiment::colData(dup) <- cd
  custom <- .rename_se_roles(dup, list(cellline_name = "line_label"))
  reset_env_identifiers()
  expect_identical(anyDuplicated(SummarizedExperiment::colData(set_unique_cl_names(dup))$CellLineName), 0L)
  # in a scope of the SE's names it works
  scoped <- with_SE_identifiers(custom, set_unique_cl_names(custom))
  expect_identical(anyDuplicated(SummarizedExperiment::colData(scoped)$line_label), 0L)
  expect_failure(expect_identical(
    anyDuplicated(SummarizedExperiment::colData(set_unique_cl_names(custom))$line_label), 0L
  ))
})


test_that("known gap (ID-T09): merge_MAE names each experiment after the first input that has it", {
  combo_mae <- get_synthetic_data("finalMAE_combo_2dose_nonoise")
  roles <- list(drug_name = "drug_label", drug_name2 = "drug_label_2")
  first <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(`single-agent` = se_kg))
  second <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(
    `single-agent` = .rename_se_roles(combo_mae[["single-agent"]], roles),
    combination = .rename_se_roles(combo_mae[["combination"]], roles)
  ))
  merged <- suppressWarnings(merge_MAE(list(a = first, b = second)))
  expect_identical(get_SE_identifiers(merged[["single-agent"]], "drug_name"), "DrugName")
  expect_failure(expect_true(same_identifiers(get_SE_identifiers(merged[["single-agent"]]),
                                              get_SE_identifiers(merged[["combination"]]))))
})


test_that("known gap (ID-T09): a first input with a partial record leaves a renamed role unmatched", {
  reset_env_identifiers()
  partial <- se_kg
  ids <- get_SE_identifiers(partial)
  S4Vectors::metadata(partial)$identifiers <- ids[setdiff(names(ids), "drug_name")]
  custom <- .rename_se_roles(se_kg, list(drug_name = "drug_label"))
  baseline <- merge_SE(list(a = se_kg, b = se_kg))
  merged <- suppressWarnings(merge_SE(list(a = partial, b = custom)))
  # the rows of the second input do not match those of the first: twice as many treatments
  expect_identical(NROW(merged), 2L * NROW(baseline))
  expect_failure(expect_identical(dim(merged), dim(baseline)))
})
