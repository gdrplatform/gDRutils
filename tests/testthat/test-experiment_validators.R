test_that("validate_dimnames works as expected", {
  err_msg1 <-
    "Assertion on 'identical(dn1[idx], dn2[idx])' failed: Must be TRUE."
  expect_error(validate_dimnames(data.frame(a = 2, b = 3), data.frame(a = 3, c = 4)), err_msg1, fixed = TRUE)
  expect_error(validate_dimnames(data.frame(a = 2, b = 3), data.frame(a = 3, b = 4, c = 4)), err_msg1, fixed = TRUE)
  expect_error(validate_dimnames(data.frame(), data.frame(a = 3, b = 4, c = 4)), err_msg1, fixed = TRUE)

  expect_null(validate_dimnames(data.frame(a = 2, b = 3), data.frame(a = 3, b = 4)))
  expect_null(validate_dimnames(data.frame(), data.frame()))
})

test_that("validate_se_assay_name works as expected", {
  se <- SummarizedExperiment::SummarizedExperiment(assays = list("orange" = matrix(1, 1, 1)))
  expect_error(validate_se_assay_name(se, "apple"))
  expect_true(is.null(validate_se_assay_name(se, "orange")))
})

test_that("validate_SE works as expected", {
  se1 <- SummarizedExperiment::SummarizedExperiment(assays = list("orange" = matrix(1, 1, 1)))
  expect_error(validate_SE(se1))
  x <- IRanges::NumericList(split(runif(1000), factor(sample(50, 1000, replace = TRUE), 1:50)))
  se2 <- SummarizedExperiment::SummarizedExperiment(assays =
                                                      list("RawTreated" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Controls" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Normalized" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "RefGRvalue" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "RefRelativeViability" =
                                                             BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "DivisionTime" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Averaged" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Metrics" = BumpyMatrix::BumpyMatrix(x, c(10, 5))))

  expect_error(validate_SE(se2))
  S4Vectors::metadata(se2) <- vector(mode = "list", length = 7)
  names(S4Vectors::metadata(se2)) <- c("experiment_metadata",
                                       "df_",
                                       "Keys", "df_raw_data",
                                       "fit_parameters",
                                       "drug_combinations",
                                       ".internals")
  expect_error(validate_SE(se2))

})


test_that("validate_SE works as expected on real data", {
  maeReal <- get_synthetic_data("finalMAE_small")

  validate_SE(maeReal[[1]])
  # Add empty drug_moa in one record of rowData
  rowdata <- SummarizedExperiment::rowData(maeReal[[1]])
  rowdata[2, "drug_moa"] <- ""
  SummarizedExperiment::rowData(maeReal[[1]]) <- rowdata
  expect_error(validate_SE(maeReal[[1]]),
               regexp = "Assertion on \'any(stats::na.omit(unlist(rowdata)) == \"\")\' failed: Must be FALSE.",
               fixed = TRUE)
})

test_that("validate_mae works as expected", {
  m <- 20
  n <- 10
  rnames <- LETTERS[1:m]
  cnames <- letters[1:n]

  ref_gr_value <- matrix(runif(m * n), nrow = m, ncol = n, dimnames = list(rnames, cnames))
  se1 <- SummarizedExperiment::SummarizedExperiment(assays = list(RefGRvalue = ref_gr_value[1:10, ]),
                                                    rowData = S4Vectors::DataFrame(rnames)[1:10, , drop = FALSE],
                                                    colData = S4Vectors::DataFrame(cnames))

  se2 <- SummarizedExperiment::SummarizedExperiment(assays = list(RefGRvalue = ref_gr_value[11:20, ]),
                                                    rowData = S4Vectors::DataFrame(rnames)[11:20, , drop = FALSE],
                                                    colData = S4Vectors::DataFrame(cnames))

  mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(one = se1,
                                                                       two = se2))

  expect_error(validate_MAE(mae))
  x <- IRanges::NumericList(split(runif(1000), factor(sample(50, 1000, replace = TRUE), 1:50)))
  se3 <- SummarizedExperiment::SummarizedExperiment(assays =
                                                      list("RawTreated" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Controls" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Normalized" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "RefGRvalue" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "RefRelativeViability" =
                                                             BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "DivisionTime" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Averaged" = BumpyMatrix::BumpyMatrix(x, c(10, 5)),
                                                           "Metrics" = BumpyMatrix::BumpyMatrix(x, c(10, 5))))

  colData(se3) <- methods::new(
    "DFrame",
    rownames = c("A", "B", "C", "D", "E"),
    nrows = 5L,
    listData = list(Treatment = c("ChIP", "Input", "ChIP", "Input", "ChIP")),
    elementType = "ANY",
    elementMetadata = NULL,
    metadata = list()
  )

  mae2 <- MultiAssayExperiment::MultiAssayExperiment(experiments = list("single-agent" = se3))

  maeReal <- get_synthetic_data("finalMAE_small")
  validate_MAE(maeReal)
  maeReal2 <- MultiAssayExperiment::MultiAssayExperiment(experiments = list("single-agent" = maeReal[[1]],
                                                                            "combination" = maeReal[[1]]))
  validate_MAE(maeReal2)
})

# fixtures/time_course_mae.rds: two Palbociclib rows of the public MCF10A time-course example
# (HMS LINCS, Niepel et al. 2019) as the gDR pipeline builds it - assays RawTreated, Controls
# and LogFoldChange, no Normalized or Averaged - with the provenance dropped to keep it small.
test_that("validate_MAE and validate_SE accept a time-course experiment", {
  tc_mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  tc_name <- get_supported_experiments("time-course")
  tc_se <- tc_mae[[tc_name]]

  expect_null(validate_MAE(tc_mae))
  expect_null(validate_SE(tc_se, data_type = tc_name))

  # without the type the end-point assays are still required
  expect_error(validate_SE(tc_se), "Normalized")

  # a time-course SE must keep its own assays
  no_lfc <- tc_se
  SummarizedExperiment::assay(no_lfc, "LogFoldChange") <- NULL
  expect_error(validate_SE(no_lfc, data_type = tc_name), "LogFoldChange")

  # the deprecated flag adds the single-agent rules, which a time-course SE does not meet
  expect_error(suppressWarnings(validate_SE(tc_se, data_type = tc_name, expect_single_agent = TRUE)),
               "Normalized")
})


####
# The rules come from the record of the experiment type
####

# A toy type that holds what the single-agent golden object holds. Every toy type uses the fit
# profile "biochemical" (a built-in fit profile must never be touched); the fit-profile registry has
# no scoped form, so the profile is removed on exit.
register_toy_type <- function(name = "biochemical", key = "bio", ...) {
  register_fit_profile("biochemical", slicing_cols = "normalization_type", slicing_values = c("GR", "RV"),
                       input_assay = "Averaged")
  args <- list(name = name, key = key, nested_roles = "concentration",
               assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
               fit_profiles = "biochemical")
  args[names(list(...))] <- list(...)
  do.call(register_experiment_type, args)
}

with_toy_types <- function(code) {
  on.exit({
    if (exists("biochemical", envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
      rm(list = "biochemical", envir = gDRutils:::.fit_profile_env)
    }
  }, add = TRUE)
  with_experiment_types(code)
}

one_experiment_mae <- function(name, se) {
  MultiAssayExperiment::MultiAssayExperiment(
    experiments = MultiAssayExperiment::ExperimentList(stats::setNames(list(se), name))
  )
}

with_assay_removed <- function(se, assay_name) {
  SummarizedExperiment::assay(se, assay_name) <- NULL
  se
}

test_that("a missing assay is named, with the type that requires it", {
  se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]

  expect_error(validate_SE(with_assay_removed(se_sa, "Metrics"), data_type = "single-agent"),
               "lacks the assay(s) 'Metrics' that the experiment type 'single-agent' requires", fixed = TRUE)
  expect_error(validate_SE(with_assay_removed(se_combo, "Averaged"), data_type = "combination"),
               "lacks the assay(s) 'Averaged' that the experiment type 'combination' requires", fixed = TRUE)
  # all that is missing, and what the SE has
  bare <- se_sa
  SummarizedExperiment::assays(bare) <- SummarizedExperiment::assays(bare)["RawTreated"]
  expect_error(validate_SE(bare, data_type = "single-agent"),
               "'Normalized', 'Averaged', 'Metrics'.*Its assays: 'RawTreated'")
  # without a type, the end-point assays are asked for
  expect_error(validate_SE(with_assay_removed(se_sa, "Normalized")),
               "lacks the assay(s) 'Normalized' that an SE without a data_type requires", fixed = TRUE)
  # a missing piece of metadata is named too
  no_keys <- se_sa
  S4Vectors::metadata(no_keys)[["Keys"]] <- NULL
  expect_error(validate_SE(no_keys, data_type = "single-agent"),
               "lacks the metadata 'Keys' that the experiment type 'single-agent' requires", fixed = TRUE)
  # a Metrics table that is not a fit table is named too
  not_fit <- se_sa
  SummarizedExperiment::assay(not_fit, "Metrics") <- SummarizedExperiment::assay(not_fit, "RawTreated")
  expect_error(validate_SE(not_fit, data_type = "single-agent"),
               "The assay 'Metrics' lacks the column(s) 'normalization_type', 'fit_source' that", fixed = TRUE)
  expect_no_error(validate_SE(not_fit, data_type = "combination"))
})

test_that("the golden objects validate against the record of each of their experiments", {
  for (nm in c("finalMAE_small", "finalMAE_combo_matrix_small")) {
    mae <- get_synthetic_data(nm)
    expect_null(validate_MAE(mae))
    for (e in names(mae)) {
      expect_null(validate_SE(mae[[e]], data_type = e))
    }
  }
  # the single-agent rules belong to the single-agent record: a type the record allows a partner drug in
  # does not get them, and the single-agent one refuses a combination SE
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]
  expect_null(validate_SE(se_combo, data_type = "combination"))
  expect_null(validate_SE(se_combo, data_type = "co-dilution"))
  expect_error(validate_SE(se_combo, data_type = "single-agent"))
})

test_that("validate_SE and validate_MAE accept a registered type with the assays it declares", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  expect_error(validate_MAE(one_experiment_mae("biochemical", se)), "biochemical")
  with_toy_types({
    register_toy_type()
    expect_null(validate_MAE(one_experiment_mae("biochemical", se)))
    expect_null(validate_SE(se, data_type = "biochemical"))
    expect_error(validate_SE(with_assay_removed(se, "Metrics"), data_type = "biochemical"),
                 "lacks the assay(s) 'Metrics' that the experiment type 'biochemical' requires", fixed = TRUE)
  })
  # and nothing is left behind: the name is refused again
  expect_error(validate_MAE(one_experiment_mae("biochemical", se)), "biochemical")
  expect_error(validate_SE(se, data_type = "biochemical"), "biochemical")
})

test_that("a registered type is validated against the assays and the metadata it requires, no others", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  with_toy_types({
    # fewer than the end-point assays: only what is required is asked for
    register_toy_type(required_assays = "Normalized")
    only_normalized <- se
    SummarizedExperiment::assays(only_normalized) <- SummarizedExperiment::assays(only_normalized)["Normalized"]
    expect_null(validate_SE(only_normalized, data_type = "biochemical"))
    expect_error(validate_SE(only_normalized), "Averaged")

    # an assay of its own, declared and required
    register_toy_type(assays = list(normalized = "Normalized", averaged = "Averaged", other = "Counts"),
                      required_assays = c("Normalized", "Averaged", "Counts"))
    expect_error(validate_SE(se, data_type = "biochemical"),
                 "lacks the assay(s) 'Counts' that the experiment type 'biochemical' requires", fixed = TRUE)
    with_counts <- se
    SummarizedExperiment::assay(with_counts, "Counts") <- SummarizedExperiment::assay(with_counts, "Normalized")
    expect_null(validate_SE(with_counts, data_type = "biochemical"))
    expect_null(validate_MAE(one_experiment_mae("biochemical", with_counts)))

    # metadata of its own
    register_toy_type(required_metadata = c("experiment_metadata", "Keys", "plate_design"))
    expect_error(validate_SE(se, data_type = "biochemical"),
                 "lacks the metadata 'plate_design' that the experiment type 'biochemical' requires", fixed = TRUE)
    S4Vectors::metadata(se)[["plate_design"]] <- list()
    expect_null(validate_SE(se, data_type = "biochemical"))
  })
})

test_that("a registered type has the partner-drug check of its record", {
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]
  with_toy_types({
    register_toy_type()
    # the default of a registered type is that rows carry no partner drug
    expect_error(validate_SE(se_combo, data_type = "biochemical"))
    register_toy_type(partner_drug_allowed = TRUE)
    expect_null(validate_SE(se_combo, data_type = "biochemical"))
  })
})

test_that("the record that the SE carries governs a registered type", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  with_toy_types({
    register_toy_type(required_assays = c("Normalized", "Averaged", "Metrics"))
    entry <- gDRutils:::.experiment_type_entry("biochemical")
    register_toy_type(required_assays = "Normalized")
    only_normalized <- se
    SummarizedExperiment::assays(only_normalized) <- SummarizedExperiment::assays(only_normalized)["Normalized"]
    expect_null(validate_SE(only_normalized, data_type = "biochemical"))
    S4Vectors::metadata(only_normalized)[["experiment_type"]] <- entry
    expect_error(validate_SE(only_normalized, data_type = "biochemical"),
                 "'Averaged', 'Metrics'", fixed = TRUE)
  })
})

test_that("expect_single_agent = TRUE is deprecated and means the single-agent record", {
  se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]

  expect_warning(validate_SE(se_sa, expect_single_agent = TRUE), "'expect_single_agent'.*deprecated")
  # the same verdict as the record, with and without a data_type
  expect_null(suppressWarnings(validate_SE(se_sa, expect_single_agent = TRUE)))
  expect_error(suppressWarnings(validate_SE(with_assay_removed(se_sa, "Metrics"), expect_single_agent = TRUE)),
               "'Metrics'")
  expect_error(suppressWarnings(validate_SE(se_combo, expect_single_agent = TRUE)))
  expect_null(suppressWarnings(validate_SE(se_sa, expect_single_agent = TRUE, data_type = "single-agent")))
  # on top of the type given, as it always did
  expect_error(suppressWarnings(validate_SE(se_combo, expect_single_agent = TRUE, data_type = "combination")))
  expect_null(suppressWarnings(validate_SE(se_combo, expect_single_agent = FALSE, data_type = "combination")))

  # nothing in the package passes it, and the other calls are silent
  expect_no_warning(validate_SE(se_sa))
  expect_no_warning(validate_SE(se_sa, data_type = "single-agent"))
  expect_no_warning(validate_MAE(get_synthetic_data("finalMAE_small")))
})

# Only TRUE asks for something, so only TRUE warns. FALSE is the default; a caller that computes the
# flag from the experiment name passes it for every type that is not single-agent.
test_that("expect_single_agent warns when it is TRUE and not when it is FALSE", {
  se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]

  expect_no_warning(validate_SE(se_sa, expect_single_agent = FALSE))
  expect_no_warning(validate_SE(se_combo, expect_single_agent = FALSE, data_type = "combination"))
  expect_no_warning(validate_SE(se_sa, expect_single_agent = FALSE, data_type = "single-agent"))
  expect_warning(validate_SE(se_sa, expect_single_agent = TRUE, data_type = "single-agent"), "deprecated")

  # the flag computed from the experiment name: one warning, for the single-agent experiment only
  experiments <- list("single-agent" = se_sa, "combination" = se_combo)
  for (nm in names(experiments)) {
    is_sa <- identical(nm, "single-agent")
    if (is_sa) {
      expect_warning(validate_SE(experiments[[nm]], expect_single_agent = is_sa), "deprecated")
    } else {
      expect_no_warning(validate_SE(experiments[[nm]], expect_single_agent = is_sa))
    }
  }

  # FALSE adds nothing and takes nothing away: data_type = "single-agent" applies the single-agent
  # record with the flag absent or FALSE, and the verdict is the same as with TRUE
  se_no_metrics <- with_assay_removed(se_sa, "Metrics")
  expect_error(validate_SE(se_no_metrics, data_type = "single-agent"), "'Metrics'")
  expect_no_warning(expect_error(
    validate_SE(se_no_metrics, expect_single_agent = FALSE, data_type = "single-agent"), "'Metrics'"
  ))
  expect_error(suppressWarnings(validate_SE(se_no_metrics, expect_single_agent = TRUE, data_type = "single-agent")),
               "'Metrics'")
  # the end-point rules without a data_type are unchanged: Metrics is not asked for
  expect_null(validate_SE(se_no_metrics))
  expect_no_warning(validate_SE(se_no_metrics, expect_single_agent = FALSE))
})

test_that("an SE of one type is not valid as another", {
  se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  # the single-agent SE has no LogFoldChange: it is not a time-course SE
  expect_error(validate_MAE(one_experiment_mae("time-course", se_sa)), "LogFoldChange")
  expect_error(validate_SE(se_sa, data_type = "time-course"), "'LogFoldChange'")
  # the legacy type keeps old objects valid with the end-point assays
  expect_null(validate_MAE(one_experiment_mae("co-dilution", se_sa)))
})


# The verdict of validate_MAE() (does it stop?) and the verdict of the MAE-level schema.
# Scope: validate_MAE() judges the MAE (names of the experiments, assays of each SE), which is what
# the "mae" entry of validate_mae_with_schema() judges. The "experiment:<type>" entries of that
# function judge more: the SE schema (se.json) also requires the metadata title, description and
# sources, which the golden SEs do not carry and validate_MAE() never required: the test of the
# whole verdict below completes them with that metadata first.
mae_verdict_by_validator <- function(mae) {
  tryCatch({
    validate_MAE(mae)
    TRUE
  }, error = function(e) FALSE)
}
mae_verdict_by_schema <- function(mae) {
  isTRUE(validate_mae_with_schema(mae)[["mae"]])
}

test_that("validate_MAE() and the MAE-level schema give the same verdict on the golden objects", {
  for (nm in c("finalMAE_small", "finalMAE_combo_matrix_small")) {
    mae <- get_synthetic_data(nm)
    expect_true(mae_verdict_by_validator(mae), info = nm)
    expect_true(mae_verdict_by_schema(mae), info = nm)
  }
  # the same for every built-in name: the schema file and the registry list the same names. The
  # content of the single-agent SE is judged by validate_MAE() against the record of the name (a
  # time-course SE holds other assays), so the question here is whether the NAME is accepted.
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  name_refused_by_validator <- function(mae) {
    msg <- tryCatch({
      validate_MAE(mae)
      ""
    }, error = function(e) conditionMessage(e))
    grepl("subset", msg, fixed = TRUE)
  }
  for (nm in get_supported_experiments()) {
    mae <- one_experiment_mae(nm, se)
    expect_false(name_refused_by_validator(mae), info = nm)
    expect_true(mae_verdict_by_schema(mae), info = nm)
  }
  # and on a name nobody knows
  mae <- one_experiment_mae("bogus", se)
  expect_true(name_refused_by_validator(mae))
  expect_false(mae_verdict_by_validator(mae))
  expect_false(mae_verdict_by_schema(mae))
})

# The golden SEs predate the metadata that se.json requires. Completed with it, the whole verdict of
# validate_mae_with_schema() (the MAE and every experiment) is the one of validate_MAE().
with_schema_metadata <- function(mae) {
  ses <- lapply(MultiAssayExperiment::experiments(mae), function(se) {
    set_SE_experiment_metadata(se, list(
      title = "golden", description = "golden", experimentalist = "golden",
      sources = list(list(name = "golden", id = "IDS-12345"))
    ))
  })
  MultiAssayExperiment::MultiAssayExperiment(experiments = MultiAssayExperiment::ExperimentList(ses))
}

test_that("validate_MAE() and the whole schema give the same verdict on the golden objects", {
  for (nm in c("finalMAE_small", "finalMAE_combo_matrix_small")) {
    mae <- with_schema_metadata(get_synthetic_data(nm))
    expect_true(mae_verdict_by_validator(mae), info = nm)
    # every entry is TRUE: the MAE and every experiment, not only the "mae" entry
    expect_true(all(vapply(validate_mae_with_schema(mae), isTRUE, logical(1))), info = nm)
    # without the metadata the experiment entries refuse it: the schema asks more than validate_MAE()
    res <- validate_mae_with_schema(get_synthetic_data(nm))
    expect_true(res[["mae"]], info = nm)
    expect_false(all(vapply(res[grepl("^experiment:", names(res))], isTRUE, logical(1))), info = nm)
  }
})

# What the callers read from the result: res$mae and the entry of each experiment, on a valid object
# as well as on an invalid one. A bare TRUE for a valid object would fail both accessors.
test_that("validate_mae_with_schema() returns the list of verdicts whatever the verdict is", {
  verdicts <- function(res) vapply(res, isTRUE, logical(1))
  for (nm in c("finalMAE_small", "finalMAE_combo_matrix_small")) {
    golden <- get_synthetic_data(nm)
    entries <- c("mae", paste0("experiment:", names(golden)))

    # valid: the MAE level and every experiment
    res <- validate_mae_with_schema(with_schema_metadata(golden))
    expect_type(res, "list")
    expect_identical(names(res), entries)
    expect_true(isTRUE(res$mae), info = nm)
    for (entry in entries[-1]) {
      expect_true(isTRUE(res[[entry]]), info = paste(nm, entry))
    }
    expect_true(all(verdicts(res)), info = nm)

    # invalid at the SE level: the golden SEs lack the metadata that se.json requires
    res <- validate_mae_with_schema(golden)
    expect_type(res, "list")
    expect_identical(names(res), entries)
    expect_true(isTRUE(res$mae), info = nm)
    expect_false(any(verdicts(res)[-1]), info = nm)
  }

  valid <- with_schema_metadata(get_synthetic_data("finalMAE_small"))

  # invalid at the MAE level only: a name that is not an experiment type
  res <- validate_mae_with_schema(one_experiment_mae("bogus", valid[["single-agent"]]))
  expect_identical(names(res), c("mae", "experiment:bogus"))
  expect_false(isTRUE(res$mae))
  expect_true(isTRUE(res[["experiment:bogus"]]))

  # invalid in one experiment of two: only that entry is FALSE
  combo <- with_schema_metadata(get_synthetic_data("finalMAE_combo_matrix_small"))
  md <- S4Vectors::metadata(combo[["single-agent"]])
  md$experiment_metadata <- NULL
  S4Vectors::metadata(combo[["single-agent"]]) <- md
  res <- validate_mae_with_schema(combo)
  expect_identical(
    verdicts(res),
    c(mae = TRUE, `experiment:combination` = TRUE, `experiment:single-agent` = FALSE)
  )

  # not a MAE, or a schema that cannot be read: an error, not a verdict
  expect_error(validate_mae_with_schema(list()), "MultiAssayExperiment")
  expect_error(validate_mae_with_schema(valid, schema = c(se = "no_such_se.json", mae = "mae.json")))
})

test_that("validate_MAE() and the MAE-level schema give the same verdict on a registered type", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  mae <- one_experiment_mae("biochemical", se)
  expect_false(mae_verdict_by_validator(mae))
  expect_false(mae_verdict_by_schema(mae))
  with_toy_types({
    register_toy_type()
    expect_true(mae_verdict_by_validator(mae))
    expect_true(mae_verdict_by_schema(mae))
    # an unregistered name is still refused by both
    other <- one_experiment_mae("other_toy", se)
    expect_false(mae_verdict_by_validator(other))
    expect_false(mae_verdict_by_schema(other))
  })
  expect_false(mae_verdict_by_validator(mae))
  expect_false(mae_verdict_by_schema(mae))
})
