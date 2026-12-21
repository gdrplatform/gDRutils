# A normalization other than RV and GR is fitted when the experiment type and its fit profile
# declare it, and a normalization the profile does not declare is reported by name.

.toy_percent_se <- function(norm_types = "TP", ec50 = 0.1, h = 1.5) {
  conc <- 10^seq(-3, 1, length.out = 9)
  rows <- data.table::CJ(row = "DRUG_A", column = "CL_1", normalization_type = norm_types,
                         Concentration = conc)
  # decreasing curve on the fraction scale, from 1 at no drug to 0
  rows[, x := 1 / (1 + (Concentration / ec50)^h)]
  data_cols <- setdiff(names(rows), c("row", "column"))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(rows[, data_cols, with = FALSE],
                                           row = rows[["row"]], col = rows[["column"]])
  SummarizedExperiment::SummarizedExperiment(assays = list(Averaged = bumpy))
}

.with_toy_percent <- function(code) {
  on.exit(
    if (exists("toy-percent", envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
      rm(list = "toy-percent", envir = gDRutils:::.fit_profile_env)
    },
    add = TRUE
  )
  with_experiment_types({
    register_fit_profile("toy-percent", slicing_cols = "normalization_type",
                         slicing_values = "TP", input_assay = "Averaged")
    register_experiment_type(
      name = "toy-percent", key = "tp",
      nested_roles = "concentration",
      assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
      fit_profiles = "toy-percent",
      normalizations = list(
        list(id = "TP", label = "Toy response (fraction)",
             description = "A normalization supplied by the user in the Normalized assay",
             direction = "lower_is_stronger", unit = "dimensionless")
      ),
      metrics = list(
        list(name = "xc50", label = "XC50", better = "lower"),
        list(name = "x_max", label = "Maximal effect", better = "lower")
      )
    )
    code
  })
}

test_that("a normalization declared by a registered type is fitted by apply_fit()", {
  .with_toy_percent({
    expect_identical(get_experiment_normalizations("toy-percent"), "TP")

    se <- apply_fit(.toy_percent_se(), fit_drug_response_metrics,
                    data_type = "toy-percent", output_assay = "Metrics",
                    fit_source = "gDR")
    metrics <- convert_se_assay_to_dt(se, "Metrics")

    expect_identical(unique(metrics$normalization_type), "TP")
    declared <- vapply(get_experiment_type("toy-percent")$metrics, `[[`, character(1), "name")
    expect_true(all(declared %in% names(metrics)))
    # a response without noise gives back the curve it was made from
    expect_equal(metrics$ec50, 0.1, tolerance = 1e-3)
    expect_equal(metrics$xc50, 0.1, tolerance = 1e-3)
  })
})

test_that("rows with a normalization the fit profile does not declare are reported by name", {
  se <- .toy_percent_se(norm_types = c("RV", "TP"))

  expect_warning(
    out <- apply_fit_to_se(se, function(dt) list(x_mean = mean(dt$x)), fit_source = "demo"),
    "normalization_type 'TP'.*'single-agent'"
  )
  # the declared normalization is still fitted
  expect_identical(unique(convert_se_assay_to_dt(out, "Metrics")$normalization_type), "RV")

  expect_error(
    apply_fit(se, function(dt) list(x_mean = mean(dt$x)), data_type = "single-agent",
              output_assay = "Metrics", on_error = "stop", fit_source = "demo"),
    "normalization_type 'TP'"
  )
  expect_error(
    apply_fits(se, list(Metrics = function(dt) list(x_mean = mean(dt$x))),
               data_type = "single-agent", on_error = "stop", fit_source = "demo"),
    "normalization_type 'TP'"
  )
})

test_that("a caller who chooses the normalizations is not warned about the others", {
  se <- .toy_percent_se(norm_types = c("RV", "TP"))
  warnings <- capture_warnings(
    apply_fit_to_se(se, function(dt) list(x_mean = mean(dt$x)),
                    normalization_types = "RV", fit_source = "demo")
  )
  expect_false(any(grepl("not fitted", warnings)))
})

test_that("the RV/GR defaults come from the fit profile and the registry, unchanged", {
  expect_identical(get_fit_profile("single-agent")$slicing_values, c("GR", "RV"))
  expect_identical(formals(apply_fit_to_se)$normalization_types, NULL)
  expect_identical(eval(formals(convert_combo_data_to_dt)$normalization_type), c("RV", "GR"))
})
