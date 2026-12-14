library(testthat)
context("assay_name")

test_that("get_assay_names", {
  ### without SE
  ## all values
  agan <- get_assay_names()
  expect_true(length(agan) > 2)
  expect_identical(class(agan), "character")
  expect_named(agan)

  ## subset
  # single value
  sgan <- get_assay_names(type = names(agan[1]))
  expect_identical(agan[[1]], sgan)
  sgan <- get_assay_names(type = names(agan[1]), simplify = FALSE)
  expect_identical(agan[1], sgan)
  sgan <- get_assay_names(type = names(agan[1]), prettify = TRUE)
  expect_false(agan[1] == sgan)
  # multiple values
  sgan <- get_assay_names(type = names(agan[1:2]))
  expect_identical(agan[1:2], sgan)


  ### errors
  # bad value for given filter provided
  expect_error(get_assay_names(type = "bad_type"),
               "Assertion on 'bad_type' failed")
  expect_error(get_assay_names(group = "inv_group"),
               "Assertion on 'inv_group' failed")
  expect_error(
    get_assay_names(data_type = "inv_data_type"),
    "Assertion on 'inv_data_type' failed"
  )

})

test_that("get_combo_assay_names", {
  ### without SE
  gcan <- get_combo_assay_names()
  expect_true(length(gcan) > 2)
  expect_identical(class(gcan), "character")
  expect_named(gcan)
  pgcan <- get_combo_assay_names(prettify = TRUE)
  expect_true(any(pgcan != gcan))
  expect_identical(length(gcan), length(pgcan))
  expect_identical(names(gcan), names(pgcan))

  ## subset
  # single value
  sgcan <- get_combo_assay_names(type = names(gcan[1]))
  expect_named(sgcan)
  expect_true(length(sgcan) == 1)

  ### errors
  # bad value for given filter provided
  expect_error(get_combo_assay_names(type = "bad_type"),
               "Assertion on 'bad_type' failed")
})

test_that("get_combo_assay_names", {
  ### without SE
  gcan <- get_combo_assay_names()
  expect_true(length(gcan) > 2)
  expect_identical(class(gcan), "character")
  expect_named(gcan)
  pgcan <- get_combo_assay_names(prettify = TRUE)
  expect_true(any(pgcan != gcan))
  expect_identical(length(gcan), length(pgcan))
  expect_identical(names(gcan), names(pgcan))

  ## subset
  # single value
  sgcan <- get_combo_assay_names(type = names(gcan[1]))
  expect_named(sgcan)
  expect_true(length(sgcan) == 1)

  ### errors
  # bad value for given filter provided
  expect_error(get_combo_assay_names(type = "bad_type"),
               "Assertion on 'bad_type' failed")
})

test_that("get_combo_base_assay_names", {
  ### without SE
  gcan <- get_combo_base_assay_names()
  expect_true(length(gcan) == 1)
  expect_identical(class(gcan), "character")
  expect_named(gcan)
  pgcan <- get_combo_base_assay_names(prettify = TRUE)
  expect_true(any(pgcan != gcan))
  expect_identical(length(gcan), length(pgcan))
  expect_identical(names(gcan), names(pgcan))

  ## subset
  # single value
  sgcan <- get_combo_base_assay_names(type = names(gcan[1]))
  expect_named(sgcan)
  expect_true(length(sgcan) == 1)

  ### errors
  # bad value for given filter provided
  expect_error(get_combo_base_assay_names(type = "bad_type"),
               "Assertion on 'bad_type' failed")
})

test_that("get_combo_score_assay_names", {
  ### without SE
  gcan <- get_combo_score_assay_names()
  expect_true(length(gcan) == 1)
  expect_identical(class(gcan), "character")
  expect_named(gcan)
  pgcan <- get_combo_score_assay_names(prettify = TRUE)
  expect_true(any(pgcan != gcan))
  expect_identical(length(gcan), length(pgcan))
  expect_identical(names(gcan), names(pgcan))

  ## subset
  # single value
  sgcan <- get_combo_score_assay_names(type = names(gcan[1]))
  expect_named(sgcan)
  expect_true(length(sgcan) == 1)

  ### errors
  # bad value for given filter provided
  expect_error(get_combo_score_assay_names(type = "bad_type"),
               "Assertion on 'bad_type' failed")
})

test_that("the assay names are the assays that the registry declares for the built-in types", {
  # pinned, so that a change of a name or of a pretty name is noticed
  expect_identical(
    get_assay_names(),
    c(raw = "RawTreated", control = "Controls", normalized = "Normalized", averaged = "Averaged",
      metrics = "Metrics", excess = "excess", scores = "scores", isobolograms = "isobolograms")
  )
  expect_identical(
    get_assay_names(prettify = TRUE),
    c(raw = "Raw Treated", control = "Controls", normalized = "Normalized", averaged = "Averaged",
      metrics = "Metrics", excess = "Excess", scores = "Scores", isobolograms = "isobolograms")
  )
  expect_identical(get_combo_assay_names(), c(excess = "excess", scores = "scores", isobolograms = "isobolograms"))
  expect_identical(get_assay_names(data_type = "single-agent"), get_assay_names()[1:5])

  # every assay of the table is declared by the record of its data type
  tbl <- gDRutils:::.assay_info_tbl()
  declared <- list("single-agent" = unlist(get_experiment_type("single-agent")$assays, use.names = FALSE),
                   combo = unlist(get_experiment_type("combination")$assays, use.names = FALSE))
  for (i in seq_len(NROW(tbl))) {
    expect_true(tbl$name[[i]] %in% declared[[tbl$data_type[[i]]]], info = tbl$name[[i]])
  }
  # the names the pipeline writes are assays of the golden objects
  se_sa <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  se_combo <- get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]
  expect_true(all(get_assay_names(data_type = "single-agent") %in% SummarizedExperiment::assayNames(se_sa)))
  expect_true(all(get_combo_assay_names() %in% SummarizedExperiment::assayNames(se_combo)))
})

test_that("the raw assay can be converted by its name", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  nm <- get_assay_names()[["raw"]]
  expect_true(nm %in% SummarizedExperiment::assayNames(se))
  expect_s3_class(convert_se_assay_to_custom_dt(se, nm), "data.table")
})

test_that("registering an experiment type leaves the assay names alone", {
  before <- get_assay_names()
  register_fit_profile("biochemical", slicing_cols = "normalization_type", input_assay = "Averaged")
  on.exit(rm(list = "biochemical", envir = gDRutils:::.fit_profile_env), add = TRUE)
  with_experiment_types({
    register_experiment_type(name = "biochemical", key = "bio", nested_roles = "concentration",
                             assays = list(normalized = "Normalized", averaged = "Averaged", other = "Counts"),
                             fit_profiles = "biochemical")
    expect_identical(get_assay_names(), before)
  })
})
