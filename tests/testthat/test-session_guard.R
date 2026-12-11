# What the public functions do to the session identifiers.
#
# gDR keeps the names of its key columns in one list per R session. A function that
# changes that list and does not put it back changes what every later call in the session
# reads. These tests pin down which functions leave the session alone, on success and on
# error, and which still do not (see "known leaks" at the end).

test_that("expect_session_unchanged accepts a call that leaves the session alone and reports a leak", {
  expect_success(expect_session_unchanged(get_env_identifiers("drug")))
  expect_failure(
    expect_session_unchanged(set_env_identifier("drug", "Other")),
    "changed: drug: DrugID -> Other"
  )
  expect_failure(expect_session_unchanged(reset_env_identifiers()), "drug_name: DrugLabel -> DrugName")

  # the session is put back whatever the call did
  reset_env_identifiers()
  expect_failure(expect_session_unchanged(set_env_identifier("drug", "Other")))
  expect_identical(get_env_identifiers("drug"), "Gnumber")
})


test_that("reading an SE with its own identifiers leaves the session alone, on success and on error", {
  se <- .guard_se()
  custom <- .guard_se_custom(se)
  mae <- get_synthetic_data("finalMAE_small")

  expect_session_unchanged(convert_se_assay_to_dt(custom, "Averaged"))
  expect_session_unchanged(convert_se_assay_to_dt(se, "Averaged"))
  expect_session_unchanged(expect_error(convert_se_assay_to_dt(custom, "no_such_assay")))
  expect_session_unchanged(convert_mae_assay_to_dt(mae, "Averaged"))

  expect_session_unchanged(validate_SE(custom))
  bad <- custom
  ids <- get_SE_identifiers(bad)
  ids$drug <- "NoSuchColumn"
  bad <- suppressWarnings(set_SE_identifiers(bad, ids))
  expect_session_unchanged(expect_error(validate_SE(bad)))
})


test_that("merging SEs leaves the session alone, on success and on error", {
  se <- .guard_se()
  custom <- .guard_se_custom(se)

  expect_session_unchanged(merge_SE(list(a = se, b = se)))
  expect_session_unchanged(merge_SE(list(a = custom, b = se)))
  expect_session_unchanged(merge_SE(list(a = se, b = custom)))
  expect_session_unchanged(merge_compatibility(list(a = se, b = custom)))
  expect_session_unchanged(expect_error(merge_SE(list(a = se, b = "not an SE"))))
})


test_that("the scopes restore the session on error", {
  custom <- .guard_se_custom()
  expect_session_unchanged(expect_error(with_identifiers(list(drug = "Other"), stop("boom")), "boom"))
  expect_session_unchanged(expect_error(with_SE_identifiers(custom, stop("boom")), "boom"))

  f <- function(se) {
    local_SE_identifiers(se)
    stop("boom")
  }
  expect_session_unchanged(expect_error(f(custom), "boom"))
})


test_that("local_SE_identifiers makes the SE's identifiers active until the function returns", {
  custom <- .guard_se_custom()
  f <- function(se) {
    local_SE_identifiers(se)
    get_env_identifiers("drug")
  }
  reset_env_identifiers()
  expect_identical(f(custom), "DrugID")
  expect_identical(get_env_identifiers("drug"), "Gnumber")
  expect_error(local_SE_identifiers("not an SE"), "SummarizedExperiment")
})


# Known leaks. The calls below still change the session. Each test passes while they do, so
# that fixing one fails its test and points here: change `expect_failure()` to a plain
# `expect_session_unchanged()`.

test_that("known leak: standardize_se and standardize_mae reset the session to the defaults", {
  custom <- .guard_se_custom()
  mae <- get_synthetic_data("finalMAE_small")
  expect_failure(
    expect_session_unchanged(suppressWarnings(standardize_se(custom))),
    "drug: DrugID -> Gnumber"
  )
  expect_failure(
    expect_session_unchanged(suppressWarnings(standardize_mae(mae))),
    "drug: DrugID -> Gnumber"
  )
})
