.registration_dt <- function() {
  data.table::data.table(
    Concentration = 10 ^ seq(-3, 1, length.out = 8L),
    x = c(0.98, 0.95, 0.88, 0.70, 0.45, 0.25, 0.14, 0.10),
    x_std = 0.02,
    normalization_type = "RV"
  )
}

.registration_se <- function() {
  get_synthetic_data("finalMAE_small.qs2")[["single-agent"]]
}

.session_solver <- function(conc, x, model, control = list()) {
  solver_drc(conc, x, model, control)
}


test_that("the built-in fit functions and solvers cannot be redefined or removed", {
  expect_error(
    register_fit_fn("fit_drug_response_metrics", package = "gDRutils", data_type = "single-agent"),
    "built-in fit function"
  )
  expect_error(unregister_fit_fn("fit_drug_response_metrics"), "cannot be removed")
  expect_error(register_solver("drc", .session_solver), "built-in solver")
  expect_error(unregister_solver("drc"), "cannot be removed")
  expect_error(unregister_fit_fn("no_such_fit_fn"), "not a registered fit function")
  expect_error(unregister_solver("no_such_solver"), "not a registered solver")
})


test_that("an entry needs a package or a function, not both", {
  expect_error(register_fit_fn("x", data_type = "single-agent"), "give 'package'")
  expect_error(
    register_fit_fn("x", package = "gDRutils", fn = function(dt) list(a = 1), data_type = "single-agent"),
    "not both"
  )
  expect_error(register_solver("x"), "give 'package'")
})


test_that("a function of the session is registered for the session and used by name", {
  session_mean <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
  register_fit_fn("session_mean", fn = session_mean, data_type = "single-agent")
  withr::defer(if ("session_mean" %in% get_fit_fns()$name) unregister_fit_fn("session_mean"))

  row <- get_fit_fns()[get_fit_fns()$name == "session_mean", ]
  expect_true(row$session_only)
  expect_true(row$available)
  expect_true(is.na(row$package))
  expect_identical(get_fit_fn("session_mean"), session_mean)

  se <- apply_fit(.registration_se(), "session_mean", "single-agent",
                  output_assay = "session_mean", fit_source = "session")
  by_fn <- apply_fit(.registration_se(), session_mean, "single-agent",
                     output_assay = "session_mean", fit_source = "session")
  expect_identical(SummarizedExperiment::assay(se, "session_mean"),
                   SummarizedExperiment::assay(by_fn, "session_mean"))
  rec <- get_fit_provenance(se, "session_mean", "session")
  expect_identical(rec$fn$hash, get_fit_provenance(by_fn, "session_mean", "session")$fn$hash)
  expect_false(is.null(rec$fn$source))

  # while the function is registered its code is known, so the source is not evaluated
  expect_silent(refit_from_provenance(se, "session_mean", "session"))
  unregister_fit_fn("session_mean")
  expect_false("session_mean" %in% get_fit_fns()$name)
  expect_error(refit_from_provenance(se, "session_mean", "session"), "allow_source")
})


test_that("a function a package exports is registered by its package and name", {
  register_fit_fn("hill_by_fn", fn = fit_drug_response_metrics, data_type = "single-agent")
  withr::defer(unregister_fit_fn("hill_by_fn"))
  row <- get_fit_fns()[get_fit_fns()$name == "hill_by_fn", ]
  expect_false(row$session_only)
  expect_identical(row$package, "gDRutils")
  expect_identical(row$fn_name, "fit_drug_response_metrics")
})


test_that("a broken fit function is refused at registration", {
  expect_error(
    register_fit_fn("boom", fn = function(dt) stop("boom"), data_type = "single-agent"),
    "synthetic dose-response slice: boom"
  )
  expect_error(
    register_fit_fn("words", fn = function(dt) list(a = "x"), data_type = "single-agent"),
    "no number"
  )
  expect_error(
    register_fit_fn("rows", fn = function(dt) data.frame(a = 1:2), data_type = "single-agent"),
    "2 rows"
  )
  expect_error(
    register_fit_fn("unnamed", fn = function(dt) list(1), data_type = "single-agent"),
    "named list"
  )
  expect_false(any(c("boom", "words", "rows", "unnamed") %in% get_fit_fns()$name))

  # no synthetic slice for a combination, and the check can be turned off
  register_fit_fn("combo_boom", fn = function(dt) stop("boom"), data_type = "combination")
  withr::defer(unregister_fit_fn("combo_boom"))
  register_fit_fn("unchecked", fn = function(dt) stop("boom"), data_type = "single-agent",
                  check = FALSE)
  withr::defer(unregister_fit_fn("unchecked"))
  expect_true(all(c("combo_boom", "unchecked") %in% get_fit_fns()$name))
})


test_that("a registered solver is chosen by its name", {
  register_solver("session_drc", .session_solver, "drc through a session function")
  withr::defer(unregister_solver("session_drc"))
  dt <- .registration_dt()
  expect_identical(get_solver("session_drc"), .session_solver)
  expect_equal(fit_drug_response_metrics(dt, solver = "session_drc"),
               fit_drug_response_metrics(dt, solver = .session_solver))
  expect_equal(fit_drug_response_metrics(dt, solver = "drc"), fit_drug_response_metrics(dt))
  expect_error(fit_drug_response_metrics(dt, solver = "no_such_solver"), "Unknown solver")

  # drc warns "NaNs produced" on some slices of the synthetic data
  se <- suppressWarnings(apply_fit(.registration_se(), fit_drug_response_metrics, "single-agent",
                                   output_assay = "hill_by_name", fit_source = "by_name",
                                   fit_args = list(solver = "drc")))
  rec <- get_fit_provenance(se, "hill_by_name", "by_name")
  expect_identical(rec$solver, "drc")
  expect_identical(rec$solver_package, "gDRutils")
  chk <- check_reproducibility(se, "hill_by_name", "by_name")
  expect_true(all(chk$reproducible), info = paste(chk$detail, collapse = "; "))

  se <- suppressWarnings(apply_fit(.registration_se(), fit_drug_response_metrics, "single-agent",
                                   output_assay = "hill_session", fit_source = "session",
                                   fit_args = list(solver = "session_drc")))
  rec <- get_fit_provenance(se, "hill_session", "session")
  expect_identical(rec$solver, "session_drc")
  expect_null(rec$solver_package)
})


test_that("apply_fits takes registered names", {
  se <- suppressWarnings(apply_fits(.registration_se(), list(hill = "fit_drug_response_metrics"),
                                    "single-agent", fit_source = "by_name"))
  expect_true("hill" %in% SummarizedExperiment::assayNames(se))
  expect_identical(get_fit_provenance(se, "hill", "by_name")$fn$name, "fit_drug_response_metrics")
})


test_that("a package registers a fit function and a solver from .onLoad() like the built-ins", {
  skip_on_cran()
  skip_on_bioc()
  pkg_dir <- file.path(withr::local_tempdir(), "toyfit")
  lib <- withr::local_tempdir()
  dir.create(file.path(pkg_dir, "R"), recursive = TRUE)
  writeLines(c("Package: toyfit", "Version: 0.0.1", "Title: Toy fit", "Description: Toy.",
               "License: MIT", "Encoding: UTF-8"),
             file.path(pkg_dir, "DESCRIPTION"))
  writeLines(c("export(toy_mean)", "export(toy_solver)"), file.path(pkg_dir, "NAMESPACE"))
  writeLines(c(
    "toy_mean <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))",
    "toy_solver <- function(conc, x, model, control = list()) gDRutils::solver_drc(conc, x, model, control)",
    ".onLoad <- function(libname, pkgname) {",
    "  gDRutils::register_fit_fn('toy_mean', package = 'toyfit', data_type = 'single-agent')",
    "  gDRutils::register_solver('toy_solver', package = 'toyfit', description = 'drc again')",
    "}"
  ), file.path(pkg_dir, "R", "toy.R"))
  out <- system2(file.path(R.home("bin"), "R"),
                 c("CMD", "INSTALL", "--no-test-load", paste0("--library=", shQuote(lib)), shQuote(pkg_dir)),
                 stdout = TRUE, stderr = TRUE)
  skip_if_not(dir.exists(file.path(lib, "toyfit")), paste(out, collapse = "\n"))

  withr::local_libpaths(lib, action = "prefix")
  loadNamespace("toyfit")
  withr::defer({
    unregister_fit_fn("toy_mean")
    unregister_solver("toy_solver")
    unloadNamespace("toyfit")
  })

  row <- get_fit_fns()[get_fit_fns()$name == "toy_mean", ]
  native <- get_fit_fns()[get_fit_fns()$name == "fit_drug_response_metrics", ]
  expect_identical(names(row), names(native))
  expect_identical(row$package, "toyfit")
  expect_true(row$available)
  expect_false(row$session_only)
  info <- get_solver_info()
  expect_identical(info$package[info$name == "toy_solver"], "toyfit")
  expect_true("toy_solver" %in% names(get_solvers()))

  se <- apply_fit(.registration_se(), "toy_mean", "single-agent",
                  output_assay = "toy_mean", fit_source = "toy")
  rec <- get_fit_provenance(se, "toy_mean", "toy")$fn
  native_rec <- get_fit_provenance(
    suppressWarnings(apply_fit(.registration_se(), "fit_drug_response_metrics", "single-agent",
                               output_assay = "hill", fit_source = "hill")),
    "hill", "hill"
  )$fn
  expect_identical(rec$package, "toyfit")
  expect_identical(rec$version, "0.0.1")
  expect_identical(rec$name, "toy_mean")
  expect_null(rec$source)
  expect_true(all(c("name", "package", "version", "hash") %in% names(native_rec)))
  expect_true(all(c("name", "package", "version", "hash") %in% names(rec)))
  chk <- check_reproducibility(se, "toy_mean", "toy")
  expect_true(all(chk$reproducible), info = paste(chk$detail, collapse = "; "))

  se <- suppressWarnings(apply_fit(.registration_se(), fit_drug_response_metrics, "single-agent",
                                   output_assay = "toy_hill", fit_source = "toy",
                                   fit_args = list(solver = "toy_solver")))
  rec <- get_fit_provenance(se, "toy_hill", "toy")
  expect_identical(rec$solver, "toy_solver")
  expect_identical(rec$solver_package, "toyfit")
})
