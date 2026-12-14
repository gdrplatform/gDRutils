# One loop over the experiment-type registry: for every built-in type the copies of what the type says
# about itself must agree. The checks are in helper-experiment_type_consistency.R. Everything here is
# read from the public API of the registry (get_experiment_types(), get_fit_profiles(),
# get_default_identifiers()), and no test names a type or pins the value of a record: what to expect comes
# from the records, so that the tests hold for the registry as it is today and for a registry that changed
# a record.
#
# Always on: the structural loop over the records, the MAE schema, and the tests that break each copy on
# purpose and expect the check to name it. Opt-in (GDR_REGRESSION_GATE=true, see helper-regression_gate.R):
# the comparison of the records with objects, the golden objects of gDRtestData and the time-course object
# of the fixtures, because it reads data that can change without a change of this package.

####
# The registry as the public API shows it
####

# the built-in records: a record that was registered in the session carries the bodies of its fit profiles
builtin_records <- function() Filter(function(r) is.null(r[["profiles"]]), get_experiment_types())

schema_enum <- function() {
  path <- file.path(system.file("schemas", package = "gDRutils"), "mae.json")
  as.character(unlist(jsonlite::read_json(path)$properties$experiment_names$items$enum))
}

# the copies as the code reads them, to be broken one at a time
consistency_inputs <- function() {
  list(records = builtin_records(), profiles = get_fit_profiles(), roles = names(get_default_identifiers()),
       schema_enum = schema_enum())
}

violations_of <- function(x) experiment_type_violations(x$records, x$profiles, x$roles, x$schema_enum)

test_that("every built-in type agrees with its fit profiles, roles, assays, normalizations and the schema", {
  x <- consistency_inputs()
  expect_gt(length(x$records), 0L)
  v <- violations_of(x)
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
})

test_that("the MAE-level schema accepts an experiment of every built-in type", {
  skip_if_not_installed("gDRtestData")
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  for (nm in names(builtin_records())) {
    mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = stats::setNames(list(se), nm))
    expect_true(isTRUE(validate_mae_with_schema(mae)[["mae"]]), info = nm)
  }
})

####
# Each copy broken on purpose: the check must name the copy
####

# change(inputs) returns the inputs with one copy broken; `expected` is a pattern that the new violations
# must match, and `type` the type that must be named in one of them. The violations that the real copies
# already have do not count, so that these tests keep working when a real copy is broken.
broken_copy <- function(what, change, type, expected) {
  v <- setdiff(violations_of(change(consistency_inputs())), violations_of(consistency_inputs()))
  hits <- grep(expected, v, value = TRUE)
  expect_gt(length(hits), 0L, label = paste0("a violation matching '", expected, "' after: ", what,
                                              " (got: ", paste(v, collapse = " | "), ")"))
  expect_true(any(startsWith(hits, paste0(type, ": "))), info = what)
}

first_profile <- function(rec) rec[["fit_profiles"]][[1]]

test_that("the check fails when a fit profile is renamed, in the profile registry or in a record", {
  for (nm in names(builtin_records())) {
    p <- first_profile(builtin_records()[[nm]])
    broken_copy(paste("rename the profile", p, "in the fit-profile registry"), function(x) {
      names(x$profiles)[names(x$profiles) == p] <- paste0(p, "-renamed")
      x
    }, nm, paste0("fit profile '", p, "' does not exist"))

    # a profile named by the record that nothing defines, as the only one and as a further one
    broken_copy(paste("name a missing profile instead of the first one of", nm), function(x) {
      x$records[[nm]]$fit_profiles[[1]] <- "no-such-profile"
      x
    }, nm, "fit profile 'no-such-profile' does not exist")
    broken_copy(paste("add a missing profile to", nm), function(x) {
      x$records[[nm]]$fit_profiles <- c(x$records[[nm]]$fit_profiles, "no-such-profile")
      x
    }, nm, "fit profile 'no-such-profile' does not exist")
  }
})

test_that("the check fails when a role is dropped from the identifier list or misspelled in a record", {
  records <- builtin_records()
  for (role in unique(unlist(lapply(records, function(r) r[["nested_roles"]])))) {
    nm <- names(Filter(function(r) role %in% r[["nested_roles"]], records))[[1]]
    broken_copy(paste("drop", role, "from the identifier roles"), function(x) {
      x$roles <- setdiff(x$roles, role)
      x
    }, nm, paste0("nested roles ", role, " are not identifier roles"))
  }
  for (nm in names(records)) {
    role <- records[[nm]][["nested_roles"]][[1]]
    broken_copy(paste("misspell", role, "in the", nm, "record"), function(x) {
      x$records[[nm]]$nested_roles[[1]] <- paste0(role, "_x")
      x
    }, nm, paste0("nested roles ", role, "_x are not identifier roles"))
  }
})

test_that("the check fails when a fit profile and its record disagree about what is nested", {
  roles <- names(get_default_identifiers())
  for (nm in names(builtin_records())) {
    rec <- builtin_records()[[nm]]
    p <- first_profile(rec)
    nested_by_profile <- as.character(get_fit_profiles()[[p]][["nested_cols"]])
    # the record stops nesting by a role that its profile nests by
    broken_copy(paste("drop", nested_by_profile[[1]], "from the nested roles of", nm), function(x) {
      x$records[[nm]]$nested_roles <- setdiff(x$records[[nm]]$nested_roles, nested_by_profile[[1]])
      x
    }, nm, paste0("the fit profile '", p, "' nests by ", nested_by_profile[[1]], ", which the record does not nest by"))
    # the profile starts to nest by a role that the record does not nest by
    other <- setdiff(roles, rec[["nested_roles"]])[[1]]
    broken_copy(paste("let", p, "nest by", other), function(x) {
      x$profiles[[p]]$nested_cols <- c(x$profiles[[p]]$nested_cols, other)
      x
    }, nm, paste0("the fit profile '", p, "' nests by ", other, ", which the record does not nest by"))
    # the profile names a column instead of a role
    broken_copy(paste("name a column instead of a role in", p), function(x) {
      x$profiles[[p]]$nested_cols <- "Concentration"
      x
    }, nm, paste0("the fit profile '", p, "' nests by Concentration, which is not an identifier role"))
  }
})

test_that("the check fails when the schema enum is edited", {
  for (nm in names(builtin_records())) {
    broken_copy(paste("remove", nm, "from the schema enum"), function(x) {
      x$schema_enum <- setdiff(x$schema_enum, nm)
      x
    }, nm, "schema enum .* does not list the type")
    broken_copy(paste("misspell", nm, "in the schema enum"), function(x) {
      x$schema_enum[x$schema_enum == nm] <- paste0(nm, "s")
      x
    }, nm, "schema enum .* does not list the type")
  }
  # a type that gains a record but nothing else is visited by the loop
  broken_copy("add a record that nothing else knows", function(x) {
    x$records[["biochemical"]] <- x$records[[1]]
    x$records[["biochemical"]]$name <- "biochemical"
    x
  }, "biochemical", "schema enum")
})

test_that("the check fails when a profile slices by a normalization that the record does not declare", {
  checked <- 0L
  for (nm in names(builtin_records())) {
    for (p in builtin_records()[[nm]][["fit_profiles"]]) {
      prof <- get_fit_profiles()[[p]]
      values <- as.character(unlist(prof[["slicing_values"]]))
      if (!"normalization_type" %in% prof[["slicing_cols"]] || !length(values)) next
      checked <- checked + 1L
      broken_copy(paste("let", p, "slice by a normalization that", nm, "does not declare"), function(x) {
        x$profiles[[p]]$slicing_values <- c(values, "ZZ")
        x
      }, nm, paste0("the fit profile '", p, "' slices by ZZ, which the record does not declare as a normalization"))
      broken_copy(paste("drop", values[[1]], "from the normalizations of", nm), function(x) {
        keep <- vapply(x$records[[nm]]$normalizations, function(n) n$id != values[[1]], logical(1))
        x$records[[nm]]$normalizations <- x$records[[nm]]$normalizations[keep]
        x
      }, nm, paste0("the fit profile '", p, "' slices by ", values[[1]], ", which the record does not declare"))
    }
  }
  expect_gt(checked, 0L)
})

# the record no longer declares (nor requires) an assay, so that only the rule about the profiles is exercised
undeclare_assay <- function(x, nm, assay) {
  x$records[[nm]]$assays <- lapply(x$records[[nm]]$assays, function(a) setdiff(a, assay))
  x$records[[nm]]$required_assays <- setdiff(x$records[[nm]]$required_assays, assay)
  x
}

test_that("the check fails when an assay that a record requires or a profile reads is not declared", {
  for (nm in names(builtin_records())) {
    rec <- builtin_records()[[nm]]
    p <- first_profile(rec)
    input <- get_fit_profiles()[[p]][["input_assay"]]
    undeclare <- function(x) undeclare_assay(x, nm, input)
    if ("fit_profile_input_assays_declared" %in% rec[["invariant_exceptions"]]) {
      # the record says that this disagreement is intended: the check lets it pass
      expect_identical(setdiff(violations_of(undeclare(consistency_inputs())), violations_of(consistency_inputs())),
                       character(0))
    } else {
      broken_copy(paste("undeclare", input, "in", nm), undeclare, nm,
                  paste0("the fit profile '", p, "' reads the assay ", input, ", which the record does not declare"))
    }
    if (!"required_assays_subset_of_assays" %in% rec[["invariant_exceptions"]]) {
      broken_copy(paste("require an assay that", nm, "does not declare"), function(x) {
        x$records[[nm]]$required_assays <- c(x$records[[nm]]$required_assays, "NotAnAssay")
        x
      }, nm, "requires NotAnAssay, which it does not declare as assays")
    }
  }
  # naming the invariant in the record is what turns the check off, for the profile that reads the assay
  plain <- Filter(function(r) !"fit_profile_input_assays_declared" %in% r[["invariant_exceptions"]], builtin_records())
  nm <- names(plain)[[1]]
  x <- undeclare_assay(consistency_inputs(), nm, get_fit_profiles()[[first_profile(plain[[1]])]][["input_assay"]])
  expect_gt(length(setdiff(violations_of(x), violations_of(consistency_inputs()))), 0L)
  x$records[[nm]]$invariant_exceptions <- c(x$records[[nm]]$invariant_exceptions, "fit_profile_input_assays_declared")
  expect_identical(setdiff(violations_of(x), violations_of(consistency_inputs())), character(0))
})

####
# The check against objects, on objects that show their record exactly (no data needed)
####

# an object that shows a record exactly: what the record declares, and nothing else
perfect_object <- function(rec) {
  list(label = "synthetic object", assays = unlist(rec[["assays"]], use.names = FALSE),
       metrics = vapply(rec[["metrics"]], function(m) m[["name"]], character(1)),
       normalizations = vapply(rec[["normalizations"]], function(n) n[["id"]], character(1)))
}

object_inputs <- function() {
  records <- builtin_records()
  list(records = records, observed = lapply(records, function(r) list(perfect_object(r))))
}

object_violations_of <- function(x, unobserved = character(0)) {
  experiment_object_violations(x$records, x$observed, unobserved)
}

# what a change of the objects adds to the violations of the unchanged ones
broken_object <- function(what, change, type, expected) {
  v <- object_violations_of(change(object_inputs()))
  hits <- grep(expected, v, value = TRUE)
  expect_gt(length(hits), 0L, label = paste0("a violation matching '", expected, "' after: ", what,
                                              " (got: ", paste(v, collapse = " | "), ")"))
  expect_true(any(startsWith(hits, paste0(type, ": "))), info = what)
}

test_that("objects that show their records exactly raise nothing, and each deviation is named", {
  expect_identical(object_violations_of(object_inputs()), character(0))
  for (nm in names(builtin_records())) {
    rec <- builtin_records()[[nm]]
    required <- as.character(rec[["required_assays"]])
    declared <- unlist(rec[["assays"]], use.names = FALSE)
    change_object <- function(f) {
      function(x) {
        x$observed[[nm]][[1]] <- f(x$observed[[nm]][[1]])
        x
      }
    }
    broken_object(paste("the object of", nm, "loses", required[[1]]), change_object(function(o) {
      o$assays <- setdiff(o$assays, required[[1]])
      o
    }), nm, paste0("lacks the required assays ", required[[1]]))
    optional <- setdiff(declared, required)
    if (length(optional)) {
      broken_object(paste("the object of", nm, "loses", optional[[1]]), change_object(function(o) {
        o$assays <- setdiff(o$assays, optional[[1]])
        o
      }), nm, paste0("lacks the declared assays ", optional[[1]]))
    }
    broken_object(paste("the object of", nm, "gains an assay"), change_object(function(o) {
      o$assays <- c(o$assays, "Phantom")
      o
    }), nm, "holds the assays Phantom, which the record does not declare")
    metrics <- vapply(rec[["metrics"]], function(m) m[["name"]], character(1))
    if (length(metrics)) {
      broken_object(paste("the Metrics of", nm, "lose", metrics[[1]]), change_object(function(o) {
        o$metrics <- setdiff(o$metrics, metrics[[1]])
        o
      }), nm, paste0("no Metrics column for the declared metrics ", metrics[[1]]))
    }
    broken_object(paste("the object of", nm, "holds a normalization that is not declared"),
                  change_object(function(o) {
                    o$normalizations <- c(o$normalizations, "ZZ")
                    o
                  }), nm, "holds the normalizations .*ZZ but the record declares")
    broken_object(paste("no object holds", nm), function(x) {
      x$observed[[nm]] <- NULL
      x
    }, nm, "no object holds the type")
  }
  # naming a type as unobserved is what turns that message off, nothing else
  x <- object_inputs()
  nm <- names(x$records)[[1]]
  x$observed[[nm]] <- NULL
  expect_identical(object_violations_of(x, unobserved = nm), character(0))
  expect_length(object_violations_of(x), 1L)
})

####
# Opt-in: the records against the objects that exist (GDR_REGRESSION_GATE=true)
####

# The objects that show what a type looks like: the experiments of the golden objects of gDRtestData, and
# the time-course object of the fixtures. A legacy record has no object of its own: it is read against the
# objects of the record that its group names (the co-dilution data were single-agent experiments with a
# partner drug). A golden object that the check found to disagree with a record and that is excused until it
# is regenerated: the Metrics of finalMAE_prism.qs2 have neither fit_message nor fit_id, which the fits of
# gDRutils write since 1.13.4 (gDRtestData 1.13.3 regenerated seven reference datasets, not this one).
# With the gate on, the excuse is checked too: the test below fails as soon as the object is regenerated, so
# that the excuse cannot outlive its reason.
stale_golden_metrics <- c("finalMAE_prism.qs2" = "fit_message")

# The time-course object of the fixtures holds what stored objects held before the pipeline made the standard
# assays: RawTreated, Controls and LogFoldChange, the required ones. The record also declares Normalized,
# Averaged and Metrics (RV and GR per window) and says that stored objects lack them until they are
# regenerated. The fixture is excused for lacking them, because the tests of the validators read it as the
# object of that kind (fixtures/time_course_mae.rds is not regenerated here: gDRutils cannot run the pipeline).
# What the pipeline writes, the Metrics columns and the normalizations of those assays, is checked against the
# record in gDRcore, where the pipeline runs (test-experiment_type_consistency.R there). As for the prism
# object, the excuse is checked too: the test below fails as soon as the fixture holds the assays.
stale_fixture_assays <- list("time_course_mae.rds" = c("Normalized", "Averaged", "Metrics"))

.observed_cache <- new.env(parent = emptyenv())
observed_experiments <- function() {
  if (!is.null(.observed_cache$value)) return(.observed_cache$value)
  files <- list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$",
                      full.names = TRUE)
  if (!length(files)) stop("the regression gate is on but gDRtestData holds no golden objects", call. = FALSE)
  observed <- list()
  for (f in files) {
    mae <- qs2::qs_read(f)
    for (e in names(MultiAssayExperiment::experiments(mae))) {
      o <- summarize_experiment(mae[[e]], paste(basename(f), e))
      excused <- stale_golden_metrics[basename(f)]
      if (!is.na(excused) && !is.null(o$metrics)) {
        .observed_cache$stale <- c(.observed_cache$stale, stats::setNames(
          paste(setdiff(excused, o$metrics), collapse = ","), paste(basename(f), e)))
        o$metrics <- union(o$metrics, excused)
      }
      observed[[e]] <- c(observed[[e]], list(o))
    }
  }
  tc_name <- get_supported_experiments("time-course")
  tc_mae <- readRDS(test_path("fixtures", "time_course_mae.rds"))
  tc <- summarize_experiment(tc_mae[[tc_name]], "fixtures/time_course_mae.rds")
  excused <- stale_fixture_assays[["time_course_mae.rds"]]
  .observed_cache$stale_fixture <- intersect(excused, tc$assays)
  tc$assays <- union(tc$assays, excused)
  observed[[tc_name]] <- list(tc)
  for (rec in Filter(function(r) identical(r[["status"]], "legacy"), builtin_records())) {
    observed[[rec[["name"]]]] <- observed[[rec[["group"]]]]
  }
  .observed_cache$value <- observed
  observed
}

test_that("the golden objects of gDRtestData and the time-course fixture hold what the records declare", {
  require_gate_package("gDRtestData")
  v <- experiment_object_violations(builtin_records(), observed_experiments())
  expect_true(length(v) == 0L, info = paste(c("an object and its record disagree:", v), collapse = "\n"))
})

test_that("the golden object that is excused still lacks what it is excused for", {
  require_gate_package("gDRtestData")
  observed_experiments()
  stale <- .observed_cache$stale
  regenerated <- names(stale)[!nzchar(stale)]
  if (length(regenerated)) {
    stop(sprintf(paste("the golden object %s of gDRtestData now holds the Metrics column %s that this test excuses it",
                       "for lacking: it was regenerated. Remove the entry from stale_golden_metrics in",
                       "tests/testthat/test-experiment_type_consistency.R and re-pin the regression-gate fixture"),
                 toString(regenerated), toString(stale_golden_metrics)), call. = FALSE)
  }
  expect_gt(length(stale), 0L)
})

test_that("the time-course fixture that is excused still lacks what it is excused for", {
  require_gate_package("gDRtestData")
  observed_experiments()
  regenerated <- .observed_cache$stale_fixture
  if (length(regenerated)) {
    stop(sprintf(paste("fixtures/time_course_mae.rds now holds the assays %s that this test excuses it for lacking:",
                       "it was regenerated. Remove the entry from stale_fixture_assays in",
                       "tests/testthat/test-experiment_type_consistency.R"), toString(regenerated)), call. = FALSE)
  }
  expect_gt(length(stale_fixture_assays), 0L)
})
