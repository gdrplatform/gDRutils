# One loop over the experiment-type registry: for every built-in type (the live ones and the legacy
# co-dilution record) the copies of what the type says about itself must agree. The check itself is
# experiment_type_violations() in helper-experiment_type_consistency.R. The second half of this file
# breaks each copy on purpose and expects the check to notice, so that a check that cannot fail is
# found here and not in a review.

# The objects that show what a type looks like: the experiments of the golden objects of gDRtestData
# (single-agent and combination), and the time-course object of the fixtures, which the gDRcore
# pipeline built (assays RawTreated, Controls and LogFoldChange; gDRcore checks the synthetic plate
# of its own tests, which also has the GrowthRates and Metrics of fit_SE.timecourse()).
# The legacy co-dilution record has no object of its own since gDRtestData 1.13.5 (the co-dilution
# data are combination experiments now); its objects were single-agent experiments with a partner
# drug in rowData (the description of its fit profile), so it is read against those.
# A golden object that the check found to disagree with the record, and that is excused until it is
# regenerated: the Metrics of finalMAE_prism.qs2 have neither fit_message nor fit_id, which the fits of
# gDRutils write since 1.13.4 (gDRtestData 1.13.3 regenerated seven reference datasets, not this one).
# The excuse is pinned by the test "the golden object that is excused still lacks what it is excused
# for", which fails as soon as the object is regenerated, so that the excuse cannot outlive its reason.
stale_golden_metrics <- c("finalMAE_prism.qs2" = "fit_message")

.observed_cache <- new.env(parent = emptyenv())
observed_experiments <- function() {
  if (!is.null(.observed_cache$value)) return(.observed_cache$value)
  files <- list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$",
                      full.names = TRUE)
  skip_if(length(files) == 0L, "no golden objects in gDRtestData")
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
  observed[[tc_name]] <- list(summarize_experiment(tc_mae[[tc_name]], "fixtures/time_course_mae.rds"))
  observed[["co-dilution"]] <- observed[["single-agent"]]
  .observed_cache$value <- observed
  observed
}

builtin_records <- function() {
  recs <- get_experiment_types()
  recs[intersect(names(recs), gDRutils:::.builtin_experiment_types())]
}

schema_enum <- function() {
  path <- file.path(system.file("schemas", package = "gDRutils"), "mae.json")
  as.character(unlist(jsonlite::read_json(path)$properties$experiment_names$items$enum))
}

# the copies as the code reads them, to be broken one at a time
consistency_inputs <- function() {
  list(records = builtin_records(), profiles = get_fit_profiles(), roles = names(get_default_identifiers()),
       schema_enum = schema_enum(), observed = observed_experiments())
}

violations_of <- function(x, unobserved = character(0)) {
  experiment_type_violations(x$records, x$profiles, x$roles, x$schema_enum, x$observed, unobserved)
}

test_that("every built-in type agrees with its fit profile, roles, assays, normalizations, metrics and the schema", {
  x <- consistency_inputs()
  # the loop covers every built-in type, so that a type added without a record check is noticed
  expect_identical(names(x$records), c("single-agent", "combination", "co-dilution", "time-course"))
  expect_identical(vapply(x$records, function(r) r$status, ""),
                   c("single-agent" = "live", combination = "live", "co-dilution" = "legacy", "time-course" = "live"))
  # and that no type is waved through for lack of an object to check it against
  expect_true(all(vapply(x$observed[names(x$records)], length, integer(1)) > 0L))

  v <- violations_of(x)
  expect_true(length(v) == 0L, info = paste(c("the copies of a type disagree:", v), collapse = "\n"))
})

test_that("the golden object that is excused still lacks what it is excused for", {
  observed_experiments()
  expect_identical(.observed_cache$stale, c("finalMAE_prism.qs2 single-agent" = "fit_message"))
})

test_that("the MAE-level schema accepts an experiment of every built-in type", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  for (nm in names(builtin_records())) {
    mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = stats::setNames(list(se), nm))
    expect_true(isTRUE(validate_mae_with_schema(mae)[["mae"]]), info = nm)
  }
})

####
# Each copy broken on purpose: the check must name the copy
####

# breaks(inputs) returns the inputs with one copy broken; `expected` is a pattern that the
# violations must match, and `type` the type that must be named in it
# What the broken copy adds to the violations that the real copies already have, so that these
# tests keep working (and the one test above names the real disagreement) when a real copy is broken.
broken_copy <- function(what, change, type, expected) {
  x <- change(consistency_inputs())
  v <- setdiff(violations_of(x), violations_of(consistency_inputs()))
  expect_gt(length(v), 0L, label = paste("violations after:", what))
  hits <- grep(expected, v, value = TRUE)
  expect_gt(length(hits), 0L, label = paste0("a violation matching '", expected, "' after: ", what,
                                              " (got: ", paste(v, collapse = " | "), ")"))
  expect_true(all(startsWith(hits, paste0(type, ": "))), info = what)
  invisible(v)
}

test_that("the check fails when a fit profile is renamed, in the profile registry or in the record", {
  broken_copy("rename the profile 'combination' in the fit-profile registry", function(x) {
    names(x$profiles)[names(x$profiles) == "combination"] <- "combination-renamed"
    x
  }, "combination", "fit profile 'combination' does not exist")

  broken_copy("rename the profile of the single-agent record", function(x) {
    x$records[["single-agent"]]$fit_profiles <- "single_agent"
    x
  }, "single-agent", "fit profile 'single_agent' does not exist")

  # the second profile of a type counts as well
  broken_copy("rename the second profile of time-course", function(x) {
    x$records[["time-course"]]$fit_profiles[[2]] <- "time-course-metric"
    x
  }, "time-course", "fit profile 'time-course-metric' does not exist")
})

test_that("the check fails when a role is dropped from the identifier list or misspelled in a record", {
  broken_copy("drop concentration2 from the identifier roles", function(x) {
    x$roles <- setdiff(x$roles, "concentration2")
    x
  }, "combination", "nested roles concentration2 are not identifier roles")

  broken_copy("drop duration from the identifier roles", function(x) {
    x$roles <- setdiff(x$roles, "duration")
    x
  }, "time-course", "nested roles duration are not identifier roles")

  broken_copy("misspell a role in the combination record", function(x) {
    x$records[["combination"]]$nested_roles <- c("concentration", "concentration_2")
    x
  }, "combination", "nested roles concentration_2 are not identifier roles")

  broken_copy("drop a role from the nested roles of the record", function(x) {
    x$records[["time-course"]]$nested_roles <- "concentration"
    x
  }, "time-course", "differ from the nested columns of the fit profile 'time-course'")

  broken_copy("change the nested columns of the profile", function(x) {
    x$profiles[["combination"]]$nested_cols <- c("concentration", "concentration2", "duration")
    x
  }, "combination", "differ from the nested columns of the fit profile 'combination'")

  broken_copy("name a column instead of a role in a profile", function(x) {
    x$profiles[["single-agent"]]$nested_cols <- "Concentration"
    x
  }, "single-agent", "nests by Concentration, which is not an identifier role")
})

test_that("the check fails when the schema enum is edited", {
  for (nm in names(builtin_records())) {
    broken_copy(paste("remove", nm, "from the schema enum"), function(x) {
      x$schema_enum <- setdiff(x$schema_enum, nm)
      x
    }, nm, "schema enum .* does not list the type")
  }
  broken_copy("misspell a name in the schema enum", function(x) {
    x$schema_enum[x$schema_enum == "combination"] <- "combinations"
    x
  }, "combination", "schema enum .* does not list the type")
})

test_that("the check fails when an object lacks an assay the record declares, or holds one it does not", {
  drop_assay <- function(type, assay) {
    function(x) {
      x$observed[[type]] <- lapply(x$observed[[type]], function(o) {
        o$assays <- setdiff(o$assays, assay)
        o
      })
      x
    }
  }
  broken_copy("remove Metrics from the single-agent objects", drop_assay("single-agent", "Metrics"),
              "single-agent", "lacks the required assays Metrics")
  broken_copy("remove scores from the combination objects", drop_assay("combination", "scores"),
              "combination", "lacks the declared assays scores")
  broken_copy("remove LogFoldChange from the time-course object", drop_assay("time-course", "LogFoldChange"),
              "time-course", "lacks the required assays LogFoldChange")

  broken_copy("an object holds an assay that the record does not declare", function(x) {
    x$observed[["combination"]][[1]]$assays <- c(x$observed[["combination"]][[1]]$assays, "SmoothedScores")
    x
  }, "combination", "holds the assays SmoothedScores, which the record does not declare")

  broken_copy("remove an assay from the declaration of the record", function(x) {
    x$records[["single-agent"]]$assays$averaged <- character(0)
    x
  }, "single-agent", "holds the assays Averaged, which the record does not declare")
})

test_that("the check fails when the normalizations or the metrics of a record and an object disagree", {
  broken_copy("drop GR from the normalizations of the record", function(x) {
    x$records[["single-agent"]]$normalizations <- x$records[["single-agent"]]$normalizations[1]
    x
  }, "single-agent", "slices by GR, which the record does not declare as a normalization")

  broken_copy("declare a normalization that no object has", function(x) {
    x$records[["combination"]]$normalizations <- c(x$records[["combination"]]$normalizations,
                                                   list(list(id = "EI", label = "Enzyme inhibition")))
    x
  }, "combination", "holds the normalizations GR, RV but the record declares EI, GR, RV")

  broken_copy("let a profile slice by a normalization that the record does not declare", function(x) {
    x$profiles[["combination"]]$slicing_values <- c("GR", "RV", "NGR")
    x
  }, "combination", "slices by NGR")

  broken_copy("declare a metric that the Metrics assay does not have", function(x) {
    x$records[["single-agent"]]$metrics <- c(x$records[["single-agent"]]$metrics,
                                             list(list(name = "gr50", label = "GR50", better = "lower")))
    x
  }, "single-agent", "no Metrics column for the declared metrics gr50")

  broken_copy("remove a column from the Metrics objects", function(x) {
    x$observed[["combination"]] <- lapply(x$observed[["combination"]], function(o) {
      o$metrics <- setdiff(o$metrics, "ec50")
      o
    })
    x
  }, "combination", "no Metrics column for the declared metrics ec50")
})

test_that("the check fails for a type that has no object and is not named as such", {
  broken_copy("take the time-course object away", function(x) {
    x$observed[["time-course"]] <- NULL
    x
  }, "time-course", "no object holds the type")

  # a type that gains a record but no check: a new built-in record is visited by the loop
  broken_copy("add a record of a type that nothing else knows", function(x) {
    x$records[["biochemical"]] <- x$records[["single-agent"]]
    x$records[["biochemical"]]$name <- "biochemical"
    x
  }, "biochemical", "schema enum")

  # and naming the type as unobserved is what turns the message off, nothing else
  real <- violations_of(consistency_inputs())
  x <- consistency_inputs()
  x$observed[["time-course"]] <- NULL
  expect_identical(setdiff(violations_of(x, unobserved = "time-course"), real), character(0))
  expect_length(setdiff(violations_of(x), real), 1L)
})
