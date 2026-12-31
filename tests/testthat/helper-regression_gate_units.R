# The units of the regression gate of gDRutils (see helper-regression_gate.R for what a unit is).
#
# gDRutils owns the conversion of the assays of a stored object into tables, so its units are the
# Normalized, Averaged and Metrics assays of every experiment of the golden objects of gDRtestData
# (finalMAE_*.qs2), with the excess, isobolograms, all_iso_points and scores of the combination
# experiments: the objects are read as they are, and only the code of gDRutils runs on them. The units
# that run the gDRcore pipeline (regenerated datasets, the time-course plate) are gDRcore's.
# The same split as in the digest script that the CI pipeline runs outside this package: its "stored::" units.

.GATE_ASSAYS <- c("Normalized", "Averaged", "Metrics")
# the assays that a combination experiment holds besides those, all made from its fits
.GATE_COMBO_ASSAYS <- c("excess", "isobolograms", "all_iso_points", "scores")

gate_golden_files <- function() {
  sort(list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$",
                  full.names = TRUE))
}

# What the units depend on besides the code under test: the golden objects themselves. A fixture is
# compared only against the objects it was pinned on (see gate_inputs_match()).
gate_inputs <- function() {
  files <- gate_golden_files()
  list(gDRtestData = as.character(utils::packageVersion("gDRtestData")),
       golden_objects = as.list(stats::setNames(unname(tools::md5sum(files)), sub("\\.qs2$", "", basename(files)))))
}

# The summaries of the units of the code under test, by label.
gate_units <- function() {
  units <- list()
  for (f in gate_golden_files()) {
    nm <- sub("\\.qs2$", "", basename(f))
    mae <- qs2::qs_read(f)
    for (e in names(MultiAssayExperiment::experiments(mae))) {
      for (a in c(.GATE_ASSAYS, .GATE_COMBO_ASSAYS)) {
        dt <- gate_assay_dt(mae[[e]], a)
        if (!is.null(dt)) units[[paste("stored", nm, e, a, sep = "::")]] <- gate_summarize_unit(dt)
      }
    }
  }
  units
}

# The four outcomes of a fit, from one synthetic curve each: an ordinary fit, all responses equal
# (DRCConstantFitResult), fewer concentrations than n_point_cutoff (DRCTooFewPointsToFit) and a solver
# that fails (DRCInvalidFitResult). The golden objects hold no failed solver, so without this unit that
# path would not be pinned. The failing solver is registered for the fit and removed afterwards.
gate_fit_outcomes <- function() {
  conc <- c(0.001, 0.01, 0.1, 1, 10)
  response <- c(0.95, 0.8, 0.5, 0.2, 0.1)
  curves <- list(
    ordinary = data.table::data.table(Concentration = conc, x = response),
    constant = data.table::data.table(Concentration = conc, x = 0.7),
    too_few_points = data.table::data.table(Concentration = conc[1:3], x = response[1:3]),
    invalid = data.table::data.table(Concentration = conc, x = response))
  solver_name <- "regression_gate_failing_solver"
  register_solver(solver_name, function(conc, x, model, control) stop("this solver fails on purpose"),
                  "fails on purpose: the invalid-fit unit of the regression gate")
  on.exit(rm(list = solver_name, envir = get(".solver_registry", envir = asNamespace("gDRutils"))))
  rows <- lapply(names(curves), function(nm) {
    solver <- if (nm == "invalid") get_solvers()[[solver_name]] else solver_drc
    curve <- curves[[nm]][, normalization_type := "RV"]
    # the failing solver warns that it failed, which is the outcome this unit pins
    fit <- withCallingHandlers(fit_drug_response_metrics(curve, solver = solver), warning = function(w) {
      if (nm == "invalid") invokeRestart("muffleWarning")
    })
    data.table::data.table(curve = nm, data.table::as.data.table(fit))
  })
  dt <- data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
  data.table::setcolorder(dt, sort(names(dt), method = "radix"))
  dt
}

# The tables of the identity check (helper-regression_gate_identity.R): the Metrics of every experiment of
# the golden objects, the excess and scores of their combination experiments, and the four fit outcomes. The
# isobolograms are left out: their full tables would be two thirds of the reference, and the gate compares
# their summaries within the tolerance of the combination fits.
.GATE_IDENTITY_COMBO_ASSAYS <- c("excess", "scores")
gate_identity_units <- function() {
  units <- list()
  for (f in gate_golden_files()) {
    nm <- sub("\\.qs2$", "", basename(f))
    mae <- qs2::qs_read(f)
    for (e in names(MultiAssayExperiment::experiments(mae))) {
      for (a in c("Metrics", .GATE_IDENTITY_COMBO_ASSAYS)) {
        dt <- gate_identity_table(mae[[e]], a)
        if (!is.null(dt)) units[[paste("stored", nm, e, a, sep = "::")]] <- dt
      }
    }
  }
  units[["synthetic::fit_outcomes::Metrics"]] <- gate_fit_outcomes()
  units
}
