# The units of the regression gate of gDRutils (see helper-regression_gate.R for what a unit is).
#
# gDRutils owns the conversion of the assays of a stored object into tables, so its units are the
# Normalized, Averaged and Metrics assays of every experiment of the golden objects of gDRtestData
# (finalMAE_*.qs2): the objects are read as they are, and only the code of gDRutils runs on them. The
# units that run the gDRcore pipeline (regenerated datasets, the time-course plate) are gDRcore's.
# The same split as in the digest script that the CI pipeline runs outside this package: its "stored::" units.

.GATE_ASSAYS <- c("Normalized", "Averaged", "Metrics")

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
      for (a in .GATE_ASSAYS) {
        dt <- gate_assay_dt(mae[[e]], a)
        if (!is.null(dt)) units[[paste("stored", nm, e, a, sep = "::")]] <- gate_summarize_unit(dt)
      }
    }
  }
  units
}
