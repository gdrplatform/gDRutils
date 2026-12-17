context("concentration_units")

# Fixtures. The record is read through get_drug_units(), whose legacy warning is given once
# per session: every test that reads a legacy object starts with a session that has not warned.
.units_single_se <- function() {
  get_synthetic_data("finalMAE_small")[["single-agent"]]
}

.units_combo_se <- function() {
  get_synthetic_data("finalMAE_combo_matrix_small")[["combination"]]
}

.units_record <- function(se) S4Vectors::metadata(se)[["drug_units"]]

# A record as another writer could have stored it.
.units_with_record <- function(se, record) {
  S4Vectors::metadata(se)[["drug_units"]] <- record
  se
}

# The same, with a unit entry for the drugs
.units_entry <- function(unit = "nM", source = "declared") {
  list(unit = unit, source = source, converted_from = NULL)
}

test_that("normalize_unit maps the spellings to the canonical unit", {
  expect_identical(normalize_unit(c("M", "mM", "uM", "nM", "pM", "fM")), c("M", "mM", "uM", "nM", "pM", "fM"))
  expect_identical(normalize_unit(c("g/mL", "mg/mL", "ug/mL", "ng/mL", "pg/mL")),
                   c("g/mL", "mg/mL", "ug/mL", "ng/mL", "pg/mL"))
  # the micro sign (U+00B5), the Greek mu (U+03BC), um, UM and microM all give uM
  micro_sign <- "\u00b5M"
  greek_mu <- "\u03bcM"
  expect_false(identical(micro_sign, greek_mu))
  expect_identical(normalize_unit(c(micro_sign, greek_mu, "um", "UM", "microM", "uM")), rep("uM", 6L))
  expect_identical(normalize_unit(c("\u00b5g/mL", "\u03bcg/ml", "UG/ML")), rep("ug/mL", 3L))
  expect_identical(normalize_unit(c("nm", "NM", "nanoM", "pm", "fm", "mmol/L", "mol/L", "umol/L", "\u00b5mol/L")),
                   c("nM", "nM", "nM", "pM", "fM", "mM", "M", "uM", "uM"))
  expect_identical(normalize_unit(c("mg/ml", "ng/ML")), c("mg/mL", "ng/mL"))
  # white space (also a no-break space) is ignored; a factor is read as text
  expect_identical(normalize_unit(c(" nM ", "\u00a0uM")), c("nM", "uM"))
  expect_identical(normalize_unit(factor("mM")), "mM")
  # case matters where it carries meaning: mM is millimolar, M is molar
  expect_identical(normalize_unit(c("mM", "M")), c("mM", "M"))
})

test_that("normalize_unit refuses what it does not know and lists the known units", {
  known <- "M, mM, uM, nM, pM, fM, g/mL, mg/mL, ug/mL, ng/mL, pg/mL"
  expect_error(normalize_unit("furlong"), "unknown concentration unit: 'furlong'")
  expect_error(normalize_unit("furlong"), known, fixed = TRUE)
  # a metre, a millimetre and a millimolar cannot be told apart by case
  for (bad in c("m", "mm", "MM", "Mm", "")) {
    expect_error(normalize_unit(bad), "unknown concentration unit", info = bad)
  }
  expect_error(normalize_unit(NA_character_), "unknown concentration unit: NA")
  expect_error(normalize_unit(c("nM", "x", "y")), "'x', 'y'")
  expect_error(normalize_unit(1), "character")
  expect_identical(normalize_unit(character(0)), character(0))
})

test_that("unit_family and unit_to_uM_factor describe the unit table", {
  expect_identical(unit_family(c("M", "mM", "uM", "nM", "pM", "fM")), rep("molar", 6L))
  expect_identical(unit_family(c("g/mL", "mg/mL", "ug/mL", "ng/mL", "pg/mL")), rep("mass", 5L))
  expect_identical(unit_family(c("\u00b5M", "ug/ml")), c("molar", "mass"))
  expect_identical(unit_to_uM_factor(c("M", "mM", "uM", "nM", "pM", "fM")), c(1e6, 1e3, 1, 1e-3, 1e-6, 1e-9))
  expect_identical(unit_to_uM_factor(c("nM", "ug/mL", "mg/mL")), c(1e-3, NA_real_, NA_real_))
  expect_error(unit_family("furlong"), "unknown concentration unit")
  expect_error(unit_to_uM_factor("furlong"), "unknown concentration unit")
})

test_that("convert_concentration converts molar units", {
  expect_identical(convert_concentration(c(1, 250, 1e4), "nM"), c(0.001, 0.25, 10))
  expect_identical(convert_concentration(c(0.001, 0.25), "uM", "nM"), c(1, 250))
  expect_identical(convert_concentration(2, "mM", "uM"), 2000)
  expect_identical(convert_concentration(2, "M", "fM"), 2e15)
  expect_identical(convert_concentration(c(5, 7), "uM", "uM"), c(5, 7))
  expect_identical(convert_concentration(c(1, NA, Inf), "nM"), c(1e-3, NA, Inf))
  expect_identical(convert_concentration(numeric(0), "nM"), numeric(0))
  # the unit can differ per value
  expect_identical(convert_concentration(c(1, 1000), c("uM", "nM")), c(1, 1))
  expect_identical(convert_concentration(c(0.1, 0.1), "uM", c("nM", "pM")), c(100, 1e5))
  # any spelling
  expect_identical(convert_concentration(1, "\u00b5M", "nM"), 1000)
})

test_that("convert_concentration refuses mass concentrations and unknown units", {
  expect_error(convert_concentration(1, "ug/mL", "uM"), "cannot convert a mass concentration \\(ug/mL\\)")
  expect_error(convert_concentration(1, "uM", "mg/mL"), "cannot convert a mass concentration \\(mg/mL\\)")
  expect_error(convert_concentration(1, "ug/mL", "mg/mL"), "mass concentration")
  expect_error(convert_concentration(1, "furlong"), "unknown concentration unit")
  expect_error(convert_concentration(1, "nM", "furlong"), "known units are")
  expect_error(convert_concentration("1", "nM"), "numeric")
  expect_error(convert_concentration(1:3, c("nM", "uM")), "length one or the length of 'x'")
})

# The decimal rendering (15 significant digits) of a number, as a string.
.digits15 <- function(x) sprintf("%.14e", x)

# The rendering that the exact decimal result of shifting x by 10^delta has: the same digits,
# the exponent moved. An independent oracle: it does not parse a number.
.shifted_digits15 <- function(x, delta) {
  s <- .digits15(x)
  paste0(substr(s, 1L, 17L), sprintf("%+03d", as.integer(substr(s, 18L, nchar(s))) + delta))
}

# Typed values: n values with 1 to 15 significant digits spread over the magnitudes 10^lo..10^hi.
.typed_values <- function(n, lo, hi, seed) {
  set.seed(seed)
  digits <- sample(1:15, n, replace = TRUE)
  mag <- runif(n, lo, hi)
  vapply(seq_len(n), function(i) signif(10^mag[i], digits[i]), numeric(1))
}

test_that("converting nM to uM and back, and uM to nM and back, gives the original with identical()", {
  grids <- list(
    decades = 10^(-3:3),
    typed = round(seq(0.001, 1000, length.out = 2001), 3),
    half_decades = signif(10^seq(-3, 3, by = 0.5), 15),
    digits15 = signif(exp(seq(log(1e-3), log(1e3), length.out = 5000)), 15),
    digits6 = signif(exp(seq(log(1e-3), log(1e3), length.out = 5000)), 6)
  )
  for (g in names(grids)) {
    x <- grids[[g]]
    expect_identical(convert_concentration(convert_concentration(x, "nM", "uM"), "uM", "nM"), x, info = g)
    expect_identical(convert_concentration(convert_concentration(x, "uM", "nM"), "nM", "uM"), x, info = g)
    for (u in c("M", "mM", "pM", "fM")) {
      # a 15 digit value needs at least 1e-8 in both units to be in the exact range
      xu <- if (u == "M") x[x >= 0.01] else x
      expect_identical(convert_concentration(convert_concentration(xu, "uM", u), u, "uM"), xu, info = paste(g, u))
    }
  }
  # the converted value is the number a user would have typed
  expect_identical(convert_concentration(0.1, "nM", "uM"), 1e-4)
  expect_identical(convert_concentration(2.5, "nM", "uM"), 0.0025)
})

test_that("small magnitudes round trip with identical() (signif() of the result is not enough)", {
  # 1.2e-9 M: signif(1.2e-9 * 1e6, 15) is not the nearest double to 1.2e-3 and the round trip
  # was not identical; the same for 41 of the 90 values 1.0e-9 .. 9.9e-9
  expect_identical(convert_concentration(1.2e-9, "M", "uM"), 1.2e-3)
  expect_identical(convert_concentration(convert_concentration(1.2e-9, "M", "uM"), "uM", "M"), 1.2e-9)
  x <- round(seq(1e-9, 9.9e-9, by = 1e-10), 10)
  expect_identical(convert_concentration(convert_concentration(x, "M", "uM"), "uM", "M"), x)
  expect_identical(convert_concentration(convert_concentration(c(1.4e-9, 1.5e-9), "M", "uM"), "uM", "M"),
                   c(1.4e-9, 1.5e-9))
  # uM to M for typed 0.001 .. 0.01: the nearest double of the decimal result
  y <- round(seq(0.001, 0.01, by = 1e-5), 5)
  expect_identical(.digits15(convert_concentration(y, "uM", "M")), .shifted_digits15(y, -6L))
  expect_identical(convert_concentration(convert_concentration(y, "uM", "M"), "M", "uM"), y)
})

test_that("a typed value converts to its decimal result and round trips, between all molar units", {
  units <- c("M", "mM", "uM", "nM", "pM", "fM")
  exponent <- c(M = 6L, mM = 3L, uM = 0L, nM = -3L, pM = -6L, fM = -9L)
  for (from in units) {
    for (to in units) {
      shift <- exponent[[from]] - exponent[[to]]
      # up to 15 digits, the input and the result between 1e-6 and 1e20: inside the exact range
      x <- .typed_values(1500L, max(-6, -6 - shift), 20 - max(shift, 0), seed = 20261210L + shift)
      out <- convert_concentration(x, from, to)
      expect_identical(.digits15(out), .shifted_digits15(x, shift), info = paste(from, to))
      expect_identical(convert_concentration(out, to, from), x, info = paste(from, to))
    }
  }
})

test_that("a value with few digits reaches small magnitudes", {
  x <- c(1.2e-12, 3e-14, 5.5e-13)
  expect_identical(convert_concentration(convert_concentration(x, "M", "fM"), "fM", "M"), x)
  expect_identical(.digits15(convert_concentration(x, "M", "pM")), .shifted_digits15(x, 12L))
})

test_that("a negative value, zero and non-finite values convert without changing the sign", {
  expect_identical(convert_concentration(c(-1.2e-9, 0, NA, -Inf, NaN), "M", "uM"), c(-1.2e-3, 0, NA, -Inf, NaN))
  expect_identical(convert_concentration(-2.5, "nM", "uM"), -0.0025)
})

test_that("a value that is not a typed decimal is converted by one multiplication or division", {
  # a computed dilution series has more than 15 digits: it is not promised to round trip
  # identically, only to stay within a few units in the last place
  x <- 10 / 3^(0:8)
  for (u in c("M", "mM", "nM", "pM", "fM")) {
    expect_equal(convert_concentration(convert_concentration(x, "uM", u), u, "uM"), x,
                 tolerance = 4 * .Machine$double.eps, info = u)
  }
  x <- 10^0.1
  expect_identical(convert_concentration(x, "uM", "nM"), x * 1000)
  expect_identical(convert_concentration(x, "nM", "uM"), x / 1000)
})

test_that("a typed value beyond the exact range falls back to one multiplication or division", {
  # a 15 digit value of 1e-12 uM, converted to M, has the last digit of the value at 1e-26
  x <- 1.23456789012345e-12
  expect_identical(convert_concentration(x, "uM", "M"), x / 1e6)
  expect_equal(convert_concentration(x, "uM", "M"), 1.23456789012345e-18, tolerance = 4 * .Machine$double.eps)
})

test_that("set_drug_units and get_drug_units round trip for a single-agent object", {
  .reset_units_warning()
  se <- .units_single_se()
  drugs <- unique(as.character(SummarizedExperiment::rowData(se)$Gnumber))
  units <- stats::setNames(rep(c("nM", "uM", "mg/mL", "\u00b5M", "mM"), length.out = length(drugs)), drugs)
  expect_no_warning(se2 <- set_drug_units(se, units))
  expect_no_warning(out <- get_drug_units(se2))

  expect_true(data.table::is.data.table(out))
  expect_identical(colnames(out), c("drug", "unit", "unit_source", "converted_from"))
  expect_true(all(vapply(out, is.character, logical(1))))
  expect_setequal(out$drug, drugs)
  expect_identical(out$unit, unname(normalize_unit(units[out$drug])))
  expect_identical(out$unit_source, rep("declared", length(drugs)))
  expect_true(all(is.na(out$converted_from)))
  expect_identical(length(unique(out$unit)), 4L)

  # the stored record has the contract's layout
  rec <- .units_record(se2)
  expect_identical(names(rec), c("schema_version", "units"))
  expect_identical(rec$schema_version, 1L)
  expect_setequal(names(rec$units), drugs)
  expect_identical(names(rec$units[[1L]]), c("unit", "source", "converted_from"))
  expect_null(rec$units[[1L]]$converted_from)

  # the object is otherwise untouched
  S4Vectors::metadata(se2)[["drug_units"]] <- NULL
  expect_identical(se2, se)
})

test_that("set_drug_units and get_drug_units round trip for a combination with a unit per drug", {
  .reset_units_warning()
  se <- .units_combo_se()
  rd <- SummarizedExperiment::rowData(se)
  drugs1 <- unique(as.character(rd$Gnumber))
  drugs2 <- unique(as.character(rd$Gnumber_2))
  expect_gt(length(drugs2), 1L)
  units <- c(
    stats::setNames(rep(c("nM", "uM"), length.out = length(drugs1)), drugs1),
    stats::setNames(rep(c("mM", "pM"), length.out = length(drugs2)), drugs2)
  )
  se2 <- set_drug_units(se, units)
  expect_no_warning(out <- get_drug_units(se2))
  expect_setequal(out$drug, c(drugs1, drugs2))
  expect_identical(out$unit[match(names(units), out$drug)], unname(units))
  # the partner drugs are listed after the drugs of the first slot
  expect_identical(out$drug, c(drugs1, drugs2))
  expect_identical(get_drug_units(se2, drugs2)$unit, unname(units[drugs2]))
  expect_identical(get_drug_units(se2, rev(drugs2))$drug, drugs2)
})

test_that("the drugs of a third slot are listed and the untreated tag is not", {
  .reset_units_warning()
  se <- get_synthetic_data("finalMAE_combo_triple")[["combination"]]
  rd <- SummarizedExperiment::rowData(se)
  expect_true("vehicle" %in% rd$Gnumber_3)
  expected <- unique(c(rd$Gnumber, rd$Gnumber_2, rd$Gnumber_3))
  expected <- expected[!expected %in% "vehicle"]
  expect_warning(out <- get_drug_units(se), class = "gDR_units_legacy_assumed")
  expect_identical(out$drug, expected)
  expect_false("vehicle" %in% out$drug)
  expect_true(any(rd$Gnumber_3 %in% out$drug))

  # a drug that is only ever the third drug is listed, and gets its own unit
  rd$Gnumber_3[which(rd$Gnumber_3 == "G00010")[[1L]]] <- "G99999"
  SummarizedExperiment::rowData(se) <- rd
  se <- set_drug_units(se, c(G99999 = "pM", G00010 = "mM"))
  out <- suppressWarnings(get_drug_units(se))
  expect_true("G99999" %in% out$drug)
  expect_identical(out[drug == "G99999", unit], "pM")
  expect_identical(out[drug == "G00010", unit], "mM")
  expect_identical(out$drug, unique(c(rd$Gnumber, rd$Gnumber_2, rd$Gnumber_3[rd$Gnumber_3 != "vehicle"])))
})

test_that("a missing and an empty drug value are not drugs", {
  .reset_units_warning()
  se <- .units_single_se()
  rd <- SummarizedExperiment::rowData(se)
  rd$Gnumber[c(1L, 2L)] <- c(NA, "")
  SummarizedExperiment::rowData(se) <- rd
  out <- suppressWarnings(get_drug_units(se))
  expect_false(any(is.na(out$drug) | out$drug == ""))
  expect_identical(NROW(out), length(unique(rd$Gnumber)) - 2L)
})

test_that("set_drug_units keeps the units of the other drugs and replaces the named ones", {
  .reset_units_warning()
  se <- .units_single_se()
  se <- set_drug_units(se, c(G00002 = "nM", G00003 = "mM"))
  expect_no_warning(se <- set_drug_units(se, c(G00003 = "pM", G00004 = "fM"), source = "read"))
  out <- suppressWarnings(get_drug_units(se, c("G00002", "G00003", "G00004")))
  expect_identical(out$drug, c("G00002", "G00003", "G00004"))
  expect_identical(out$unit, c("nM", "pM", "fM"))
  expect_identical(out$unit_source, c("declared", "read", "read"))
})

test_that("a drug without an entry reads as assumed uM, with a warning once per session", {
  .reset_units_warning()
  se <- set_drug_units(.units_single_se(), c(G00002 = "nM"))
  expect_warning(out <- get_drug_units(se), "has no entry for some of its drugs", class = "gDR_units_assumed")
  expect_identical(out[drug == "G00002", unit], "nM")
  rest <- out[drug != "G00002"]
  expect_identical(unique(rest$unit), "uM")
  expect_identical(unique(rest$unit_source), "assumed")
  expect_no_warning(get_drug_units(se))
})

test_that("a legacy object reads as assumed uM, with exactly one warning per session", {
  .reset_units_warning()
  se <- .units_single_se()
  expect_null(.units_record(se))
  drugs <- unique(as.character(SummarizedExperiment::rowData(se)$Gnumber))

  warnings <- list()
  out <- withCallingHandlers(
    get_drug_units(se),
    warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  expect_length(warnings, 1L)
  expect_s3_class(warnings[[1L]], "gDR_units_legacy_assumed")
  expect_s3_class(warnings[[1L]], "gDR_units_assumed")
  msg <- conditionMessage(warnings[[1L]])
  expect_match(msg, "no concentration-unit record", fixed = TRUE)
  expect_match(msg, "read as uM", fixed = TRUE)
  expect_match(msg, "set_drug_units()", fixed = TRUE)
  expect_match(msg, "once per R session", fixed = TRUE)
  expect_match(msg, "'G00002'", fixed = TRUE)

  expect_identical(out$drug, drugs)
  expect_identical(out$unit, rep("uM", length(drugs)))
  expect_identical(out$unit_source, rep("assumed", length(drugs)))
  expect_true(all(is.na(out$converted_from)))

  # once per session: not for the same object, not for another one
  expect_no_warning(get_drug_units(se))
  expect_no_warning(get_drug_units(.units_combo_se()))
  # and nothing was written to the object
  expect_null(.units_record(se))

  .reset_units_warning()
  expect_warning(get_drug_units(se), class = "gDR_units_legacy_assumed")
})

test_that("the legacy warning names at most 10 drugs", {
  .reset_units_warning()
  se <- get_synthetic_data("finalMAE_medium")[["single-agent"]]
  n <- length(unique(SummarizedExperiment::rowData(se)$Gnumber))
  expect_gt(n, 10L)
  msg <- tryCatch(get_drug_units(se), warning = conditionMessage)
  expect_match(msg, sprintf("and %d more", n - 10L), fixed = TRUE)
  expect_equal(lengths(regmatches(msg, gregexpr("'G[0-9]+'", msg))), 10L)
  expect_identical(.format_drugs(c("a", "b")), "'a', 'b'")
  expect_identical(.format_drugs(letters[1:11]), paste0(toString(sprintf("'%s'", letters[1:10])), " and 1 more"))
})

test_that("the golden objects read as assumed uM with one warning", {
  files <- list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$")
  expect_gte(length(files), 13L)
  for (f in files) {
    mae <- get_synthetic_data(f)
    .reset_units_warning()
    first <- TRUE
    for (se in unname(as.list(MultiAssayExperiment::experiments(mae)))) {
      warnings <- list()
      out <- withCallingHandlers(
        get_drug_units(se),
        warning = function(w) {
          warnings[[length(warnings) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      )
      # one warning in all: for the first experiment, none for the others
      expect_length(warnings, as.integer(first))
      if (first) {
        expect_s3_class(warnings[[1L]], "gDR_units_assumed")
      }
      first <- FALSE
      expect_gt(NROW(out), 0L)
      expect_true(all(out$unit == "uM"), info = f)
      expect_true(all(out$unit_source == "assumed"), info = f)
    }
  }
})

test_that("the legacy fallback does not touch the session identifiers", {
  .reset_units_warning()
  se <- .guard_se()
  expect_session_unchanged(suppressWarnings(get_drug_units(se)))
  se_custom <- .guard_se_custom()
  .reset_units_warning()
  out <- expect_session_unchanged(suppressWarnings(get_drug_units(se_custom)))
  expect_identical(unique(out$unit_source), "assumed")
  expect_session_unchanged(set_drug_units(se, c(G00002 = "nM")))
})

test_that("subsetting keeps the whole record, and the getter lists the drugs that are left", {
  .reset_units_warning()
  se <- .units_single_se()
  drugs <- unique(as.character(SummarizedExperiment::rowData(se)$Gnumber))
  expect_length(drugs, 10L)
  se <- set_drug_units(se, stats::setNames(rep(c("nM", "uM"), 5L), drugs))
  sub <- se[1:2, ]
  expect_identical(.units_record(sub), .units_record(se))
  expect_length(.units_record(sub)$units, 10L)

  expect_no_warning(out <- get_drug_units(sub))
  expect_identical(NROW(out), 2L)
  expect_identical(out$drug, unique(as.character(SummarizedExperiment::rowData(sub)$Gnumber)))
  expect_identical(out, get_drug_units(se)[match(out$drug, drug)])
  # a drug that was subsetted away is not in the object
  gone <- setdiff(drugs, out$drug)[[1L]]
  expect_error(get_drug_units(sub, gone), "not in the object")
  expect_error(get_drug_units(sub, c(out$drug[[1L]], "G99999")), "'G99999'")
})

test_that("the record survives standardize_se() and standardize_mae()", {
  .reset_units_warning()
  local_identifiers(get_env_identifiers(simplify = FALSE))
  mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  mae[[1L]] <- set_drug_units(mae[[1L]], c(G00004 = "nM", G00005 = "mM", G00006 = "uM", G00021 = "pM", G00026 = "M"))
  mae[[2L]] <- set_drug_units(mae[[2L]], c(G00004 = "nM", G00005 = "mM", G00006 = "uM", G00021 = "pM",
                                           G00026 = "ug/mL"))
  records <- lapply(MultiAssayExperiment::experiments(mae), .units_record)
  expect_no_warning(before <- lapply(MultiAssayExperiment::experiments(mae), get_drug_units))
  units_of <- function(x) lapply(MultiAssayExperiment::experiments(x), get_drug_units)

  # default identifiers: nothing to rename
  std <- suppressWarnings(standardize_mae(mae))
  expect_identical(lapply(MultiAssayExperiment::experiments(std), .units_record), records)
  expect_identical(units_of(std), before)

  # a renamed drug column: the record is keyed by the value of the drug, not by the column
  ren <- mae
  for (i in seq_along(MultiAssayExperiment::experiments(ren))) {
    ren[[i]]@metadata$identifiers$drug <- "druuug"
    SummarizedExperiment::rowData(ren[[i]]) <- rename_DFrame(SummarizedExperiment::rowData(ren[[i]]),
                                                             c("Gnumber" = "druuug"))
  }
  expect_false("Gnumber" %in% colnames(SummarizedExperiment::rowData(ren[[1L]])))
  expect_identical(units_of(ren), before)
  ren_std <- purrr::quietly(standardize_mae)(ren)$result
  expect_true("Gnumber" %in% colnames(SummarizedExperiment::rowData(ren_std[[1L]])))
  expect_identical(lapply(MultiAssayExperiment::experiments(ren_std), .units_record), records)
  expect_identical(units_of(ren_std), before)

  # and the other way, from the defaults to the identifiers of the object
  expect_identical(.units_record(suppressWarnings(standardize_se(ren[[1L]], use_default = FALSE))), records[[1L]])
  expect_identical(.units_record(suppressWarnings(standardize_se(ren[[1L]]))), records[[1L]])
})

test_that("a record survives a save and a load", {
  .reset_units_warning()
  se <- .units_combo_se()
  se <- set_drug_units(se, c(G00004 = "nM"), source = "read")
  se <- set_drug_units(se, c(G00005 = "uM"), source = "converted", converted_from = "nM")
  se <- set_drug_units(se, c(G00006 = "uM"), source = "assumed")
  f <- tempfile(fileext = ".qs2")
  on.exit(unlink(f), add = TRUE)
  qs2::qs_save(se, f)
  se_back <- qs2::qs_read(f)
  expect_identical(.units_record(se_back), .units_record(se))
  out <- suppressWarnings(get_drug_units(se_back))
  expect_identical(out[drug == "G00004", unit_source], "read")
  expect_identical(out[drug == "G00005", c(unit, unit_source, converted_from)], c("uM", "converted", "nM"))
  expect_identical(out[drug == "G00006", c(unit, unit_source)], c("uM", "assumed"))
})

test_that("a record of a newer schema is refused, and not overwritten", {
  .reset_units_warning()
  se <- .units_single_se()
  future <- list(schema_version = 2L, units = list(G00002 = .units_entry("nM")))
  se2 <- .units_with_record(se, future)
  expect_error(get_drug_units(se2), "schema_version 2")
  expect_error(get_drug_units(se2), "update gDRutils")
  expect_error(set_drug_units(se2, c(G00003 = "nM")), "update gDRutils")
  expect_identical(.units_record(se2), future)
  # a version of 1.5 is not a version
  se3 <- .units_with_record(se, list(schema_version = 1.5, units = list()))
  expect_error(get_drug_units(se3), "malformed")
  # the double 2 is as good as the integer 2
  expect_error(get_drug_units(.units_with_record(se, list(schema_version = 2, units = list()))), "update gDRutils")
})

test_that("unknown fields of a record are ignored", {
  .reset_units_warning()
  se <- .units_single_se()
  entry <- c(.units_entry("nM"), list(precision = "high", note = "x"))
  record <- list(schema_version = 1L, units = list(G00002 = entry, G00003 = .units_entry("mM")),
                 created_by = "a future writer", extra = list(a = 1))
  se2 <- .units_with_record(se, record)
  out <- suppressWarnings(get_drug_units(se2, c("G00002", "G00003")))
  expect_identical(out$unit, c("nM", "mM"))
  expect_identical(out$unit_source, c("declared", "declared"))
  # an update does not choke on them, and does not drop them
  se3 <- set_drug_units(se2, c(G00004 = "pM"))
  expect_identical(suppressWarnings(get_drug_units(se3, "G00004"))$unit, "pM")
  expect_identical(.units_record(se3)$created_by, "a future writer")
  expect_identical(.units_record(se3)$extra, list(a = 1))
  expect_identical(.units_record(se3)$units$G00002, entry)
  # an entry that is named is replaced as a whole
  se4 <- set_drug_units(se2, c(G00002 = "mM"))
  expect_identical(.units_record(se4)$units$G00002, .units_entry("mM"))
})

test_that("a record that is malformed is refused with a message that says what is wrong", {
  se <- .units_single_se()
  bad <- list(
    "not a list" = "uM",
    "no version" = list(units = list(G00002 = .units_entry())),
    "units not named" = list(schema_version = 1L, units = list(.units_entry())),
    "no unit" = list(schema_version = 1L, units = list(G00002 = list(source = "declared"))),
    "unknown unit" = list(schema_version = 1L, units = list(G00002 = .units_entry("furlong"))),
    "unknown source" = list(schema_version = 1L, units = list(G00002 = .units_entry("nM", "guessed")))
  )
  for (nm in names(bad)) {
    se2 <- .units_with_record(se, bad[[nm]])
    expect_error(get_drug_units(se2), "malformed|unknown concentration unit", info = nm)
  }
  expect_error(get_drug_units(.units_with_record(se, bad[["unknown source"]])), "G00002")
})

test_that("a record with a spelling that is not canonical is read as the canonical unit", {
  .reset_units_warning()
  record <- list(schema_version = 1L, units = list(G00002 = .units_entry("\u00b5M")))
  se <- .units_with_record(.units_single_se(), record)
  expect_identical(suppressWarnings(get_drug_units(se, "G00002"))$unit, "uM")
})

test_that("a record with no drugs has no entry for any drug", {
  .reset_units_warning()
  se <- .units_with_record(.units_single_se(), list(schema_version = 1L, units = list()))
  expect_warning(out <- get_drug_units(se), "has no entry for some of its drugs")
  expect_true(all(out$unit_source == "assumed"))
})

test_that("set_drug_units accepts a data.table and a named vector, and stores the canonical unit", {
  .reset_units_warning()
  se <- .units_single_se()
  dt <- data.table::data.table(drug = c("G00002", "G00003"), unit = c("\u00b5M", "NM"))
  se2 <- set_drug_units(se, dt)
  expect_identical(.units_record(se2)$units$G00002$unit, "uM")
  expect_identical(.units_record(se2)$units$G00003$unit, "nM")
  se3 <- set_drug_units(se, c(G00002 = "\u00b5M", G00003 = "NM"))
  expect_identical(.units_record(se3), .units_record(se2))

  # the table the getter returns can be given back
  se4 <- set_drug_units(se, get_drug_units(se2, c("G00002", "G00003")))
  expect_identical(.units_record(se4), .units_record(se2))
  conv <- set_drug_units(se, c(G00002 = "uM"), source = "converted", converted_from = "\u00b5M")
  conv_dt <- get_drug_units(conv, "G00002")
  expect_identical(conv_dt$converted_from, "uM")
  expect_identical(.units_record(set_drug_units(se, conv_dt))$units$G00002$source, "converted")
})

test_that("set_drug_units takes a source and a converted_from per drug or for all", {
  se <- .units_single_se()
  se2 <- set_drug_units(se, c(G00002 = "uM", G00003 = "uM", G00004 = "nM"),
                        source = c("converted", "converted", "declared"),
                        converted_from = c("nM", "mM", NA))
  out <- get_drug_units(se2, c("G00002", "G00003", "G00004"))
  expect_identical(out$unit_source, c("converted", "converted", "declared"))
  expect_identical(out$converted_from, c("nM", "mM", NA))
  expect_null(.units_record(se2)$units$G00004$converted_from)

  se3 <- set_drug_units(se, c(G00002 = "uM", G00003 = "uM"), source = "converted", converted_from = "nM")
  expect_identical(get_drug_units(se3, c("G00002", "G00003"))$converted_from, c("nM", "nM"))
  for (s in c("declared", "read", "assumed")) {
    expect_identical(get_drug_units(set_drug_units(se, c(G00002 = "uM"), source = s), "G00002")$unit_source, s)
  }
})

test_that("set_drug_units refuses what it cannot store", {
  se <- .units_single_se()
  expect_error(set_drug_units(se, c(G00002 = "furlong")), "unknown concentration unit")
  expect_error(set_drug_units(se, c(G00002 = NA_character_)), "unknown concentration unit: NA")
  expect_error(set_drug_units(se, c(G00002 = "nM"), source = "guessed"), "unknown source: 'guessed'")
  expect_error(set_drug_units(se, c(G00002 = "nM"), source = NA_character_), "source")
  expect_error(set_drug_units(se, c(G00002 = "nM", G00003 = "nM"), source = rep("read", 3L)), "one value per drug")
  expect_error(set_drug_units(se, c(G00002 = "uM"), source = "converted"), "'converted_from' is required")
  expect_error(set_drug_units(se, c(G00002 = "nM"), converted_from = "uM"), "only allowed for the source 'converted'")
  expect_error(set_drug_units(se, c(G00002 = "uM"), source = "converted", converted_from = "furlong"),
               "unknown concentration unit")
  expect_error(set_drug_units(se, c("nM", "uM")), "named by drug identifier")
  expect_error(set_drug_units(se, c(G00002 = "nM", G00002 = "uM")), "unique, duplicated: 'G00002'")
  expect_error(set_drug_units(se, c(G00002 = "nM", "uM")), "named by drug identifier")
  expect_error(set_drug_units(se, character(0)), "empty")
  expect_error(set_drug_units(se, list(G00002 = "nM")), "named character vector")
  expect_error(set_drug_units(se, data.table::data.table(drug = "G00002")), "columns 'drug' and 'unit'")
  expect_error(set_drug_units(se, data.table::data.table(drug = c("G00002", NA), unit = "nM")), "missing or empty")
  expect_error(set_drug_units(se, data.table::data.table(drug = "G00002", unit = "nM", unit_source = "read"),
                              source = "declared"), "do not give 'source'")
  expect_error(set_drug_units(se, data.table::data.table(drug = "G00002", unit = "nM", converted_from = NA_character_),
                              converted_from = NULL), "do not give 'converted_from'")
  expect_error(set_drug_units(NULL, c(G00002 = "nM")), "SummarizedExperiment")
  expect_error(get_drug_units(NULL), "SummarizedExperiment")
  # a failed call leaves the object as it was
  expect_null(.units_record(se))
})

test_that("an assumed unit is recorded as assumed, never as declared", {
  se <- set_drug_units(.units_single_se(), c(G00002 = "uM"), source = "assumed")
  expect_identical(get_drug_units(se, "G00002")$unit_source, "assumed")
  expect_identical(.units_record(se)$units$G00002$source, "assumed")
  # a read of an object without a record does not write one
  .reset_units_warning()
  se0 <- .units_single_se()
  suppressWarnings(get_drug_units(se0))
  expect_null(.units_record(se0))
})

test_that("the unit table, the factors and the spellings agree", {
  expect_identical(.UNIT_TABLE$unit, c("M", "mM", "uM", "nM", "pM", "fM", "g/mL", "mg/mL", "ug/mL", "ng/mL", "pg/mL"))
  # the factor of each molar unit is its exponent
  molar <- .UNIT_TABLE[.UNIT_TABLE$family == "molar", ]
  expect_equal(unname(.UNIT_FACTORS_TO_UM[molar$unit]), 10^molar$exponent)
  # every spelling leads to a canonical unit, and a canonical unit leads to itself
  expect_true(all(c(.UNIT_ALIASES_EXACT, .UNIT_ALIASES_LOWER) %in% .UNIT_TABLE$unit))
  expect_identical(normalize_unit(.UNIT_TABLE$unit), .UNIT_TABLE$unit)
  expect_identical(.UNIT_SOURCES, c("declared", "read", "converted", "assumed"))
  # the powers of ten are the exact ones, and reach the largest step between two molar units
  expect_identical(.POWERS_OF_TEN, as.numeric(paste0("1e", 0:22)))
  expect_lte(diff(range(molar$exponent)), length(.POWERS_OF_TEN) - 1L)
})

test_that("the default concentration unit is a canonical unit that the readers and the converter use", {
  default <- get_default_concentration_unit()
  expect_identical(default, "uM")
  expect_identical(normalize_unit(default), default)
  expect_identical(unit_family(default), "molar")
  # convert_concentration() converts to it when it is not told
  expect_identical(convert_concentration(c(1, 250), "nM"), convert_concentration(c(1, 250), "nM", default))
  expect_identical(formals(convert_concentration)$to, quote(get_default_concentration_unit()))

  # get_drug_units() assumes it, and says so in the warning
  .reset_units_warning()
  se <- .units_single_se()
  expect_warning(out <- get_drug_units(se), paste0("read as ", default), fixed = TRUE)
  expect_true(all(out$unit == default))
  expect_true(all(out$unit_source == "assumed"))

  # all of them follow the one default
  testthat::local_mocked_bindings(get_default_concentration_unit = function() "nM", .package = "gDRutils")
  .reset_units_warning()
  expect_warning(out <- get_drug_units(se), "read as nM", fixed = TRUE)
  expect_true(all(out$unit == "nM"))
  expect_identical(convert_concentration(c(1, 250), "uM"), c(1000, 250000))
})

test_that("the merge report assumes the default unit", {
  testthat::local_mocked_bindings(get_default_concentration_unit = function() "nM", .package = "gDRutils")
  se <- .units_single_se()
  drugs <- unique(as.character(SummarizedExperiment::rowData(se)$Gnumber))[1:3]
  other <- set_drug_units(se, stats::setNames(rep("nM", 3L), drugs))
  report <- merge_compatibility(list(a = se, b = other))
  expect_true(any(grepl("assumed to be nM", report$issues$detail, fixed = TRUE)))
  expect_false(any(grepl("assumed to be uM", report$issues$detail, fixed = TRUE)))
})

test_that("format_unit shows a unit with one form of the micro sign", {
  micro <- "\u00b5"
  expect_identical(
    format_unit(c("uM", "nM", "M", "mM", "pM", "fM")),
    c(paste0(micro, "M"), "nM", "M", "mM", "pM", "fM")
  )
  expect_identical(
    format_unit(c("ug/mL", "mg/mL", "g/mL", "ng/mL", "pg/mL")),
    c(paste0(micro, "g/mL"), "mg/mL", "g/mL", "ng/mL", "pg/mL")
  )
  # every spelling of the micromolar gives the same text, with the micro sign U+00B5
  shown <- format_unit(c("uM", "UM", "um", "\u00b5M", "\u03bcM", "microM", "micromolar", "umol/L"))
  expect_identical(unique(shown), paste0(micro, "M"))
  expect_identical(utf8ToInt(shown[[1L]])[[1L]], 181L)
  # the spellings of the other units are read as normalize_unit() reads them
  expect_identical(format_unit(c("NM", "nanoM", "mg/ml", "UG/ML")), c("nM", "nM", "mg/mL", paste0(micro, "g/mL")))
  # only the canonical units that start with u have the micro sign: the others are not rewritten
  all_units <- .UNIT_TABLE$unit
  starts_u <- startsWith(all_units, "u")
  expect_identical(all_units[starts_u], c("uM", "ug/mL"))
  expect_identical(format_unit(all_units)[!starts_u], all_units[!starts_u])
  expect_false(any(startsWith(format_unit(all_units), "u")))
  expect_identical(format_unit(all_units), ifelse(starts_u, paste0(micro, substring(all_units, 2L)), all_units))
})

test_that("format_unit keeps the length, the missing values and the type", {
  micro <- "\u00b5"
  expect_identical(format_unit(character(0)), character(0))
  expect_identical(format_unit(c("uM", NA, "nM")), c(paste0(micro, "M"), NA, "nM"))
  expect_identical(format_unit(NA_character_), NA_character_)
  expect_identical(format_unit(factor(c("nM", "uM", "nM"))), c("nM", paste0(micro, "M"), "nM"))
  expect_identical(format_unit(c(a = "uM", b = "nM")), c(paste0(micro, "M"), "nM"))
  expect_identical(format_unit(rep("uM", 3L)), rep(paste0(micro, "M"), 3L))
  expect_type(format_unit("uM"), "character")
})

test_that("format_unit refuses what is not a unit", {
  expect_error(format_unit("furlong"), "unknown concentration unit")
  expect_error(format_unit(c("uM", "furlong")), "'furlong'")
  expect_error(format_unit(1), "character")
  expect_error(format_unit(NULL))
  expect_error(format_unit("uM", plotmath = NA))
  expect_error(format_unit("uM", plotmath = "yes"))
})

test_that("format_unit gives plotmath expressions with the symbol mu for the prefix", {
  out <- format_unit(c("uM", "nM", "ug/mL"), plotmath = TRUE)
  expect_type(out, "expression")
  expect_length(out, 3L)
  expect_identical(out[[1L]], quote(mu * "M"))
  expect_identical(out[[2L]], "nM")
  expect_identical(out[[3L]], quote(mu * "g/mL"))
  # an expression of a unit is a valid element of a label
  label <- bquote(Concentration ~ "[" * .(out[[1L]]) * "]")
  expect_identical(deparse(label), "Concentration ~ \"[\" * (mu * \"M\") * \"]\"")
  expect_length(format_unit(character(0), plotmath = TRUE), 0L)
  expect_type(format_unit(character(0), plotmath = TRUE), "expression")
  # the rest of the unit is a string, so that a slash is not read as a division
  expect_false(any(all.names(out[[3L]]) == "/"))
  na <- format_unit(c("uM", NA), plotmath = TRUE)
  expect_length(na, 2L)
  expect_true(is.na(na[[2L]]))
})
