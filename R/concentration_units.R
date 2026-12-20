# Concentration units: the unit table, the spelling table, the conversion helpers and the
# record that stores the unit of each drug in the metadata of a SummarizedExperiment.
#
# The record is metadata(se)$drug_units (schema_version 1): a list of
#   schema_version  1L
#   units           a list named by drug id; each entry is a list of
#                     unit            canonical unit, a string
#                     source          one of declared, read, converted, assumed
#                     converted_from  the unit before a conversion, or NULL
#
# The key is the VALUE of the drug identifier (for example the G-number) of any drug slot
# (drug, drug2, drug3). It is not a slot, not a column and not an identifier role.
#
# Reading follows the discipline of the other stored records: a record with a higher
# schema_version is refused (update gDRutils), unknown fields are ignored. An object without a
# record is a legacy object: every drug reads as uM, assumed, with one warning per R session.
# The fallback does not go through the identifier machinery (which completes missing keys
# silently): an assumption must be visible.

###############
# Unit table
###############

.UNITS_SCHEMA_VERSION <- 1L

# The unit that is assumed for a drug without a recorded unit, and the unit that
# convert_concentration() converts to when it is not told. Read it through
# get_default_concentration_unit(), not by typing it.
.DEFAULT_CONCENTRATION_UNIT <- "uM"

# Canonical units, in the order they are listed in messages. `exponent` is the power of ten
# that takes the unit to uM (molar units only). Mass concentrations have no conversion.
.UNIT_TABLE <- data.frame(
  unit = c("M", "mM", "uM", "nM", "pM", "fM", "g/mL", "mg/mL", "ug/mL", "ng/mL", "pg/mL"),
  family = c(rep("molar", 6L), rep("mass", 5L)),
  exponent = c(6L, 3L, 0L, -3L, -6L, -9L, rep(NA_integer_, 5L)),
  stringsAsFactors = FALSE
)

# 10^0 to 10^22 as literals: every one of them is exactly representable as a double (10^22 is
# the largest power of ten that is), and the same on every platform. The largest step between
# two molar units, M to fM, is 15.
.POWERS_OF_TEN <- c(
  1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11,
  1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22
)
.MAX_EXACT_POWER <- length(.POWERS_OF_TEN) - 1L

# Factors to uM, as the contract states them (kept as literals; conversion uses the exponents).
.UNIT_FACTORS_TO_UM <- c(M = 1e6, mM = 1e3, uM = 1, nM = 1e-3, pM = 1e-6, fM = 1e-9)

# The sources a unit can have.
.UNIT_SOURCES <- c("declared", "read", "converted", "assumed")

# Spellings. The first table is matched exactly (case matters: mM is not MM, and M is not m).
# The second is matched on the lower-cased input, for spellings in which case carries no
# meaning. "mm", "MM" and "m" are deliberately absent: millimolar, millimetre and metre cannot
# be told apart by case. The micro sign (U+00B5) and the Greek small letter mu (U+03BC) are
# replaced by "u" before either table is used.
.UNIT_ALIASES_EXACT <- c(
  M = "M", mM = "mM", uM = "uM", nM = "nM", pM = "pM", fM = "fM",
  "g/mL" = "g/mL", "mg/mL" = "mg/mL", "ug/mL" = "ug/mL", "ng/mL" = "ng/mL", "pg/mL" = "pg/mL"
)

.UNIT_ALIASES_LOWER <- c(
  um = "uM", nm = "nM", pm = "pM", fm = "fM",
  microm = "uM", micromolar = "uM", "umol/l" = "uM",
  nanom = "nM", nanomolar = "nM", "nmol/l" = "nM",
  picom = "pM", picomolar = "pM", "pmol/l" = "pM",
  femtom = "fM", femtomolar = "fM", "fmol/l" = "fM",
  millim = "mM", millimolar = "mM", "mmol/l" = "mM",
  molar = "M", "mol/l" = "M",
  "g/ml" = "g/mL", "mg/ml" = "mg/mL", "ug/ml" = "ug/mL", "ng/ml" = "ng/mL", "pg/ml" = "pg/mL"
)

#' Concentration units
#'
#' Helpers for the unit of a drug concentration: the spelling table, the family of a unit and
#' the conversion between molar units.
#'
#' The units that gDRutils knows are
#' \itemize{
#'   \item molar: \code{M}, \code{mM}, \code{uM}, \code{nM}, \code{pM}, \code{fM}, with the factors
#'     to \code{uM} 1e6, 1e3, 1, 1e-3, 1e-6 and 1e-9;
#'   \item mass concentration: \code{g/mL}, \code{mg/mL}, \code{ug/mL}, \code{ng/mL},
#'     \code{pg/mL}. They have no factor and are never converted.
#' }
#'
#' \code{normalize_unit()} maps a spelling to the canonical unit. The micro sign (U+00B5), the
#' Greek mu (U+03BC), \code{um}, \code{UM} and \code{microM} all give \code{uM}; \code{nm},
#' \code{NM} and \code{nanoM} give \code{nM}, and so on for \code{pM} and \code{fM}; the
#' spellings \code{mol/L}, \code{mmol/L}, \code{umol/L} and the like, and \code{ml} for
#' \code{mL}, are accepted. Surrounding white space is ignored. Case matters for \code{M} and
#' \code{mM}: \code{m}, \code{mm} and \code{MM} are refused, because they could be a metre,
#' a millimetre or a millimolar. A string that is not a known spelling, an empty string and
#' \code{NA} are an error that lists the known units.
#'
#' \code{get_default_concentration_unit()} is the one default unit of the package: the unit that
#' \code{get_drug_units()} assumes for a drug with no recorded unit, and the unit that
#' \code{convert_concentration()} converts to when \code{to} is not given.
#'
#' \code{format_unit()} gives the text of a unit as it is shown on an axis, in a legend or in a
#' table: the canonical spelling with the prefix \code{u} written as the micro sign (U+00B5), so
#' that \code{uM} and \code{ug/mL} are shown with the micro sign in place of the \code{u}; every
#' other unit is shown as it is. It is the one rule of the gDR packages for the micro sign. Any
#' spelling that \code{normalize_unit()} accepts is read first, so \code{"UM"} and the Greek mu
#' give the same text, and a missing value gives a missing value. With \code{plotmath = TRUE} the
#' result is an \code{expression} vector with one element per unit, to be drawn by plotmath: the
#' prefix is the symbol \code{mu} followed by the rest of the unit as a string
#' (\code{mu * "M"}), and every other unit is a string.
#'
#' \code{convert_concentration()} converts between molar units only. A mass concentration, or
#' an unknown unit, on either side is an error. A value that a user typed (a decimal number
#' with at most 15 significant digits) is converted to the double nearest to the exact decimal
#' result, so that \code{1.2e-9} M gives the number \code{1.2e-3} uM and converting back gives
#' \code{1.2e-9} with \code{identical()}. This holds when the last significant digit of the
#' value and of the result is at a decimal place between 1e-22 and 1e22: a value with 15
#' digits needs a magnitude of at least 1e-8 in both units, a value with fewer digits reaches
#' lower. Any other value, for example one computed by a dilution series (\code{10 / 3^(0:8)}),
#' is converted by one multiplication or division by a power of ten, which can differ from the
#' original by one unit in the last place after a round trip: compare such values with a
#' tolerance.
#'
#' @param x \code{character} vector of unit spellings (\code{normalize_unit()}) or
#'   \code{numeric} vector of concentrations (\code{convert_concentration()}).
#' @param unit \code{character} vector of units (any spelling that \code{normalize_unit()} accepts).
#' @param from,to \code{character}, the unit of \code{x} and the unit to convert to; length one,
#'   or as long as \code{x}. \code{to} is \code{get_default_concentration_unit()} when it is
#'   not given.
#' @param plotmath \code{logical}, whether \code{format_unit()} returns an \code{expression}
#'   vector for plotmath instead of \code{character} text. Defaults to \code{FALSE}.
#'
#' @return
#' \code{normalize_unit()}: \code{character} vector of canonical units.
#' \code{unit_family()}: \code{character} vector, \code{"molar"} or \code{"mass"}.
#' \code{unit_to_uM_factor()}: \code{numeric} vector, the factor that takes the unit to uM,
#' \code{NA} for a mass concentration.
#' \code{convert_concentration()}: \code{numeric} vector, \code{x} in the unit \code{to}.
#' \code{get_default_concentration_unit()}: the default unit, a string.
#' \code{format_unit()}: \code{character} vector of the length of \code{unit}, or with
#' \code{plotmath = TRUE} an \code{expression} vector of that length.
#'
#' @examples
#' normalize_unit(c("\u00b5M", "UM", "nm", "mg/ml"))
#' unit_family(c("nM", "ug/mL"))
#' unit_to_uM_factor(c("nM", "mM", "ug/mL"))
#' convert_concentration(c(0.5, 10, 1000), from = "nM", to = "uM")
#' convert_concentration(c(0.5, 10), from = "uM", to = "nM")
#' get_default_concentration_unit()
#' format_unit(c("uM", "nM", "ug/mL"))
#' format_unit("uM", plotmath = TRUE)
#' label <- bquote(Concentration ~ "[" * .(format_unit("nM", plotmath = TRUE)[[1L]]) * "]")
#'
#' @keywords concentration_units
#' @name concentration_units
NULL

#' @rdname concentration_units
#' @export
normalize_unit <- function(x) {
  if (is.factor(x)) {
    x <- as.character(x)
  }
  checkmate::assert_character(x, .var.name = "unit")
  clean <- gsub("^[[:space:]\u00a0]+|[[:space:]\u00a0]+$", "", x)
  clean <- gsub("[\u00b5\u03bc]", "u", clean)
  out <- unname(.UNIT_ALIASES_EXACT[clean])
  miss <- is.na(out) & !is.na(clean)
  out[miss] <- unname(.UNIT_ALIASES_LOWER[tolower(clean[miss])])
  bad <- is.na(out)
  if (any(bad)) {
    shown <- unique(x[bad])
    shown <- ifelse(is.na(shown), "NA", sprintf("'%s'", shown))
    stop(sprintf(
      "unknown concentration unit: %s; known units are: %s",
      toString(shown), toString(.UNIT_TABLE$unit)
    ), call. = FALSE)
  }
  out
}

#' @rdname concentration_units
#' @export
unit_family <- function(unit) {
  unit <- normalize_unit(unit)
  .UNIT_TABLE$family[match(unit, .UNIT_TABLE$unit)]
}

#' @rdname concentration_units
#' @export
unit_to_uM_factor <- function(unit) {
  unit <- normalize_unit(unit)
  unname(.UNIT_FACTORS_TO_UM[unit])
}

#' @rdname concentration_units
#' @export
get_default_concentration_unit <- function() {
  .DEFAULT_CONCENTRATION_UNIT
}

# The micro sign, U+00B5: the one form of the prefix u in the text of a unit.
.MICRO_SIGN <- "\u00b5"

#' @rdname concentration_units
#' @export
format_unit <- function(unit, plotmath = FALSE) {
  if (is.factor(unit)) {
    unit <- as.character(unit)
  }
  checkmate::assert_character(unit, .var.name = "unit")
  checkmate::assert_flag(plotmath)
  shown <- rep(NA_character_, length(unit))
  known <- !is.na(unit)
  shown[known] <- normalize_unit(unit[known])
  # only the canonical units that start with u (uM, ug/mL) have the micro prefix
  micro <- !is.na(shown) & startsWith(shown, "u")
  if (!plotmath) {
    shown[micro] <- paste0(.MICRO_SIGN, substring(shown[micro], 2L))
    return(shown)
  }
  as.expression(lapply(seq_along(shown), function(i) {
    if (micro[[i]]) {
      call("*", quote(mu), substring(shown[[i]], 2L))
    } else {
      shown[[i]]
    }
  }))
}

#' @rdname concentration_units
#' @export
convert_concentration <- function(x, from, to = get_default_concentration_unit()) {
  checkmate::assert_numeric(x)
  from <- normalize_unit(from)
  to <- normalize_unit(to)
  if (!length(from) %in% c(1L, length(x)) || !length(to) %in% c(1L, length(x))) {
    stop("'from' and 'to' must have length one or the length of 'x'", call. = FALSE)
  }
  not_molar <- unique(c(from, to)[unit_family(c(from, to)) != "molar"])
  if (length(not_molar)) {
    stop(sprintf(
      "cannot convert a mass concentration (%s): only molar units (%s) are converted",
      toString(not_molar), toString(.UNIT_TABLE$unit[.UNIT_TABLE$family == "molar"])
    ), call. = FALSE)
  }

  exponent <- .UNIT_TABLE$exponent
  names(exponent) <- .UNIT_TABLE$unit
  delta <- unname(exponent[from] - exponent[to])
  # The plain conversion: one multiplication or one division by a power of ten, one rounding.
  out <- x * .POWERS_OF_TEN[pmax(delta, 0L) + 1L] / .POWERS_OF_TEN[pmax(-delta, 0L) + 1L]

  # A typed value is a decimal number with at most 15 significant digits, and so is its
  # converted value: for those, return the double nearest to the exact decimal result.
  decimal <- is.finite(x) & delta != 0L
  if (any(decimal)) {
    delta <- rep_len(delta, length(x))
    out[decimal] <- .convert_decimal(x[decimal], delta[decimal], out[decimal])
  }
  out
}

# The digits of a number, as an integer-valued double `m` without trailing zeros and the
# decimal exponent `q`, such that the number is (nearly) m * 10^q. `x` is finite.
# sprintf() is exact in the C library, so the 15 digits are the correctly rounded digits.
.decimal_digits <- function(x) {
  s <- sprintf("%.14e", abs(x))
  digits <- paste0(substr(s, 1L, 1L), substr(s, 3L, 16L))
  q <- as.integer(substr(s, 18L, nchar(s))) - 14L
  trailing <- nchar(digits) - nchar(sub("0+$", "", digits))
  trailing[digits == strrep("0", 15L)] <- 0L
  # at most 15 digits: accumulated exactly, below 2^53
  m <- as.numeric(digits) / .POWERS_OF_TEN[trailing + 1L]
  list(m = m, q = q + trailing)
}

# m * 10^e, correctly rounded: m is an integer below 2^53 and 10^|e| is exact for |e| <= 22,
# so the single multiplication or division is one IEEE operation on exact operands (the
# fast path of correctly rounded decimal conversion). NA when |e| is out of that range.
.scale_exact <- function(m, e) {
  ok <- abs(e) <= .MAX_EXACT_POWER
  ok[is.na(ok)] <- FALSE
  out <- rep(NA_real_, length(m))
  up <- ok & e >= 0L
  down <- ok & e < 0L
  out[up] <- m[up] * .POWERS_OF_TEN[e[up] + 1L]
  out[down] <- m[down] / .POWERS_OF_TEN[-e[down] + 1L]
  out
}

# Convert the finite values `x` (shifted by 10^delta) of at most 15 significant digits to the
# double nearest to the decimal result. `fallback` (the plain conversion) is returned for a
# value that is not such a decimal number, and for one that the exact path cannot decide
# (the last digit of the value or of the result is not between 1e-22 and 1e22).
.convert_decimal <- function(x, delta, fallback) {
  dd <- .decimal_digits(x)
  # x is a typed value when it is the double nearest to its own 15 digits
  typed <- .scale_exact(dd$m, dd$q)
  typed <- !is.na(typed) & typed == abs(x)
  out <- .scale_exact(dd$m, dd$q + delta)
  use <- typed & !is.na(out)
  fallback[use] <- sign(x[use]) * out[use]
  fallback
}

###############
# Stored record
###############

# State of the package for the session: has the legacy warning been given?
.units_state <- new.env(parent = emptyenv())
.units_state$legacy_warned <- FALSE

# Forget that the legacy warning was given (for tests).
#' @keywords internal
#' @noRd
.reset_units_warning <- function() {
  .units_state$legacy_warned <- FALSE
  invisible(NULL)
}

#' Store and read the concentration unit of each drug
#'
#' The unit of the concentrations of a drug is stored per drug in
#' \code{metadata(se)$drug_units}, keyed by the value of the drug identifier (for example the
#' G-number) of any drug slot: \code{drug}, \code{drug2} and \code{drug3}. The unit belongs to
#' the drug, not to a slot or a column, so it stays with the drug when a combination swaps the
#' drugs between the slots.
#'
#' The record is
#' \code{list(schema_version = 1L, units = list(<drug> = list(unit, source, converted_from)))}.
#' \code{source} says how the unit became known:
#' \describe{
#'   \item{\code{declared}}{the user gave it (per well, per drug, per plate or by argument)}
#'   \item{\code{read}}{a file states it}
#'   \item{\code{converted}}{a conversion changed it; \code{converted_from} keeps the original}
#'   \item{\code{assumed}}{nothing was given and the default unit was assumed}
#' }
#' An assumed unit is never recorded as declared.
#'
#' \code{get_drug_units()} lists the drugs that are present in the object: the distinct values
#' of the drug identifiers in the row data, without missing values and without the untreated
#' tags (for example \code{vehicle}). Subsetting an object keeps the whole record, so the
#' record can hold more drugs than the object has; the getter returns only the drugs that are
#' left. A drug that is present but has no entry in the record, and every drug of an object
#' without a record (an object stored before units existed), reads as the default unit
#' (\code{get_default_concentration_unit()}) with the source \code{assumed}, and the getter
#' warns once per R session (condition classes \code{gDR_units_legacy_assumed} and
#' \code{gDR_units_assumed}). The warning is the visible trace of the assumption; the library
#' does not refuse a missing unit.
#'
#' \code{set_drug_units()} validates every unit with \code{\link{normalize_unit}} and stores
#' the canonical spelling. The units of the drugs that are not named are kept; a named drug
#' replaces its entry. A record with a \code{schema_version} higher than this version of
#' gDRutils reads is refused (the message says to update gDRutils), and so is a write over it;
#' unknown fields of a record are ignored.
#'
#' @param se a \code{SummarizedExperiment} object.
#' @param drugs \code{NULL} (all drugs of the object) or a \code{character} vector of drug
#'   identifiers; a drug that is not in the object is an error.
#' @param units a named \code{character} vector (names are drug identifiers, values are units),
#'   or a \code{data.table} with the columns \code{drug} and \code{unit}, and optionally
#'   \code{unit_source} and \code{converted_from} (as returned by \code{get_drug_units()}).
#' @param source \code{character}, one of \code{declared}, \code{read}, \code{converted},
#'   \code{assumed}: length one, or one per drug in the order of \code{units}. Not to be given
#'   when \code{units} has a \code{unit_source} column.
#' @param converted_from \code{NULL}, or the unit the drug had before the conversion: length
#'   one, or one per drug. Required for the source \code{converted}, refused for the others.
#'
#' @return
#' \code{get_drug_units()}: a \code{data.table} with the \code{character} columns \code{drug},
#' \code{unit}, \code{unit_source} and \code{converted_from} (\code{NA} when the unit was not
#' converted), one row per drug of the object.
#' \code{set_drug_units()}: \code{se} with the record updated.
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_small.qs2")
#' se <- mae[[1]]
#' se <- set_drug_units(se, c(G00002 = "nM", G00003 = "uM"))
#' get_drug_units(se)
#'
#' @keywords concentration_units
#' @name drug_units
NULL

#' @rdname drug_units
#' @export
get_drug_units <- function(se, drugs = NULL) {
  checkmate::assert_class(se, "SummarizedExperiment")
  checkmate::assert_character(drugs, any.missing = FALSE, min.len = 1L, null.ok = TRUE)

  present <- .se_drug_ids(se)
  if (!is.null(drugs)) {
    absent <- setdiff(drugs, present)
    if (length(absent)) {
      stop(sprintf(
        "drug(s) not in the object: %s", .format_drugs(absent)
      ), call. = FALSE)
    }
    present <- intersect(present, drugs)
  }

  record <- .read_drug_units_record(se)
  out <- data.table::data.table(
    drug = present,
    unit = get_default_concentration_unit(),
    unit_source = "assumed",
    converted_from = NA_character_
  )
  stored <- present %in% names(record)
  for (i in which(stored)) {
    entry <- record[[present[[i]]]]
    data.table::set(out, i, "unit", entry$unit)
    data.table::set(out, i, "unit_source", entry$source)
    data.table::set(out, i, "converted_from", entry$converted_from)
  }
  if (any(!stored)) {
    .warn_units_assumed(present[!stored], legacy = is.null(record))
  }
  out
}

#' @rdname drug_units
#' @export
set_drug_units <- function(se, units, source = "declared", converted_from = NULL) {
  checkmate::assert_class(se, "SummarizedExperiment")
  entries <- .as_unit_entries(units, source, converted_from, missing(source), missing(converted_from))
  # Reading validates the record that is there and stops for one of a newer schema. The record
  # is then updated as it is, so that what this version does not know (the fields of an entry
  # that is not named, a field of the record) is not lost.
  value <- list(schema_version = .UNITS_SCHEMA_VERSION, units = list())
  if (!is.null(.read_drug_units_record(se))) {
    value <- S4Vectors::metadata(se)[["drug_units"]]
  }
  stored <- value[["units"]]
  if (is.null(stored)) {
    stored <- list()
  }
  for (i in seq_len(NROW(entries))) {
    stored[[entries$drug[[i]]]] <- list(
      unit = entries$unit[[i]],
      source = entries$unit_source[[i]],
      converted_from = if (is.na(entries$converted_from[[i]])) NULL else entries$converted_from[[i]]
    )
  }
  value[["units"]] <- stored
  value[["schema_version"]] <- .UNITS_SCHEMA_VERSION

  # The record is replaced on purpose: drop the old one first, as .set_SE_metadata() warns
  # when it overwrites an entry.
  S4Vectors::metadata(se)[["drug_units"]] <- NULL
  .set_SE_metadata(se, name = "drug_units", value)
}

###############
# Unit columns of a table
###############

# The concentration identifier of each drug slot of an object.
.CONC_ROLES <- c(drug = "concentration", drug2 = "concentration2", drug3 = "concentration3")

#' Columns that carry the concentration unit of each drug in a table
#'
#' \code{convert_se_assay_to_dt()} and \code{convert_mae_assay_to_dt()} with
#' \code{include_units = TRUE} state in every row the unit of the concentrations of each drug and
#' where the unit comes from, read from the same object as the values. The columns are named after
#' the concentration column of the drug slot, with the suffixes \code{_unit} and
#' \code{_unit_source}. With the default identifiers they are
#' \itemize{
#'   \item \code{Concentration_unit} and \code{Concentration_unit_source} for the first drug
#'     (the identifier role \code{concentration});
#'   \item \code{Concentration_2_unit} and \code{Concentration_2_unit_source} for the second drug
#'     (\code{concentration2});
#'   \item \code{Concentration_3_unit} and \code{Concentration_3_unit_source} for the third drug
#'     (\code{concentration3}).
#' }
#' A table has the columns of the drug slots that its object has: a single-agent table has the
#' first pair, a combination table the first two. The unit columns describe the concentration
#' of the drug, whether or not the table has the concentration column itself: the table of
#' an assay without one (for example the response metrics) states the unit of its \code{xc50}.
#'
#' The unit is the unit of the drug of the row as \code{\link{get_drug_units}} reads it from the
#' object, and the source is one of \code{declared}, \code{read}, \code{converted} and
#' \code{assumed}. A drug without a recorded unit, and every drug of an object stored before
#' units were recorded, is the default unit with the source \code{assumed}, with the warning that
#' \code{get_drug_units()} gives once per R session. The unit and its source are \code{NA} in a
#' row whose drug slot holds an untreated tag (for example \code{vehicle}), a missing value or an
#' empty string: there is no drug and no concentration.
#'
#' \code{get_unit_columns()} gives the names of the columns for the identifiers that are active:
#' those of the session, and inside \code{convert_se_assay_to_dt()} those of the object.
#'
#' @param roles \code{character}, the identifier roles of the concentrations: \code{concentration},
#'   \code{concentration2} and \code{concentration3}, by default all three.
#'
#' @return A \code{list} of two named \code{character} vectors, \code{unit} and
#' \code{unit_source}, with one column name per role, named by the role.
#'
#' @examples
#' get_unit_columns()
#' get_unit_columns("concentration2")$unit
#'
#' mae <- get_synthetic_data("finalMAE_combo_matrix_small.qs2")
#' se <- mae[["combination"]]
#' rd <- SummarizedExperiment::rowData(se)
#' drugs <- unique(c(rd$Gnumber, rd$Gnumber_2))
#' se <- set_drug_units(se, stats::setNames(rep(c("nM", "uM"), length.out = length(drugs)), drugs))
#' dt <- convert_se_assay_to_dt(se, "Averaged", include_units = TRUE)
#' cols <- get_unit_columns(c("concentration", "concentration2"))
#' unique(dt[, unlist(cols), with = FALSE])
#'
#' @seealso \code{\link{convert_se_assay_to_dt}}, \code{\link{get_drug_units}},
#'   \code{\link{format_unit}}
#' @keywords concentration_units
#' @export
get_unit_columns <- function(roles = c("concentration", "concentration2", "concentration3")) {
  checkmate::assert_character(roles, any.missing = FALSE, min.len = 1L, unique = TRUE)
  checkmate::assert_subset(roles, .CONC_ROLES)
  roles <- unname(roles)
  conc <- vapply(roles, function(role) get_env_identifiers(role), character(1L))
  list(
    unit = stats::setNames(paste0(conc, "_unit"), roles),
    unit_source = stats::setNames(paste0(conc, "_unit_source"), roles)
  )
}

# The columns of the units of the drugs of `se` added to `dt` (by reference), one pair for each
# drug slot the object has, read per row through the row id `rId`, which is the row name of `se`.
# The units are those of get_drug_units(): the drug of a row has the unit of its id, an id that is
# an untreated tag, missing or empty has none (NA). Called inside convert_se_assay_to_dt(), so
# that the concentration identifiers are the object's own.
#' @keywords internal
#' @noRd
.add_unit_columns <- function(dt, se) {
  columns <- .se_drug_columns(se)
  if (length(columns) == 0L) {
    stop(sprintf(
      "the object has no drug column in its row data (looked for %s), so the unit of a drug cannot be read",
      toString(get_env_identifiers("drug"))
    ), call. = FALSE)
  }
  units <- get_drug_units(se)
  rd <- SummarizedExperiment::rowData(se)
  # a table that was copied or reassigned on the way can have lost its room for new columns
  dt <- data.table::setalloccol(dt)
  if (NROW(dt) == 0L) {
    row_of <- integer(0)
  } else if ("rId" %in% names(dt)) {
    row_of <- match(as.character(dt[["rId"]]), rownames(se))
  } else {
    stop("the table has no 'rId' column, so the rows cannot be tied to the drugs of the object", call. = FALSE)
  }
  for (slot in names(columns)) {
    cols <- get_unit_columns(.CONC_ROLES[[slot]])
    taken <- intersect(c(cols$unit, cols$unit_source), names(dt))
    if (length(taken)) {
      stop(sprintf("the table has the column %s already, so it cannot take the unit columns",
                   toString(sprintf("'%s'", taken))), call. = FALSE)
    }
    at <- match(as.character(rd[[columns[[slot]]]]), units$drug)
    data.table::set(dt, j = cols$unit, value = units$unit[at][row_of])
    data.table::set(dt, j = cols$unit_source, value = units$unit_source[at][row_of])
  }
  dt
}

# `dt` with the unit columns when asked for, as it is otherwise.
#' @keywords internal
#' @noRd
.with_unit_columns <- function(dt, se, include_units) {
  if (include_units) {
    return(.add_unit_columns(dt, se))
  }
  dt
}

# The experiments of a MultiAssayExperiment that are stacked in one table must agree on the unit
# of a drug: the rule of the merge applies (a drug with two units is a contradiction), because
# the table has one concentration column per drug slot and its rows would carry numbers in two
# units. A unit that is only assumed in some experiments and equal in the others is not one.
#' @keywords internal
#' @noRd
.assert_experiment_units_agree <- function(ses) {
  units <- data.table::rbindlist(lapply(seq_along(ses), function(i) {
    u <- get_drug_units(ses[[i]])
    u[, `:=`(input = i, data_source = names(ses)[[i]])]
    u
  }), use.names = TRUE)
  if (NROW(units) == 0L) {
    return(invisible(NULL))
  }
  issues <- .unit_issues(units, remedy = FALSE)
  issues <- issues[issues$severity == "contradiction", ]
  if (NROW(issues)) {
    stop(sprintf(
      paste0("the experiments of the object give a drug different concentration units, ",
             "so a table cannot state one unit per drug: %s. ",
             "If a recorded unit is wrong, correct it with set_drug_units(). ",
             "Convert one experiment at a time with 'experiment_name'."),
      paste(issues$detail, collapse = "; ")
    ), call. = FALSE)
  }
  invisible(NULL)
}

###############
# Internals
###############

# The row data column that holds each drug slot (drug, drug2, drug3) of the object, named by
# the slot; a slot the row data has no column for is absent. An identifier can name several
# alternative columns: the first one the row data has.
#' @keywords internal
#' @noRd
.se_drug_columns <- function(se) {
  se_idfs <- S4Vectors::metadata(se)[["identifiers"]]
  role_column <- function(role) {
    if (identical(role, "drug")) {
      get_SE_identifiers(se, "drug")
    } else if (!is.null(se_idfs[[role]])) {
      se_idfs[[role]]
    } else {
      IDENTIFIERS_LIST[[role]]
    }
  }
  out <- character(0)
  for (role in c("drug", "drug2", "drug3")) {
    column <- intersect(role_column(role), colnames(SummarizedExperiment::rowData(se)))
    if (length(column)) out[[role]] <- column[[1L]]
  }
  out
}

# The untreated tags of the object: its own, else the default ones.
#' @keywords internal
#' @noRd
.se_untreated_tags <- function(se) {
  untreated <- S4Vectors::metadata(se)[["identifiers"]][["untreated_tag"]]
  if (is.null(untreated)) IDENTIFIERS_LIST[["untreated_tag"]] else untreated
}

# Drug identifiers present in the object: the distinct values of the drug, drug2 and drug3
# columns of the row data, in order of appearance, without NA, empty strings and untreated tags.
#' @keywords internal
#' @noRd
.se_drug_ids <- function(se) {
  rd <- SummarizedExperiment::rowData(se)
  untreated <- .se_untreated_tags(se)
  ids <- unique(as.character(unlist(
    lapply(.se_drug_columns(se), function(column) as.character(rd[[column]])), use.names = FALSE
  )))
  ids[!is.na(ids) & nzchar(ids) & !ids %in% untreated]
}

# The record of the object as a named list of entries (unit, source, converted_from), or NULL
# when the object has none. Stops for a record of a newer schema; ignores unknown fields.
#' @keywords internal
#' @noRd
.read_drug_units_record <- function(se) {
  record <- S4Vectors::metadata(se)[["drug_units"]]
  if (.is_empty_metadata(record)) {
    return(NULL)
  }
  if (!is.list(record)) {
    stop("the 'drug_units' record of the object is malformed: it is not a list", call. = FALSE)
  }
  version <- record[["schema_version"]]
  if (is.null(version) && .is_per_input_record(record)) {
    stop("the 'drug_units' record of the object is malformed: it holds one record per input, as merge_SE() ",
         "of gDRutils 1.13.16 to 1.13.19 left it, and gives no single unit for a drug; remove it with ",
         "metadata(se)$drug_units <- NULL and record the units with set_drug_units()", call. = FALSE)
  }
  if (!(is.numeric(version) && length(version) == 1L && !is.na(version) && version >= 1L &&
        version == round(version))) {
    stop("the 'drug_units' record of the object is malformed: 'schema_version' must be a positive whole number",
         call. = FALSE)
  }
  if (version > .UNITS_SCHEMA_VERSION) {
    stop(sprintf(
      paste0("the 'drug_units' record of the object has schema_version %d, this version of gDRutils ",
             "reads up to %d; update gDRutils"),
      as.integer(version), .UNITS_SCHEMA_VERSION
    ), call. = FALSE)
  }

  units <- record[["units"]]
  if (is.null(units)) {
    units <- list()
  }
  if (!is.list(units) || (length(units) && (is.null(names(units)) || any(!nzchar(names(units)))))) {
    stop("the 'drug_units' record of the object is malformed: 'units' must be a list named by drug",
         call. = FALSE)
  }
  out <- lapply(stats::setNames(names(units), names(units)), function(drug) {
    entry <- units[[drug]]
    if (!is.list(entry) || !is.character(entry[["unit"]]) || length(entry[["unit"]]) != 1L) {
      stop(sprintf("the 'drug_units' record of the object is malformed: drug '%s' has no unit", drug),
           call. = FALSE)
    }
    source <- entry[["source"]]
    if (!(is.character(source) && length(source) == 1L && source %in% .UNIT_SOURCES)) {
      stop(sprintf(
        "the 'drug_units' record of the object is malformed: the source of drug '%s' is not one of %s",
        drug, toString(.UNIT_SOURCES)
      ), call. = FALSE)
    }
    converted_from <- entry[["converted_from"]]
    list(
      unit = normalize_unit(entry[["unit"]]),
      source = source,
      converted_from = if (is.null(converted_from) || is.na(converted_from)) {
        NA_character_
      } else {
        normalize_unit(converted_from)
      }
    )
  })
  out
}

# A record as merge_SE() of gDRutils 1.13.16 to 1.13.19 left it: the records of the inputs side by
# side, named by input, each with its own schema_version (an input without a record is NULL).
#' @keywords internal
#' @noRd
.is_per_input_record <- function(record) {
  if (length(record) == 0L || is.null(names(record))) return(FALSE)
  nested <- vapply(record, function(x) is.list(x) && !is.null(x[["schema_version"]]), logical(1))
  empty <- vapply(record, is.null, logical(1))
  any(nested) && all(nested | empty)
}

# Validate the arguments of set_drug_units(); one row per drug with the columns drug, unit,
# unit_source and converted_from (NA when not converted).
#' @keywords internal
#' @noRd
.as_unit_entries <- function(units, source, converted_from, source_missing, converted_from_missing) {
  if (data.table::is.data.table(units)) {
    if (!all(c("drug", "unit") %in% colnames(units))) {
      stop("'units' must have the columns 'drug' and 'unit'", call. = FALSE)
    }
    if ("unit_source" %in% colnames(units)) {
      if (!source_missing) {
        stop("'units' has a 'unit_source' column: do not give 'source' as well", call. = FALSE)
      }
      source <- units[["unit_source"]]
    }
    if ("converted_from" %in% colnames(units)) {
      if (!converted_from_missing) {
        stop("'units' has a 'converted_from' column: do not give 'converted_from' as well", call. = FALSE)
      }
      converted_from <- units[["converted_from"]]
    }
    drug <- as.character(units[["drug"]])
    unit <- as.character(units[["unit"]])
  } else if (is.character(units) || is.factor(units)) {
    drug <- names(units)
    unit <- as.character(units)
    if (length(units) && (is.null(drug) || anyNA(drug) || any(!nzchar(drug)))) {
      stop("'units' must be named by drug identifier", call. = FALSE)
    }
  } else {
    stop("'units' must be a named character vector or a data.table with the columns 'drug' and 'unit'",
         call. = FALSE)
  }
  n <- length(unit)
  if (n == 0L) {
    stop("'units' is empty", call. = FALSE)
  }
  if (anyNA(drug) || any(!nzchar(drug))) {
    stop("drug identifiers must not be missing or empty", call. = FALSE)
  }
  if (anyDuplicated(drug)) {
    stop(sprintf("drug identifiers must be unique, duplicated: %s", .format_drugs(unique(drug[duplicated(drug)]))),
         call. = FALSE)
  }
  unit <- normalize_unit(unit)

  checkmate::assert_character(source, min.len = 1L, any.missing = FALSE, .var.name = "source")
  if (!length(source) %in% c(1L, n)) {
    stop("'source' must have length one or one value per drug", call. = FALSE)
  }
  bad_source <- setdiff(source, .UNIT_SOURCES)
  if (length(bad_source)) {
    stop(sprintf("unknown source: %s; the sources are: %s", toString(sprintf("'%s'", bad_source)),
                 toString(.UNIT_SOURCES)), call. = FALSE)
  }
  source <- rep_len(source, n)

  if (is.null(converted_from)) {
    converted_from <- rep(NA_character_, n)
  } else {
    converted_from <- as.character(converted_from)
    if (!length(converted_from) %in% c(1L, n)) {
      stop("'converted_from' must be NULL, of length one, or one value per drug", call. = FALSE)
    }
    converted_from <- rep_len(converted_from, n)
    known <- !is.na(converted_from)
    converted_from[known] <- normalize_unit(converted_from[known])
  }
  if (any(source == "converted" & is.na(converted_from))) {
    stop("'converted_from' is required for the source 'converted'", call. = FALSE)
  }
  if (any(source != "converted" & !is.na(converted_from))) {
    stop("'converted_from' is only allowed for the source 'converted'", call. = FALSE)
  }

  data.table::data.table(drug = drug, unit = unit, unit_source = source, converted_from = converted_from)
}

# At most `max` drugs, then "and n more".
#' @keywords internal
#' @noRd
.format_drugs <- function(drugs, max = 10L) {
  shown <- utils::head(drugs, max)
  out <- toString(sprintf("'%s'", shown))
  if (length(drugs) > max) {
    out <- sprintf("%s and %d more", out, length(drugs) - max)
  }
  out
}

# Warn that units are read as assumed uM; once per session.
#' @keywords internal
#' @noRd
.warn_units_assumed <- function(drugs, legacy) {
  if (isTRUE(.units_state$legacy_warned)) {
    return(invisible(FALSE))
  }
  .units_state$legacy_warned <- TRUE
  what <- if (legacy) {
    "the object has no concentration-unit record (it was stored before units were recorded)"
  } else {
    "the concentration-unit record of the object has no entry for some of its drugs"
  }
  msg <- sprintf(
    paste0("%s: the concentrations of %s are read as %s (assumed, not declared). ",
           "Give the unit with set_drug_units() to record it. This warning is given once per R session."),
    what, .format_drugs(drugs), get_default_concentration_unit()
  )
  warning(structure(
    class = c("gDR_units_legacy_assumed", "gDR_units_assumed", "warning", "condition"),
    list(message = msg, call = NULL)
  ))
  invisible(TRUE)
}
