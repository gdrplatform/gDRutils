#' Compare the SummarizedExperiments that \code{merge_SE()} would combine
#'
#' \code{merge_SE()} stacks the assays of its inputs. This reports what the inputs
#' have in common and where they differ, before anything is stacked, so a merge
#' that would mix things up can be seen first.
#'
#' @details
#' The report has one table per topic, each with a \code{data_source} column naming
#' the input (the name in \code{SElist}):
#' \describe{
#'   \item{\code{identifiers}}{the column each input uses for every identifier, and whether
#'     it differs from the first input's. \code{merge_SE()} renames the columns of the
#'     other inputs to the first input's.}
#'   \item{\code{assays}}{which assays each input has.}
#'   \item{\code{normalization_types}}{the normalization types in each \code{Metrics}
#'     assay.}
#'   \item{\code{fit_recipes}}{the fits recorded in each input's provenance: assay,
#'     \code{fit_source}, \code{fit_id}, function and solver.}
#'   \item{\code{units}}{the concentration unit of each drug in each input, one row per
#'     input and drug: \code{unit} and \code{unit_source} (see \code{\link{get_drug_units}}).
#'     The drug is the drug as \code{merge_SE()} stacks it: the value in the drug column of the
#'     first input's identifiers, which an input with other drug columns is renamed to, with
#'     the batch part of the id removed (\code{\link{remove_drug_batch}}), in whichever drug
#'     slot it stands; the unit is the one the input records for the id of that row in its own
#'     drug column. An input without a unit record, or a drug the record does not list, reads as
#'     the default unit (\code{\link{get_default_concentration_unit}}), assumed.}
#'   \item{\code{fit_parameters}, \code{versions}}{the fit parameters and the package
#'     versions each input was processed with.}
#'   \item{\code{issues}}{what the others add up to, with a \code{severity}.}
#' }
#'
#' A \code{"contradiction"} is the same \code{fit_source} in the same assay produced
#' by different methods in different inputs: another fit function or another solver.
#' The merged rows would carry one label for two methods, so \code{merge_SE()} stops
#' unless \code{allow_mismatch = TRUE}. The same method with other settings
#' (\code{fit_args}, e.g. the concentration range, which depends on the data) or in
#' another package version is reported as a \code{"difference"}, since data processed
#' with different settings or in different releases is often merged on purpose.
#' Everything else (other identifiers, missing assays, other normalization types,
#' other fit parameters or versions, an input without provenance) is a
#' \code{"difference"} too and does not stop the merge.
#'
#' The units are compared for each drug that is in two or more inputs; a drug that is in
#' one input never conflicts, unless the batches of the drug in that input have different
#' units (they are stacked as one drug). Two different units for the same drug, whether
#' declared, read or converted, are a \code{"contradiction"}, and so is a unit that is assumed
#' in one input against a declared unit other than the default unit in another (the stacked
#' concentrations would be in two units under one label). Mass concentrations count as units of
#' their own: they agree only when they are equal. The same unit, of which some inputs only
#' assume that it is the default unit (an input without a unit record, or a drug the record does not
#' list), is a \code{"difference"}: the merge goes on and the report says that the unit is
#' assumed. The drugs whose unit is assumed in every input that has them are summarised in one
#' line (their number and the first few). Unlike the other contradictions, a unit contradiction
#' is never merged anyway: \code{allow_mismatch} does not apply to it, because the stacked
#' values would be in two units and no merged record could say which.
#' Values are not rescaled at merge. If a unit is wrong or only assumed, record the right one
#' with \code{\link{set_drug_units}}; if the values really are in different units, convert the
#' concentrations of the input (\code{\link{convert_concentration}}) and import it again, as
#' nothing converts an object that exists.
#'
#' @param SElist named list of \code{SummarizedExperiment}s, as for \code{merge_SE()}.
#'
#' @return object of class \code{merge_compatibility}: a list of \code{data.table}s
#'   (see Details).
#'
#' @examples
#' se <- get_synthetic_data("finalMAE_small.qs2")[[1]]
#' merge_compatibility(list(a = se, b = se))
#'
#' @seealso \code{\link{merge_SE}}
#' @keywords SE_operators
#' @export
merge_compatibility <- function(SElist) {
  checkmate::assert_list(SElist, types = "SummarizedExperiment", min.len = 1L)
  SElist <- .name_inputs(SElist)
  nms <- names(SElist)
  first <- nms[[1L]]

  paste_value <- function(x) paste(format(x), collapse = " | ")

  ids <- data.table::rbindlist(lapply(nms, function(n) {
    x <- get_SE_identifiers(SElist[[n]])
    data.table::data.table(data_source = n, identifier = names(x),
                           value = vapply(x, paste_value, character(1)))
  }))
  target <- ids[ids[["data_source"]] == first, ]
  ids$differs <- is.na(match(paste(ids$identifier, ids$value), paste(target$identifier, target$value)))

  assay_names <- unique(unlist(lapply(SElist, SummarizedExperiment::assayNames)))
  assays <- data.table::CJ(data_source = nms, assay = assay_names, sorted = FALSE)
  assays$present <- mapply(function(n, a) a %in% SummarizedExperiment::assayNames(SElist[[n]]),
                           assays$data_source, assays$assay)

  norm <- data.table::rbindlist(lapply(nms, function(n) {
    se <- SElist[[n]]
    if (!"Metrics" %in% SummarizedExperiment::assayNames(se)) return(NULL)
    metrics <- .assay_dt(se, "Metrics")
    if (!"normalization_type" %in% names(metrics)) return(NULL)
    data.table::data.table(
      data_source = n,
      normalization_type = sort(unique(as.character(metrics[["normalization_type"]])))
    )
  }))
  if (NROW(norm) == 0L) norm <- data.table::data.table(data_source = character(0),
                                                       normalization_type = character(0))

  recipes <- data.table::rbindlist(lapply(nms, function(n) {
    prov <- .normalize_provenance(get_SE_provenance(SElist[[n]]))
    rows <- list()
    for (a in names(prov$fits)) {
      for (id in names(prov$fits[[a]])) {
        r <- prov$fits[[a]][[id]]
        if (!is.null(r$summary_of)) next
        rows[[length(rows) + 1L]] <- data.table::data.table(
          data_source = n, assay = a, fit_source = r$fit_source, fit_id = id,
          called_by = if (is.null(r$called_by)) NA_character_ else r$called_by,
          data_type = if (is.null(r$data_type)) NA_character_ else r$data_type,
          fn = .format_fn(r$fn),
          solver = if (is.null(r$solver)) NA_character_ else r$solver,
          signature = .recipe_signature(r),
          settings = digest::digest(r[["fit_args"]], algo = "xxhash64")
        )
      }
    }
    data.table::rbindlist(rows)
  }), fill = TRUE)
  if (NROW(recipes) == 0L) {
    recipes <- data.table::data.table(
      data_source = character(0), assay = character(0), fit_source = character(0),
      fit_id = character(0), called_by = character(0), data_type = character(0),
      fn = character(0), solver = character(0), signature = character(0), settings = character(0)
    )
  }

  as_table <- function(get, value_name) {
    out <- data.table::rbindlist(lapply(nms, function(n) {
      x <- tryCatch(get(SElist[[n]]), error = function(e) NULL)
      if (length(x) == 0L) return(NULL)
      data.table::data.table(data_source = n, name = names(x),
                             value = vapply(x, paste_value, character(1)))
    }))
    if (NROW(out) == 0L) out <- data.table::data.table(data_source = character(0), name = character(0),
                                                       value = character(0))
    data.table::setnames(out, "name", value_name)
    out
  }
  fit_parameters <- as_table(get_SE_fit_parameters, "parameter")
  versions <- as_table(function(se) get_SE_processing_metadata(se)$versions, "package")

  input_units <- .input_drug_units(SElist)
  units <- unique(input_units[, c("data_source", "drug", "unit", "unit_source")])

  issues <- .compatibility_issues(
    nms, ids, assays, norm, recipes, fit_parameters, versions,
    recorded = vapply(SElist, function(se) !is.null(get_SE_provenance(se)), logical(1)),
    units = input_units
  )

  structure(
    list(identifiers = ids, assays = assays, normalization_types = norm, units = units,
         fit_recipes = recipes, fit_parameters = fit_parameters, versions = versions,
         issues = issues),
    class = "merge_compatibility"
  )
}


#' @param x a \code{merge_compatibility} object.
#' @param ... unused.
#' @rdname merge_compatibility
#' @export
print.merge_compatibility <- function(x, ...) {
  n_sources <- data.table::uniqueN(x$identifiers$data_source)
  cat(sprintf("Merge compatibility of %d input%s\n", n_sources, if (n_sources == 1L) "" else "s"))
  if (NROW(x$issues) == 0L) {
    cat("  no differences\n")
  } else {
    for (i in seq_len(NROW(x$issues))) {
      cat(sprintf("  [%s] %s: %s\n", x$issues$severity[[i]], x$issues$topic[[i]], x$issues$detail[[i]]))
    }
  }
  if (NROW(x$units) > 0L) {
    cat("  units per input (number of drugs):\n")
    for (src in unique(x$units$data_source)) {
      u <- x$units[x$units$data_source == src, ]
      counts <- table(factor(sprintf("%s (%s)", u$unit, u$unit_source),
                             levels = unique(sprintf("%s (%s)", u$unit, u$unit_source))))
      cat(sprintf("    %s: %s\n", src, toString(sprintf("%s x %d", names(counts), counts))))
    }
  }
  invisible(x)
}


# The method of a fit as a signature: the function and any function passed to it (a
# solver), not its settings, the package version it ran in or the data it ran on. A
# package function is identified by its package and name; a function whose source is
# stored by that source, so the name it was given in the session does not count.
#' @keywords internal
.recipe_signature <- function(recipe) {
  keep <- function(rec) {
    if (is.null(rec)) return(NULL)
    drop <- c("info", "env", "not_stored", "version", "git_sha", "hash", "dependencies")
    if (!is.null(rec$source)) drop <- c(drop, "name")
    rec[setdiff(names(rec), drop)]
  }
  digest::digest(list(
    called_by = recipe$called_by,
    fn = keep(recipe$fn),
    summary_fn = keep(recipe$summary_fn),
    fn_args = lapply(recipe[["fn_args"]], keep)
  ), algo = "xxhash64")
}


#' @keywords internal
.compatibility_issues <- function(nms, ids, assays, norm, recipes, fit_parameters, versions,
                                  recorded, units = NULL) {
  found <- new.env(parent = emptyenv())
  found$rows <- list()
  add <- function(severity, topic, detail) {
    found$rows[[length(found$rows) + 1L]] <- data.table::data.table(
      severity = severity, topic = topic, detail = detail
    )
  }
  first <- nms[[1L]]

  # fits: same fit_source and assay, different fit in different inputs. Only fits of the
  # same kind are compared: the Metrics of a combination experiment are made by another
  # step than those of a single-agent experiment, under the same label, on purpose.
  if (NROW(recipes) > 0L) {
    by_label <- split(recipes, paste(recipes$assay, recipes$fit_source, sep = "\r"))
    for (g in by_label) {
      kinds <- unique(paste(g$called_by, g$data_type))
      if (length(kinds) > 1L && data.table::uniqueN(g$data_source) > 1L) {
        add("difference", "fit_recipes", sprintf(
          "fit_source '%s' in assay '%s' comes from different steps: %s",
          g$fit_source[[1L]], g$assay[[1L]],
          toString(unique(sprintf("%s (%s)", g$data_source, g$fn)))
        ))
      }
    }
    for (g in split(recipes, paste(recipes$assay, recipes$fit_source, recipes$called_by,
                                   recipes$data_type, sep = "\r"))) {
      per_input <- vapply(split(g$signature, g$data_source),
                          function(s) paste(sort(unique(s)), collapse = ","), character(1))
      if (length(per_input) > 1L && length(unique(per_input)) > 1L) {
        add("contradiction", "fit_recipes", sprintf(
          "fit_source '%s' in assay '%s' was fitted differently: %s",
          g$fit_source[[1L]], g$assay[[1L]],
          toString(sprintf("%s (%s)", unique(g[, c("data_source", "fn")])$data_source,
                           unique(g[, c("data_source", "fn")])$fn))
        ))
      } else if (length(per_input) > 1L) {
        same_settings <- length(unique(vapply(
          split(g$settings, g$data_source), function(s) paste(sort(unique(s)), collapse = ","), character(1)
        ))) == 1L
        if (!same_settings) {
          add("difference", "fit_recipes", sprintf(
            "fit_source '%s' in assay '%s' was fitted by the same method with other settings (fit_id %s)",
            g$fit_source[[1L]], g$assay[[1L]], toString(unique(g$fit_id))
          ))
        } else if (length(unique(g$fit_id)) > 1L) {
          add("difference", "fit_recipes", sprintf(
            "fit_source '%s' in assay '%s' was fitted by the same method in other package versions (fit_id %s)",
            g$fit_source[[1L]], g$assay[[1L]], toString(unique(g$fit_id))
          ))
        }
      }
    }
  }
  for (n in nms[!recorded]) {
    add("difference", "provenance", sprintf("'%s' has no provenance: its fits cannot be compared", n))
  }

  if (NROW(units) > 0L) {
    unit_issues <- .unit_issues(units)
    for (i in seq_len(NROW(unit_issues))) {
      add(unit_issues$severity[[i]], "units", unit_issues$detail[[i]])
    }
  }

  differing_keys <- unique(ids$identifier[ids$differs])
  for (k in differing_keys) {
    d <- ids[ids$identifier == k & ids$differs, ]
    add("difference", "identifiers", sprintf(
      "identifier '%s' differs from '%s' in %s: %s", k, first, toString(sQuote(d$data_source, FALSE)),
      paste(sprintf("%s = %s", d$data_source, d$value), collapse = "; ")
    ))
  }
  for (a in unique(assays$assay[!assays$present])) {
    add("difference", "assays", sprintf(
      "assay '%s' is missing in %s", a, toString(sQuote(assays$data_source[assays$assay == a & !assays$present], FALSE))
    ))
  }
  if (data.table::uniqueN(norm$normalization_type) > 0L) {
    per_input <- vapply(split(norm$normalization_type, norm$data_source),
                        function(s) paste(sort(s), collapse = ","), character(1))
    if (length(unique(per_input)) > 1L) {
      add("difference", "normalization_types", sprintf(
        "normalization types differ: %s", paste(sprintf("%s = %s", names(per_input), per_input), collapse = "; ")
      ))
    }
  }
  for (tbl in list(list(fit_parameters, "parameter", "fit_parameters"), list(versions, "package", "versions"))) {
    dt <- tbl[[1L]]
    if (NROW(dt) == 0L) next
    for (p in unique(dt[[tbl[[2L]]]])) {
      v <- dt[dt[[tbl[[2L]]]] == p, ]
      if (length(unique(v$value)) > 1L) {
        add("difference", tbl[[3L]], sprintf(
          "%s '%s' differs: %s", sub("s$", "", tbl[[3L]]), p,
          paste(sprintf("%s = %s", v$data_source, v$value), collapse = "; ")
        ))
      }
    }
  }

  if (length(found$rows) == 0L) {
    return(data.table::data.table(severity = character(0), topic = character(0), detail = character(0)))
  }
  data.table::rbindlist(found$rows)
}


# The report as plain data, for metadata(se)$merge_report.
#' @keywords internal
.merge_report <- function(report, target_identifiers, allow_mismatch) {
  # plain data.frames, which serialize and compare as data, unlike data.tables
  tables <- lapply(unclass(report), function(x) data.table::setDF(data.table::copy(x)))
  c(tables, list(
    target_identifiers = target_identifiers,
    allow_mismatch = allow_mismatch
  ))
}


# Name the inputs of a merge: an input without a name is named by its position, so
# every input has a name for the data_source column and the provenance.
#' @keywords internal
.name_inputs <- function(x) {
  nms <- names(x)
  if (is.null(nms)) nms <- rep("", length(x))
  nms[is.na(nms) | nms == ""] <- as.character(which(is.na(nms) | nms == ""))
  names(x) <- nms
  x
}


# Rename the identifier columns of one input to the target's, so inputs that name the
# same thing differently stack into one column. Only identifiers that name one column
# in both are mapped, and a column the input already has is never overwritten.
# One column behind several target names (e.g. cellline and cellline_name both "Clid")
# is renamed to one of them and copied to the others, and kept when one of them is its
# own name. Several columns behind one target name: the first identifier in the
# target's order wins, the others keep their names. The target's order decides ties,
# and chains of renames (a to b, b to c) are not followed.
#' @keywords internal
.to_target_identifiers <- function(dt, own, target) {
  dt <- data.table::setalloccol(dt)
  keys <- setdiff(intersect(names(target), names(own)), "data_source")
  from <- to <- character(0)
  for (k in keys) {
    src <- own[[k]]
    dst <- target[[k]]
    if (length(src) != 1L || length(dst) != 1L || !src %in% names(dt)) next
    if (!identical(src, dst) && dst %in% names(dt)) next
    if (dst %in% to) next
    from <- c(from, src)
    to <- c(to, dst)
  }
  for (src in unique(from)) {
    dsts <- setdiff(to[from == src], src)
    if (length(dsts) == 0L) next
    if (!src %in% to[from == src]) {
      data.table::setnames(dt, src, dsts[[1L]])
      src <- dsts[[1L]]
      dsts <- dsts[-1L]
    }
    for (dst in dsts) data.table::set(dt, j = dst, value = data.table::copy(dt[[src]]))
  }
  dt
}


###############
# Units
###############

# The unit of each drug of each input, as the merge stacks it: one row per input and drug.
# `drug` is the id as the merge stacks it: in the column of the target identifiers (the first
# input's, or `target_identifiers`), after the columns of the input are renamed to them as
# merge_assay() does it, with its batch part removed, in whichever drug slot (drug, drug2,
# drug3) it stands, so that the rows of the same drug meet in one group. The record of an
# input is keyed by the ids of its own drug columns, so the unit of a stacked id is the one of
# the own id of the same row (see .stacked_drug_ids()).
# Two batches of a drug in one input are two rows of the same input and drug when their units
# differ, one when they do not.
# An input without a record, and a drug the record does not list, is uM, assumed; the
# fallback is made here, not by get_drug_units(), so that a merge does not spend the
# once-per-session legacy warning: the report is where the assumption is made visible.
# `input` is the position of the input, which stays unambiguous when two inputs share a name.
# `target_input` gives, for each input, the position of the input whose identifiers it is
# stacked with (the first one by default); merge_MAE() uses it to read each experiment as it
# stands in the merged experiment of its name.
#' @keywords internal
#' @noRd
.input_drug_units <- function(SElist, target_identifiers = NULL,
                              target_input = rep(1L, length(SElist))) {
  # an input without identifiers of its own reads the default ones; the identifier code says so
  # when it is asked for the drug, and merge_compatibility() has said it already
  quietly <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
      if (grepl("not found on se's identifiers", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    })
  }
  target_of <- function(i) {
    if (!is.null(target_identifiers)) return(target_identifiers)
    ids <- quietly(get_SE_identifiers(SElist[[target_input[[i]]]]))
    Filter(function(v) is.character(v) && length(v) > 0L, ids[intersect(names(ids), names(IDENTIFIERS_LIST))])
  }
  rows <- lapply(seq_along(SElist), function(i) {
    se <- SElist[[i]]
    record <- tryCatch(.read_drug_units_record(se), error = function(e) {
      stop(sprintf("input '%s': %s", names(SElist)[[i]], conditionMessage(e)), call. = FALSE)
    })
    target <- target_of(i)
    # the merge reads the inputs under the identifiers of the result, so does this
    pairs <- quietly(with_identifiers(target, .stacked_drug_ids(se, get_SE_identifiers(se), target)))
    if (NROW(pairs) == 0L) return(NULL)
    out <- data.table::data.table(
      input = i, data_source = names(SElist)[[i]], drug = pairs$drug,
      unit = get_default_concentration_unit(), unit_source = "assumed", converted_from = NA_character_
    )
    for (j in which(pairs$own %in% names(record))) {
      entry <- record[[pairs$own[[j]]]]
      data.table::set(out, j, "unit", entry$unit)
      data.table::set(out, j, "unit_source", entry$source)
      data.table::set(out, j, "converted_from", entry$converted_from)
    }
    out
  })
  out <- data.table::rbindlist(rows)
  if (NROW(out) == 0L) {
    return(data.table::data.table(
      input = integer(0), data_source = character(0), drug = character(0), unit = character(0),
      unit_source = character(0), converted_from = character(0)
    ))
  }
  unique(out)
}


# The drugs of one input as the merge stacks them: the pairs (own, drug) of the id in the
# drug column of the input itself, which is what its unit record is keyed by, and the id in
# the column of the target identifiers that merge_assay() stacks, row by row. The input is
# renamed to the target identifiers by .to_target_identifiers(), the transformation of the
# merge, on the columns of its row data and column data (the merge's table has both): with a
# PSet-like target (drug and drug name in one column) a standard input keeps its drug names
# in that column, whose values are not the ids of its record. The stacked id is the first
# column of the slot the table has, which is the column get_drug_units() reads on the merged
# object; its batch part is removed as merge_assay() does it. A slot with no column in the
# table stacks as empty, and has no pair.
#' @keywords internal
#' @noRd
.stacked_drug_ids <- function(se, own_identifiers, target_identifiers) {
  columns <- .se_drug_columns(se)
  none <- data.table::data.table(own = character(0), drug = character(0))
  if (length(columns) == 0L) return(none)
  rd <- data.table::as.data.table(SummarizedExperiment::rowData(se))
  own_ids <- lapply(columns, function(column) as.character(rd[[column]]))
  for (n in setdiff(colnames(SummarizedExperiment::colData(se)), names(rd))) {
    data.table::set(rd, j = n, value = NA)
  }
  rd <- .to_target_identifiers(rd, own_identifiers, target_identifiers)
  untreated <- .se_untreated_tags(se)
  pairs <- lapply(names(columns), function(role) {
    stacked <- intersect(get_env_identifiers(role), names(rd))
    if (length(stacked) == 0L) return(none)
    data.table::data.table(own = own_ids[[role]], drug = remove_drug_batch(rd[[stacked[[1L]]]]))
  })
  pairs <- unique(data.table::rbindlist(pairs))
  keep <- !is.na(pairs$own) & nzchar(pairs$own) & !pairs$own %in% untreated &
    !is.na(pairs$drug) & nzchar(pairs$drug)
  pairs[keep, ]
}


# How to go on after a unit contradiction, as far as it can be done with what exists today.
.UNIT_REMEDY <- paste0(
  "values are not rescaled at merge: if a unit is wrong or only assumed, record the right one with ",
  "set_drug_units(); if the values really are in different units, convert the concentrations of the ",
  "input (convert_concentration()) and import it again"
)

# The rule of the merge, per drug (the id as merge_assay() stacks it, batch removed): different
# units are a contradiction, whatever their sources and whether they are in two inputs or in two
# batches of the drug in one input (a unit assumed in one input and declared as another unit in
# the other is one); the same unit in two or more inputs, with some of it assumed, is a
# difference. The drugs whose inputs say the same are listed in one line (at most 10 named); the
# drugs whose unit is assumed in every input that has them are one line in all, however the
# inputs overlap (a merge of many old objects would otherwise print a line per combination).
# A contradiction ends with the remedies of a merge; remedy = FALSE leaves them out for a caller
# that is not a merge and gives its own. Returns a data.table with the columns severity and detail.
#' @keywords internal
#' @noRd
.unit_issues <- function(units, remedy = TRUE) {
  none <- data.table::data.table(severity = character(0), detail = character(0))
  per_drug <- split(units, factor(units$drug, levels = unique(units$drug)))
  groups <- list()
  assumed <- list(drugs = character(0), inputs = character(0))
  for (u in per_drug) {
    contradiction <- length(unique(u$unit)) > 1L
    # the same unit: a line only for a drug of two or more inputs, of which some assumed it
    if (!contradiction && (length(unique(u$input)) < 2L || !any(u$unit_source == "assumed"))) next
    if (!contradiction && all(u$unit_source == "assumed")) {
      assumed$drugs <- c(assumed$drugs, u$drug[[1L]])
      assumed$inputs <- union(assumed$inputs, u$data_source)
      next
    }
    severity <- if (contradiction) "contradiction" else "difference"
    inputs <- toString(unique(sprintf("%s = %s (%s)", u$data_source, u$unit, u$unit_source)))
    key <- paste(severity, inputs, sep = "\r")
    if (is.null(groups[[key]])) {
      groups[[key]] <- list(severity = severity, inputs = inputs, drugs = character(0),
                            mass = FALSE)
    }
    groups[[key]]$drugs <- c(groups[[key]]$drugs, u$drug[[1L]])
    groups[[key]]$mass <- groups[[key]]$mass || any(unit_family(u$unit) == "mass")
  }
  if (length(groups) == 0L && length(assumed$drugs) == 0L) return(none)

  s_if <- function(many, one = "", several = "s") if (many) several else one
  lines <- lapply(unname(groups), function(g) {
    many <- length(g$drugs) > 1L
    detail <- if (g$severity == "contradiction") {
      paste0(
        sprintf(
          "the concentration unit%s of drug%s %s differ%s: %s",
          s_if(many), s_if(many), .format_drugs(g$drugs), s_if(many, "s", ""), g$inputs
        ),
        if (!remedy) {
          ""
        } else if (g$mass) {
          paste0("; a mass concentration is never converted, so the inputs must share the unit; ",
                 "if a recorded unit is wrong, correct it with set_drug_units()")
        } else {
          paste0("; ", .UNIT_REMEDY)
        }
      )
    } else {
      sprintf(
        "the concentration unit%s of drug%s %s %s assumed to be %s in some inputs: %s; %s",
        s_if(many), s_if(many), .format_drugs(g$drugs), s_if(many, "is", "are"),
        get_default_concentration_unit(), g$inputs,
        "record the unit with set_drug_units() to declare it"
      )
    }
    data.table::data.table(severity = g$severity, detail = detail)
  })
  if (length(assumed$drugs) > 0L) {
    n <- length(assumed$drugs)
    inputs <- unique(units$data_source)
    drugs <- if (n > 1L) {
      sprintf("%d drugs (%s)", n, .format_drugs(assumed$drugs))
    } else {
      sprintf("drug %s", .format_drugs(assumed$drugs))
    }
    lines <- c(lines, list(data.table::data.table(
      severity = "difference",
      detail = sprintf(
        "the concentration unit of %s is assumed to be %s in every input that has %s (inputs: %s); %s",
        drugs, get_default_concentration_unit(), if (n > 1L) "them" else "it",
        .format_drugs(inputs[inputs %in% assumed$inputs], 5L),
        "record the unit with set_drug_units() to declare it"
      )
    )))
  }
  data.table::rbindlist(lines)
}
