#' Rename the role columns of a table, for tests with custom column names
#'
#' Renames the columns that play the given roles (identifier keys such as
#' \code{drug_name} or \code{concentration}) and stores the resulting identifiers
#' on the table, in \code{attr(, "gdr_identifiers")}. It builds the custom-named
#' tables that tests of other column names need, from the default-named tables of
#' gDRtestData. The session identifiers are read, never changed.
#'
#' The current column of a role is taken from the identifiers stored on the table,
#' or from the session's identifiers when the table stores none. A role whose column
#' is not in the table (for example \code{concentration} in a Metrics table) is not
#' renamed but is still recorded with its new name. The roles of the second and
#' third drug are keys of their own (\code{drug2}, \code{concentration2}, ...):
#' renaming \code{drug} leaves \code{Gnumber_2} as it is.
#'
#' Nothing in gDR reads \code{attr(, "gdr_identifiers")} yet. To build an object
#' with custom column names, rename the columns of a raw table and run the pipeline
#' on it with the same names active, e.g.
#' \code{with_identifiers(roles, gDRcore::runDrugResponseProcessingPipeline(raw))}.
#'
#' @param x a \code{data.table}.
#' @param roles named list; the names are identifier keys, the values the new
#'   column names (one character string each).
#'
#' @return A renamed copy of \code{x}, with the complete
#'   identifiers in \code{attr(, "gdr_identifiers")}. \code{x} is not modified.
#'
#' @examples
#' dt <- data.table::data.table(DrugName = "drug_1", CellLineName = "line_1", Concentration = 1)
#' renamed <- rename_role_columns(dt, list(drug_name = "drug", concentration = "dose"))
#' names(renamed)
#' attr(renamed, "gdr_identifiers")$concentration
#'
#' @keywords identifiers
#' @export
rename_role_columns <- function(x, roles) {
  checkmate::assert_data_table(x)
  checkmate::assert_list(roles, types = "character", names = "unique", min.len = 1L)
  for (role in names(roles)) {
    checkmate::assert_string(roles[[role]], min.chars = 1L, .var.name = sprintf("roles$%s", role))
  }
  not_columns <- c("untreated_tag", "masked_tag", "well_position")
  unknown <- setdiff(names(roles), setdiff(names(IDENTIFIERS_LIST), not_columns))
  if (length(unknown)) {
    stop(sprintf("not a role of a single column: %s; the roles are %s", toString(unknown),
                 toString(setdiff(names(IDENTIFIERS_LIST), not_columns))), call. = FALSE)
  }
  new <- unlist(roles, use.names = TRUE)
  if (anyDuplicated(new)) {
    stop(sprintf("two roles get the same column: %s", toString(unique(new[duplicated(new)]))), call. = FALSE)
  }

  current <- attr(x, "gdr_identifiers", exact = TRUE)
  if (is.null(current)) {
    current <- get_env_identifiers(simplify = FALSE)
  }
  ids <- canonical_identifiers(current, data = names(x))
  old <- vapply(names(roles), function(role) {
    present <- intersect(ids[[role]], names(x))
    if (length(present)) present[[1L]] else NA_character_
  }, character(1))
  renamed <- !is.na(old) & old != new
  taken <- intersect(new[renamed], setdiff(names(x), old[renamed]))
  if (length(taken)) {
    stop(sprintf("the table already has a column named %s", toString(sQuote(taken, q = FALSE))), call. = FALSE)
  }

  out <- data.table::copy(x)
  data.table::setnames(out, old[renamed], new[renamed])
  ids[names(roles)] <- as.list(new)
  attributes(ids) <- list(names = names(ids))
  data.table::setattr(out, "gdr_identifiers", ids)
  out
}
