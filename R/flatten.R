#' Flatten a table
#'
#' Flatten a stacked table into a wide format.
#'
#' @param tbl table to flatten.
#' @param groups character vector of column names representing uniquifying groups in expansion.
#' @param wide_cols character vector of column names to flatten.
#' @param sep string representing separator between \code{wide_cols} columns, used in column renaming.
#' Defaults to \code{"_"}.
#' @keywords convert
#'
#' @return table of flattened data as defined by \code{wide_cols}.
#'
#' @details flattened columns will be named with original column names prefixed by \code{wide_cols} columns,
#' concatenated together and separated by \code{sep}.
#'
#' A table with a \code{fit_source} column is flattened from its gDR fits (\code{fit_source = "gDR"});
#' the columns that only the fits of other sources fill, other than \code{groups} and \code{wide_cols},
#' are left out.
#'
#' A common use case for this function is
#' when a flattened version of the \code{"Metrics"} assay is desired.
#'
#' @examples
#' n <- 4
#' m <- 5
#' grid <- expand.grid(normalization_type = c("GR", "RV"),
#'   source = c("GDS", "GDR"))
#' repgrid <- data.table::rbindlist(rep(list(grid), m))
#' repgrid$wide <- seq(m * n)
#' repgrid$id <- rep(LETTERS[1:m], each = n)
#'
#' groups <- colnames(grid)
#' wide_cols <- c("wide")
#'
#' flatten(repgrid, groups = groups, wide_cols = wide_cols)
#'
#' @seealso convert_se_assay_to_dt
#' @export
#'
flatten <- function(tbl, groups, wide_cols, sep = "_") {

  checkmate::assert_character(groups)
  checkmate::assert_character(wide_cols)
  checkmate::assert_string(sep)
  checkmate::assert_class(tbl, "data.table")

  if ("fit_source" %in% names(tbl)) {
    native <- tbl$fit_source %in% "gDR"
    # columns that only the fits of other sources fill (e.g. the PRISM curve and pool identifiers)
    # would be empty in the table of the gDR fits
    other_only <- names(tbl)[vapply(tbl, function(x) all(is.na(x[native])) && any(!is.na(x[!native])),
                                    logical(1))]
    other_only <- setdiff(other_only, c(groups, wide_cols))
    tbl <- tbl[native, setdiff(names(tbl), other_only), with = FALSE]
    groups <- setdiff(groups, "fit_source")
  }

  # fit_id and fit_message say how a row was fitted. One recipe for all the rows is
  # in the provenance already, so they stay out of the wide table; several recipes
  # (e.g. one normalization refitted with other settings) are shown per group, as
  # fit_type is.
  how <- intersect(c("fit_id", "fit_message"), colnames(tbl))
  if ("fit_id" %in% how && data.table::uniqueN(tbl[["fit_id"]]) > 1L) {
    wide_cols <- union(wide_cols, how)
  } else if (length(how) > 0L) {
    tbl <- tbl[, setdiff(colnames(tbl), how), with = FALSE]
  }

  if (!all(groups %in% colnames(tbl))) {
    stop(sprintf("missing expected uniquifying groups: '%s'",
      toString(setdiff(groups, colnames(tbl)))))
  }

  idx <- which(colnames(tbl) %in% groups)
  uniquifying <- subset(tbl, select = idx)
  uniquifying <- unique(uniquifying)

  out <- split(subset(tbl, select = -idx), subset(tbl, select = idx), sep = sep)

  # in original assays there are no columns with SD-related data (with names ending with "_sd")
  missing <- setdiff(wide_cols[!grepl("_sd$", wide_cols)], colnames(tbl))
  if (length(missing) != 0L) {
    warning(sprintf("missing listed wide_cols columns: '%s'", toString(missing)))
  }

  rename <- colnames(out[[1]]) %in% wide_cols
  for (grp in names(out)) {
    group <- out[[grp]]
    colnames(group)[rename] <- if (any(colnames(group) == "x")) {
      gsub("x(_)(.*)|^x$", paste0("\\2", "\\1", extend_normalization_type_name(grp)),
           colnames(group)[rename])
      } else {
        paste0(grp, sep, colnames(group)[rename])
      }
    out[[grp]] <- group
  }

  ## Drop empty elements for successful merge.
  filtered <- out[lapply(out, NROW) > 0L]
  Reduce(function(x, y) {
    x[y, on = intersect(names(x), names(y)), allow.cartesian = TRUE]
    }, filtered)
}
