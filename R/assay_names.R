# The table of the assays that the accessors below know, built from the records of the built-in
# experiment types (R/experiment_types.R) when it is read, so that the names are those the
# pipeline writes and never a second spelling. A record holds the assays by stage; the table adds
# what a record does not hold: the pretty name, the type and the group of an assay. The combination
# assays are three of the four that the record declares under "other" (all_iso_points has no row);
# a row whose assay a record does not declare is an error of the package, not of the caller.
#
# type, pname and group are fixed by the accessors; data_type is "single-agent" or "combo" (the key
# of the combination record), the vocabulary the accessors have always had.
#' @noRd
.assay_info_tbl <- function() {
  sa <- get_experiment_type("single-agent")[["assays"]]
  combo <- get_experiment_type("combination")[["assays"]]
  other <- function(nm) {
    if (!nm %in% combo[["other"]]) {
      stop(sprintf("The combination record does not declare the assay '%s'", nm), call. = FALSE)
    }
    nm
  }
  data.table::data.table(
    name = c(sa[["raw"]], sa[["controls"]], sa[["normalized"]], sa[["averaged"]], sa[["metrics"]],
             other("excess"), other("scores"), other("isobolograms")),
    pname = c("Raw Treated", "Controls", "Normalized", "Averaged", "Metrics",
              "Excess", "Scores", "isobolograms"),
    type = c("raw", "control", "normalized", "averaged", "metrics", "excess", "scores", "isobolograms"),
    group = c("raw", "core", "core", "core", "core", "combo_excess", "combo_score", "combo_iso"),
    data_type = c(rep("single-agent", 5), rep(get_experiment_type("combination")[["key"]], 3))
  )
}


#' get default assay names
#' for the specified filters,
#' i.e. set of assay types, assay groups and assay data types
#'
#' @param type charvec of assay types
#' @param group charvec of assay groups
#' @param data_type charvec assay of data types
#' @param prettify logical flag, prettify the assay name?
#' @param simplify logical flag, simplify the output?
#'    will return single string instead of named vector with single element
#'    useful when function is expected to return single element/assay only
#' @keywords assay_names
#'
#' @return charvec
#'
#' @examples
#' get_env_assay_names()
#'
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
#' @export
get_env_assay_names <-
  function(type = NULL,
           group = NULL,
           data_type = NULL,
           prettify = FALSE,
           simplify = TRUE) {
    assay_info <- .assay_info_tbl()
    assert_choices(type, choices = assay_info$type, null.ok = TRUE)
    assert_choices(group, choices = assay_info$group, null.ok = TRUE)
    assert_choices(data_type,
                   choices = assay_info$data_type,
                   null.ok = TRUE)
    checkmate::assert_flag(prettify)

    fname <- if (prettify) {
      "pname"
    } else {
      "name"
    }

    filters <-
      list(type = type,
           group = group,
           data_type = data_type)
    are_null <-
      vapply(filters, is.null, logical(1))
    v_filters <- filters[!are_null]

    if (all(are_null)) {
      return(structure(assay_info[[fname]], names = assay_info$type))
    }
    df <- assay_info
    for (filter in names(v_filters)) {
      df <- df[df[[eval(filter)]] %in% v_filters[[filter]], ]
    }

    if ((NROW(df)) == 0) {
      v_filters_str <-
        paste(names(v_filters),
              v_filters,
              sep = "=",
              collapse = "&")
      stop(sprintf("Assay name not found for '%s'", v_filters_str))
    }
    res <- structure(df[[fname]], names = df$type)
    if (length(res) == 1L && simplify) {
      res <- as.character(res)
    }
    res
  }

#' get assay names of the given se/dataset
#' fetch the data from the se if provided as metadata
#' use predefined values from `get_env_assay_names` otherwise
#'
#' @param se SummarizedExperiment or NULL
#' @param ... Additional arguments to pass to \code{get_env_assay_names}.
#' @keywords assay_names
#'
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
#' @return  charvec
#'
#' @examples
#' get_assay_names()
#'
#' @export
get_assay_names <- function(se = NULL, ...) {
  if (!is.null(se) &&
      !is.null(S4Vectors::metadata(se = NULL)[["assay_info_tbl"]])) {
    # TODO: extend the logic to support metadata from se (GDR-1116)
    # i.e. sth like `get_se_assay_names(group = "combo_base")`
    stop("'get_assay_name' currently does not support non-null 'se'")
  } else {
    get_env_assay_names(...)
  }
}

#' get names of combo assays
#'
#' @param se SummarizedExperiment or NULL
#' @param ... Additional arguments to pass to \code{get_assay_names}.
#' @keywords assay_names
#' @return charvec of combo assay names.
#' @export
#' @examples
#' get_combo_assay_names()
#'
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
get_combo_assay_names <- function(se = NULL, ...) {
  get_assay_names(se, data_type = "combo", simplify = FALSE, ...)
}

#' get names of combo base assays
#'
#' @param se SummarizedExperiment or NULL
#' @param ... Additional arguments to pass to \code{get_combo_assay_names}.
#' @keywords assay_names
#'
#' @return  charvec
#' @export
#'
#' @examples
#' get_combo_base_assay_names()
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
get_combo_base_assay_names <- function(se = NULL, ...) {
  get_combo_assay_names(group = "combo_excess", ...)
}

#' get names of combo score assays
#'
#' @param se SummarizedExperiment or NULL
#' @param ... Additional arguments to pass to \code{get_combo_assay_names}.
#' @keywords assay_names
#'
#' @return  charvec
#'
#' @export
#'
#' @examples
#' get_combo_score_assay_names()
#'
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
get_combo_score_assay_names <- function(se = NULL, ...) {
  get_combo_assay_names(group = "combo_score", ...)
}
