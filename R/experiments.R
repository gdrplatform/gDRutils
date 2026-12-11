## The experiment types are declared once, in the registry (R/experiment_types.R); the functions
## below read it.

#' get_supported_experiments
#'
#' get supported experiments
#'
#' The experiments are the types of the experiment-type registry (see
#' \code{\link{get_experiment_types}}): the four built-in names and the types registered
#' with \code{\link{register_experiment_type}}.
#' @keywords experiment
#
#' @param type String indicating the type of experiment: its key (for instance \code{"sa"})
#' or its name (\code{"single-agent"}).
#
#' @return charvec with supported experiment name(s)
#'
#' @examples
#' get_supported_experiments()
#' get_supported_experiments("sa")
#' get_supported_experiments("single-agent")
#'
#' @export
#' @author Arkadiusz Gladki <arkadiusz.gladki@@contractors.roche.com>
get_supported_experiments <- function(type = NULL) {

  recs <- .experiment_records()
  keys <- vapply(recs, function(r) r[["key"]], character(1))

  # both vocabularies: the key (sa) and the name (single-agent)
  checkmate::assert_choice(type, union(keys, names(recs)), null.ok = TRUE)

  if (is.null(type)) {
    names(recs)
  } else {
    .experiment_type_name(type)
  }
}

#' get_experiment_groups
#'
#' get experiment groups
#'
#' The groups are derived from the \code{group} of each record of the experiment-type
#' registry, see \code{\link{get_experiment_types}}.
#' @param type String indicating the name of an assay group.
#' Defaults to all experiment groups.
#' @keywords experiment
#'
#' @return list with experiment groups or string (if type not NULL)
#'
#' @examples
#' get_experiment_groups()
#'
#' @export
#' @author Arkadiusz Gladki <arkadiusz.gladki@@contractors.roche.com>
get_experiment_groups <- function(type = NULL) {

  recs <- .experiment_records()
  groups <- unique(vapply(recs, function(r) r[["group"]], character(1)))
  # a group of several types is a named vector, a group of one is a bare string
  out <- lapply(stats::setNames(groups, groups), function(g) {
    members <- names(recs)[vapply(recs, function(r) identical(r[["group"]], g), logical(1))]
    if (length(members) > 1L) stats::setNames(members, members) else members
  })

  checkmate::assert_choice(type, names(out), null.ok = TRUE)

  if (!is.null(type)) {
    out[[type]]
  } else {
    out
  }

}
