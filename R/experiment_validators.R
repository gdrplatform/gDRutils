#' Validate dimnames
#'
#' Assure that dimnames of two objects are the same
#'
#' @param obj first object with dimnames to compare
#' @param obj2 second object with dimnames to compare
#' @param skip_empty a logical indicating whether to skip comparison
#'        if a given dimname is empty in the case of both objects
#' @keywords experiment
#' @return \code{NULL}
#'
#' @keywords internal
validate_dimnames <- function(obj, obj2, skip_empty = TRUE) {

  dn1 <- dimnames(obj)
  dn2 <- dimnames(obj2)

  checkmate::assert_true(identical(length(dn1), length(dn2)))

  for (idx in seq_along(dn1)) {
    found_non_empty <- sum(length(dn1[[idx]]), length(dn2[[idx]])) > 0
    if (!skip_empty || (skip_empty && found_non_empty)) {
      checkmate::assert_true(identical(dn1[idx], dn2[idx]))
    }
  }
}

#' Check whether or not an assay exists in a SummarizedExperiment object.
#'
#' Check for the presence of an assay in a SummarizedExperiment object.
#'
#' @param se A \linkS4class{SummarizedExperiment} object.
#' @param name String of name of the assay to validate.
#' @keywords experiment
#'
#' @return \code{NULL} invisibly if the assay name is valid.
#' Throws an error if the assay is not valid.
#'
#' @export
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_small.qs2")
#' se <- mae[[1]]
#' validate_se_assay_name(se, "RawTreated")
#'
validate_se_assay_name <- function(se, name) {
  if (!name %in% assayNames(se)) {
    stop(sprintf("'%s' is not on of the available assays: '%s'",
      name, toString(assayNames(se))))
  }
  invisible(NULL)
}


#' Validate SummarizedExperiment object
#'
#' Function validates correctness of SE by checking multiple cases:
#' - detection of duplicated rowData/colData,
#' - incompatibility of rownames/colnames,
#' - occurrence of necessary assays,
#' - detection of mismatch of CLIDs inside colData and colnames (different order),
#' - correctness of metadata names.
#'
#' @param se SummarizedExperiment object
#' produced by the gDR pipeline
#' @param expect_single_agent a logical indicating if the function
#' should check whether the SummarizedExperiment is single-agent data
#' @param data_type string or \code{NULL}; the experiment type of \code{se}, one of
#' \code{\link{get_supported_experiments}()}. It sets the assays the SE must carry:
#' time-course data stops at \code{LogFoldChange}, so a time-course SE needs
#' \code{RawTreated}, \code{Controls} and \code{LogFoldChange}; every other type, and
#' \code{NULL}, needs \code{Normalized} and \code{Averaged}.
#' @keywords experiment
#'
#' @return \code{NULL} invisibly if the SummarizedExperiment is valid.
#' Throws an error if the SummarizedExperiment is not valid.
#' @export
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_small.qs2")
#' se <- mae[[1]]
#' validate_SE(se)
#'
validate_SE <- function(se,
                        expect_single_agent = FALSE,
                        data_type = NULL) {
  # Validate the SE structure, assays and metadata, as well as dimnames of assays
  checkmate::assert_class(se, "SummarizedExperiment")
  checkmate::assert_flag(expect_single_agent)
  checkmate::assert_choice(data_type, get_supported_experiments(), null.ok = TRUE)
  is_time_course <- identical(data_type, get_supported_experiments("time-course"))
  if (is_time_course && expect_single_agent) {
    stop("a time-course SE is not single-agent data: set 'expect_single_agent' to FALSE")
  }
  .local_SE_identifiers(se)
  exp_assay_names <- .expected_SE_assays(is_time_course)
  checkmate::assert_subset(exp_assay_names, assayNames(se))
  exp_metadata_names <- c("experiment_metadata", "Keys")
  checkmate::assert_true(all(exp_metadata_names %in% names(S4Vectors::metadata(se))))
  for (assay_name in exp_assay_names) {
    validate_dimnames(se, assay(se, assay_name))
  }
  .check_SE_identifier_columns(se, exp_assay_names)
  if (expect_single_agent) {
    checkmate::assert_subset("Metrics", assayNames(se))
    validate_dimnames(se, assay(se, "Metrics"))
    checkmate::assert_true(all(c("normalization_type", "fit_source") %in%
                                 names(convert_se_assay_to_dt(se, "Metrics"))))
  }
  coldata <- colData(se)
  rowdata <- rowData(se)
  # Validate the correctness of rowData and colData
  # building gsub expression by finding location between _x_ for drug identifier
  #nolint start
  pattern <- paste0("^(?:[^_]+_){",
                    as.character(which(names(rowdata) == get_env_identifiers("drug")) - 1),
                    "}([^_]+).*")
  #nolint end
  checkmate::assert_true(NROW(coldata) == NROW(unique(coldata)))
  checkmate::assert_true(NROW(rowdata) == NROW(unique(rowdata)))

  # Validate non-empty values in rowData and colData
  checkmate::assert_false(any(stats::na.omit(unlist(coldata)) == ""))
  checkmate::assert_false(any(stats::na.omit(unlist(rowdata)) == ""))

  # Validate the correctness of single-agent data
  drug_name2 <- get_env_identifiers("drug_name2")
  concentration2 <- get_env_identifiers("concentration2")
  vars_cotreatment <- intersect(c(drug_name2, concentration2), names(rowdata))
  if (expect_single_agent && length(vars_cotreatment) > 0) {
    if (drug_name2 %in% names(rowdata)) {
      checkmate::assert_subset(rowdata[[drug_name2]], get_SE_identifiers(se, "untreated_tag", simplify = TRUE))
    }
    if (concentration2 %in% names(rowdata)) {
      checkmate::assert_subset(rowdata[[concentration2]], 0)
    }
  }
  invisible(NULL)
}

# The assays every SE of a type carries. Time-course data stops at LogFoldChange: the
# pipeline neither averages nor fits it, so it has no Normalized or Averaged assay.
#' @keywords internal
.expected_SE_assays <- function(is_time_course) {
  if (is_time_course) {
    c("RawTreated", "Controls", "LogFoldChange")
  } else {
    c("Normalized", "Averaged")
  }
}

# The identifiers an SE stores are now what reads it (see local_identifiers()), so one
# that names a column the SE does not have would be read wrongly without an error.
# Check the keys every SE has: each must name at least one column of rowData, colData or
# the expected assays of its type. (masked_tag is not among them: masked wells are
# dropped before Normalized is stored, so the column is usually absent.)
#' @keywords internal
.check_SE_identifier_columns <- function(se, assay_names = c("Normalized", "Averaged")) {
  stored <- .SE_scope_ids(se)
  keys <- intersect(c("cellline", "cellline_name", "drug", "drug_name", "concentration"),
                   names(stored))
  if (length(keys) == 0L) {
    return(invisible(NULL))
  }
  assay_cols <- unlist(lapply(intersect(assay_names, assayNames(se)), function(a) {
    x <- assay(se, a)
    if (methods::is(x, "BumpyDataFrameMatrix")) BumpyMatrix::commonColnames(x) else character(0)
  }), use.names = FALSE)
  cols <- unique(c(names(rowData(se)), names(colData(se)), assay_cols))
  missing <- keys[!vapply(keys, function(k) any(stored[[k]] %in% cols), logical(1))]
  if (length(missing) > 0L) {
    stop(sprintf(paste0("the SE's identifiers name columns it does not have: %s. ",
                        "Correct them with set_SE_identifiers()."),
                 toString(sprintf("%s = '%s'", missing,
                                  vapply(stored[missing], toString, character(1))))),
         call. = FALSE)
  }
  invisible(NULL)
}

#' Validate MultiAssayExperiment object
#'
#' Function validates correctness of SE included in MAE by checking multiple cases
#' (each experiment against the assays of its type, see \code{\link{validate_SE}}):
#' - detection of duplicated rowData/colData,
#' - incompatibility of rownames/colnames,
#' - occurrence of necessary assays,
#' - detection of mismatch of CLIDs inside colData and colnames (different order),
#' - correctness of metadata names.
#'
#' @param mae MultiAssayExperiment object
#' produced by the gDR pipeline
#' @keywords experiment
#'
#' @return \code{NULL} invisibly if the MultiAssayExperiment is valid.
#' Throws an error if the MultiAssayExperiment is not valid.
#' @export
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_small.qs2")
#' validate_MAE(mae)
#'
#' @author Bartosz Czech <czech.bartosz@@external.gene.com>
validate_MAE <- function(mae) {
  # Validate the SE structure, assays and metadata, as well as dimnames of assays
  checkmate::assert_class(mae, "MultiAssayExperiment")
  experiments <- names(mae)
  checkmate::assert_subset(experiments, get_supported_experiments())
  for (experiment in experiments) {
    if (experiment == get_supported_experiments("sa")) {
      expect_single_agent <- TRUE
    } else {
      expect_single_agent <- FALSE
    }
    validate_SE(mae[[experiment]], expect_single_agent = expect_single_agent,
                data_type = experiment)
  }
  invisible(NULL)
}
