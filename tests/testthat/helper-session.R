# Helpers for tests that check what a function does to the session identifiers
# (the one list per R session behind get_env_identifiers()).

# The identifiers the session points at while a guarded call runs. They differ from the
# defaults, so that a function that resets the session to the defaults is caught too.
.GUARD_SESSION_IDS <- list(cellline = "CellID", drug = "DrugID", drug_name = "DrugLabel")

# Expect that evaluating `code` leaves the session identifiers as they were before it.
#
# The session is pointed at `ids` first and put back afterwards, whatever `code` does, so a
# leak fails one expectation instead of the rest of the file. To guard the error path wrap the
# call: expect_session_unchanged(expect_error(f(bad_input))).
expect_session_unchanged <- function(code, ids = .GUARD_SESSION_IDS) {
  local_identifiers(ids)
  before <- get_env_identifiers(simplify = FALSE)
  value <- force(code)
  after <- get_env_identifiers(simplify = FALSE)

  changed <- names(before)[!vapply(
    names(before), function(k) identical(before[[k]], after[[k]]), logical(1)
  )]
  describe <- function(x) paste(x, collapse = "/")
  testthat::expect(
    length(changed) == 0L,
    sprintf(
      "the session identifiers changed: %s",
      paste(sprintf("%s: %s -> %s", changed,
                    vapply(changed, function(k) describe(before[[k]]), character(1)),
                    vapply(changed, function(k) describe(after[[k]]), character(1))),
            collapse = "; ")
    )
  )
  invisible(value)
}

# A small single-agent SE, and the same SE with the drug column named `name` and its
# identifiers saying so.
.guard_se <- function() {
  get_synthetic_data("finalMAE_small")[["single-agent"]]
}

.guard_se_custom <- function(se = .guard_se(), name = "DrugID") {
  rd <- SummarizedExperiment::rowData(se)
  names(rd)[names(rd) == "Gnumber"] <- name
  SummarizedExperiment::rowData(se) <- rd
  ids <- get_SE_identifiers(se)
  ids$drug <- name
  suppressWarnings(set_SE_identifiers(se, ids))
}

# The same SE with the columns of the given roles renamed, in rowData, colData and every
# assay, and its identifiers saying so. The route for building a custom-named object without
# gDRcore; with gDRcore, run the pipeline on a table renamed by rename_role_columns().
.rename_se_roles <- function(se, roles) {
  ids <- get_SE_identifiers(se)
  rd <- SummarizedExperiment::rowData(se)
  cd <- SummarizedExperiment::colData(se)
  for (role in names(roles)) {
    old <- ids[[role]]
    names(rd)[names(rd) == old] <- roles[[role]]
    names(cd)[names(cd) == old] <- roles[[role]]
    for (a in SummarizedExperiment::assayNames(se)) {
      bm <- SummarizedExperiment::assay(se, a, withDimnames = FALSE)
      if (old %in% BumpyMatrix::commonColnames(bm)) {
        df <- BumpyMatrix::unsplitAsDataFrame(bm, row.field = ".row", column.field = ".col")
        names(df)[names(df) == old] <- roles[[role]]
        SummarizedExperiment::assay(se, a, withDimnames = FALSE) <- BumpyMatrix::splitAsBumpyMatrix(
          df[setdiff(names(df), c(".row", ".col"))],
          row = factor(df$.row, levels = rownames(bm)), column = factor(df$.col, levels = colnames(bm))
        )
      }
    }
  }
  SummarizedExperiment::rowData(se) <- rd
  SummarizedExperiment::colData(se) <- cd
  ids[names(roles)] <- roles
  suppressWarnings(set_SE_identifiers(se, ids))
}
