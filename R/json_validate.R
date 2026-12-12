#' Validate JSON against a schema.
#'
#' Validate JSON describing an object against a schema.
#'
#' @details This is most often used to validate JSON
#' before passing it in as a document to an ElasticSearch index.
#'
#' @param json String of JSON in memory.
#' @param schema_path String of the schema to validate against.
#' @keywords json_validate
#'
#' @return Boolean of whether or not JSON successfully validated.
#'
#' @examples
#' json <- '{}'
#'
#' @export
validate_json <- function(json, schema_path) {
  # asserts that should be valid regardless user data
  stopifnot(file.exists(schema_path))

  # status list returned by function

  # errors/issues dependent on the user data
  # let's start with the basic JSON validation
  vjson <- jsonlite::validate(json)
  stl <- if (!isTRUE(vjson)) {
    derror <-
      data.table::data.table(field = "-", message = attributes(vjson)[["err"]])
    list(error = "global JSON validation failed",
         exit_code = 1,
         derror = derror)
  } else {
    v <- jsonvalidate::json_validator(schema_path, engine = "ajv")
    dvjson <- v(json,
                verbose = TRUE,
                greedy = TRUE,
                error = FALSE)

    if (!isTRUE(dvjson)) {
      list(error = "JSON validation of data model failed",
           exit_code = 2,
           derror = attributes(dvjson)[["errors"]])
    } else {
      list(error = NULL,
           exit_code = 0,
           derror = NULL)
    }
  }

  st <- stl$exit_code == 0

  attributes(st) <- stl
  st
}

#' Validate MAE against a schema.
#'
#' Validate MAE object against a schema.
#' The MAE level is validated against the \code{mae} schema and each experiment against the
#' \code{se} schema.
#'
#' The \code{experiment_names} enum of the \code{mae} schema is the list of the file. An
#' experiment type that is registered in the session (see \code{\link{register_experiment_type}})
#' is added to it at run time, so that the schema file and \code{\link{validate_MAE}} accept the
#' same experiment names; with nothing registered the file is used as it is.
#'
#' @param mae MultiAssayExperiment object
#' @param schema_package string name of the package with JSON schema files
#' @param schema_dir_path path to the dir with JSON schema files
#' @param schema named charvec with filenames of schemas to validate against.
#' @keywords json_convert
#'
#' @return A named list of verdicts, always a list, also when everything is valid: \code{mae} is the
#' verdict of the MAE level and \code{experiment:<name>} the verdict of each experiment. Each verdict
#' is \code{TRUE} or \code{FALSE} and carries the attributes of \code{\link{validate_json}}. The MAE
#' and all its experiments are valid when every entry is \code{TRUE}, which
#' \code{all(vapply(res, isTRUE, logical(1)))} tells for a result \code{res}. An input that is not
#' a MAE, or a schema that cannot be read, is an error.
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_small.qs2")
#' res <- validate_mae_with_schema(mae)
#' res[["mae"]]
#' all(vapply(res, isTRUE, logical(1)))
#'
#' @export
validate_mae_with_schema <-
  function(mae,
           schema_package = Sys.getenv("SCHEMA_PACKAGE", "gDRutils"),
           schema_dir_path = Sys.getenv("SCHEMA_DIR_PATH", "schemas"),
           schema = c(se = "se.json", mae = "mae.json")) {

    checkmate::assert_class(mae, "MultiAssayExperiment")
    checkmate::assert_string(schema_package)
    checkmate::assert_character(schema_dir_path)
    checkmate::assert_character(schema, names = "unique")

    schema_dir_apath <- system.file(package = schema_package, schema_dir_path)
    checkmate::assert_directory_exists(schema_dir_apath)

    experiments <- names(mae)

    # firstly convert mae to json
    ljson <- convert_mae_to_json(mae)

    # validate on the mae level

    mae_schema_file <- file.path(schema_dir_apath, schema[["mae"]])
    mae_schema_path <- .mae_schema_with_registered_types(mae_schema_file)
    if (!identical(mae_schema_path, mae_schema_file)) {
      on.exit(unlink(mae_schema_path), add = TRUE)
    }
    mtl <-
      list(mae = validate_json(ljson[["mae"]], mae_schema_path))

    # validate se experiments
    se_schema_path <- file.path(schema_dir_apath, schema[["se"]])
    stl <- lapply(experiments, function(x) {
      validate_json(ljson[["se"]][[x]], se_schema_path)
    })
    names(stl) <- paste0("experiment:", experiments)

    # always the list of verdicts, valid or not: callers read res$mae and the experiment entries
    c(mtl, stl)
  }


# The schema file lists the names of the built-in experiment types. A type that is registered in
# the session (register_experiment_type()) is added to that list, at the MAE level only: the SE
# level and the content of an experiment are not judged by the registry. With nothing registered
# the file is used as it is, so the verdict on the built-in types is the one of the file.
#
# Returns the path of the schema to use. With a registered type that is a copy of the file with the
# longer list, and the caller removes it when it differs from `schema_path`:
#   - written with jsonlite at full precision and with a JSON null kept as null, so that the copy
#     means what the file means (the parsed copy equals the parsed file except for the list);
#   - in the temporary directory, unless the schema refers to other files ("$ref" that does not
#     start with "#"): such a reference is relative to the directory of the file, so the copy is
#     written next to the original when that directory is writable;
#   - when it is not writable, the file itself is returned and a warning says that the registered
#     types were not added.
# A reference inside the file ("#/definitions/...") is kept by the copy and needs no care.
#' @noRd
.mae_schema_with_registered_types <- function(schema_path) {
  registered <- setdiff(names(get_experiment_types()), .builtin_experiment_types())
  if (!length(registered)) {
    return(schema_path)
  }
  sch <- jsonlite::read_json(schema_path)
  enum <- sch[["properties"]][["experiment_names"]][["items"]][["enum"]]
  if (is.null(enum)) {
    return(schema_path)
  }
  sch[["properties"]][["experiment_names"]][["items"]][["enum"]] <-
    as.list(union(unlist(enum), registered))
  out_dir <- tempdir()
  if (.schema_has_external_ref(sch)) {
    out_dir <- dirname(schema_path)
    if (file.access(out_dir, 2L) != 0L) {
      warning(sprintf(paste0("The schema '%s' refers to other files and its directory is not writable, so the ",
                             "registered experiment type(s) %s are not added to the list of experiment names: ",
                             "the schema is used as it is"),
                      schema_path, toString(sQuote(registered, FALSE))), call. = FALSE)
      return(schema_path)
    }
  }
  out <- tempfile(pattern = "gDR_mae_schema_", tmpdir = out_dir, fileext = ".json")
  jsonlite::write_json(sch, out, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
  out
}

# does a parsed schema hold a "$ref" that points outside the file?
#' @noRd
.schema_has_external_ref <- function(x) {
  if (!is.list(x)) {
    return(FALSE)
  }
  refs <- unlist(x[names(x) == "$ref"], use.names = FALSE)
  any(!startsWith(as.character(refs), "#")) ||
    any(vapply(x, .schema_has_external_ref, logical(1), USE.NAMES = FALSE))
}
