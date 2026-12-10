####
# Experiment-type registry
####
#
# One record per experiment type. The built-in records live in inst/extdata/experiment_types.json
# and are read on first use, never in .onLoad(), like the fit profiles (R/fit_profiles.R). They are
# held in a package-local environment so that a session can add types of its own.
#
# A record is a plain list of strings, flags and lists of strings, so that it serializes to JSON
# and, later, to the metadata of an object. Its fields (schema_version 1):
#   schema_version     integer; bumped when the layout of the record changes
#   name               string; the name of the experiment in a MultiAssayExperiment
#   key                string; the short name (sa, combo, ...); accepted wherever a name is
#   status             "live" or "legacy" (legacy: keeps old objects valid, no pipeline behaviour)
#   group              string; the experiment group (derived list of get_experiment_groups())
#   description        string
#   nested_roles       character; identifier ROLES (keys of IDENTIFIERS_LIST) that index the rows
#                      inside each BumpyMatrix cell; never column names
#   layouts            NULL or list(attribute, values, per): a property of the rows of one
#                      experiment (the label of get_combo_layout()), not a second type
#   assays             list by stage (raw, controls, normalized, averaged, metrics, other)
#   required_assays    character; what the validators demand (a subset of the assays, except for a
#                      record that lists "required_assays_subset_of_assays" in invariant_exceptions)
#   required_metadata  character; metadata names the validators demand
#   partner_drug_allowed  flag; may the rows carry a partner drug (the single-agent content check)
#   fit_profiles       character; names in the fit-profile registry
#   profiles           NULL for a built-in; for a registered type the BODIES of its fit profiles, so
#                      that an object can carry them (apply_fit() needs them in a fresh session)
#   normalizations     list of entries, one per normalization the type is analysed with: id (unique
#                      in the record, the value of normalization_type, for example "RV"), label (axis
#                      label), description, requires (character; the data it needs, empty if none),
#                      direction ("lower_is_stronger", "higher_is_stronger" or "none") and unit (the
#                      scale of the normalized value: "fraction", "percent", "dimensionless" or ""
#                      for not declared). Every slicing value of a fit profile of the type is
#                      declared here. Nothing reads the field yet; the fit helpers, the plots and the
#                      report will
#   metrics            list of entries, one per column of the Metrics assay the type declares: name,
#                      label, unit (a string, empty when not declared; the tokens "concentration",
#                      "log10(concentration)", "response" and "dimensionless" are reserved, see
#                      .EXPERIMENT_METRIC_UNIT_TOKENS), better ("lower", "higher" or "none": the
#                      direction of a stronger effect) and normalizations (character; the ids it applies
#                      to, empty for all of the record). A metric with the unit "response" applies only
#                      to normalizations that declare a unit. Nothing reads the field yet
#   report             flag; does the analysis report know the type
#   fixed_headers      character; headers of pipeline-created tables that are not roles and are not
#                      customizable
#   invariant_exceptions  character; the invariants of a record that this record breaks on purpose
#                      (a subset of .EXPERIMENT_INVARIANTS). Only a built-in record may list any: the
#                      built-in time-course record does. A registered type, and a record stored with an
#                      object, must keep every invariant.
#   steps              NULL until the step contract exists
#
# The record of a registered type can be stored in an object as an entry of three fields,
# schema_version, record_id and record (see .experiment_type_entry()). A built-in name is reserved:
# the registry's record always governs it, whatever an object carries (see .experiment_record_for()).
#
# Public API:
#   get_experiment_types()                 - all records
#   get_experiment_type(name)              - one record (by name or key)
#   register_experiment_type(name, ...)    - add a type for the session
#   unregister_experiment_type(name)       - remove a registered type
#   with_experiment_types(code)            - run code, then restore the registry

.EXPERIMENT_RECORD_VERSION <- 1L
.EXPERIMENT_STAGES <- c("raw", "controls", "normalized", "averaged", "metrics", "other")
.EXPERIMENT_STATUSES <- c("live", "legacy")
.EXPERIMENT_FIXED_HEADERS <- c("normalization_type", "fit_source", "ReadoutValue")
.EXPERIMENT_DEFAULT_METADATA <- c("experiment_metadata", "Keys")
# The invariants of a record that a built-in record may break on purpose and name in
# invariant_exceptions, so that a consistency test knows which disagreement is intended:
#   required_assays_subset_of_assays    every required assay is a declared assay
#   fit_profile_input_assays_declared   the input assay of every fit profile is a declared assay
.EXPERIMENT_INVARIANTS <- c("required_assays_subset_of_assays", "fit_profile_input_assays_declared")
# the closed vocabularies of the fields of a normalization and of a metric
.EXPERIMENT_NORMALIZATION_DIRECTIONS <- c("lower_is_stronger", "higher_is_stronger", "none")
.EXPERIMENT_METRIC_BETTER <- c("lower", "higher", "none")
# The unit of a normalization is the scale of the normalized value: "fraction" (1 means no change from
# the control; shown as percent by multiplying by 100), "percent" (100 means no change), "dimensionless"
# (any other index) or "" (not declared: the default of a registered type, never assumed).
.EXPERIMENT_NORMALIZATION_UNITS <- c("fraction", "percent", "dimensionless", "")
# The unit of a metric is a free string, with four reserved tokens that a consumer resolves later:
#   concentration         the concentration unit of the drug (the per-drug unit record)
#   log10(concentration)  the log10 of that
#   response              the unit of the normalization the metric applies to
#   dimensionless         a pure number (a Hill coefficient, a count, a probability)
# "" means not declared.
.EXPERIMENT_METRIC_UNIT_TOKENS <- c("concentration", "log10(concentration)", "response", "dimensionless")
# the character fields of a record that are written as JSON arrays whatever their length
.EXPERIMENT_ARRAY_FIELDS <- c("nested_roles", "required_assays", "required_metadata", "fit_profiles",
                              "fixed_headers", "invariant_exceptions")

# the environment that holds the records and the state that says what is built in; unique
# names, not shared with the other registries of the package
.experiment_type_env <- new.env(parent = emptyenv())
.experiment_type_state <- new.env(parent = emptyenv())


####
# Reading the built-in records
####

# Read on first use, with an explicit flag (not "is the environment empty"), as the fit-profile
# registry does: register_experiment_type() can run before anything else reads.
#' @noRd
.ensure_experiment_types <- function() {
  if (!isTRUE(.experiment_type_state$loaded)) {
    path <- system.file("extdata", "experiment_types.json", package = "gDRutils", mustWork = TRUE)
    types <- jsonlite::read_json(path)[["experiment_types"]]
    records <- lapply(types, .normalize_experiment_record)
    for (nm in names(records)) {
      .assert_experiment_record(records[[nm]])
      .assert_required_assays_declared(records[[nm]])
      .experiment_type_env[[nm]] <- records[[nm]]
    }
    .experiment_type_state$builtin <- names(records)
    .experiment_type_state$order <- character(0)
    .experiment_type_state$loaded <- TRUE
  }
  invisible(NULL)
}

# All records in a stable order: the built-ins in the order of the file, then the registered
# types in the order of registration.
#' @noRd
.experiment_records <- function() {
  .ensure_experiment_types()
  nms <- c(.experiment_type_state$builtin, .experiment_type_state$order)
  stats::setNames(lapply(nms, function(nm) .experiment_type_env[[nm]]), nms)
}

#' @noRd
.builtin_experiment_types <- function() {
  .ensure_experiment_types()
  .experiment_type_state$builtin
}

# The name of the type that `x` (a name or a key) stands for, NA if there is none.
#' @noRd
.experiment_type_name <- function(x) {
  recs <- .experiment_records()
  keys <- vapply(recs, function(r) r[["key"]], character(1))
  if (x %in% names(recs)) {
    x
  } else if (x %in% keys) {
    names(recs)[match(x, keys)]
  } else {
    NA_character_
  }
}


####
# Records: building, normalizing, checking
####

# as.character(unlist(x)): jsonlite::read_json() gives lists of one-element lists for arrays
#' @noRd
.as_chr <- function(x) as.character(unlist(x))

# Every field is named in the call, so that a NULL field stays in the list.
#' @noRd
.new_experiment_record <- function(name,
                                   key,
                                   status = "live",
                                   group = name,
                                   description = "",
                                   nested_roles,
                                   layouts = NULL,
                                   assays,
                                   required_assays,
                                   required_metadata = .EXPERIMENT_DEFAULT_METADATA,
                                   partner_drug_allowed = FALSE,
                                   fit_profiles,
                                   profiles = NULL,
                                   normalizations,
                                   metrics,
                                   report = FALSE,
                                   fixed_headers = .EXPERIMENT_FIXED_HEADERS,
                                   invariant_exceptions = character(0)) {
  list(
    schema_version = .EXPERIMENT_RECORD_VERSION,
    name = name,
    key = key,
    status = status,
    group = group,
    description = description,
    nested_roles = nested_roles,
    layouts = layouts,
    assays = assays,
    required_assays = required_assays,
    required_metadata = required_metadata,
    partner_drug_allowed = partner_drug_allowed,
    fit_profiles = fit_profiles,
    profiles = profiles,
    normalizations = normalizations,
    metrics = metrics,
    report = report,
    fixed_headers = fixed_headers,
    invariant_exceptions = invariant_exceptions,
    steps = NULL
  )
}

# The record in canonical form (character vectors, all six stages, one field order) from what
# read_json()/fromJSON(simplifyVector = FALSE) or a caller gave. A field that is not part of the
# record is dropped, so that a record written by a later minor version is still read. The record
# is checked by .assert_experiment_record(), not here.
#' @noRd
.normalize_experiment_record <- function(x) {
  checkmate::assert_list(x, names = "unique", .var.name = "experiment type record")
  missing_fields <- setdiff(c("name", "key", "group", "nested_roles", "assays", "required_assays",
                              "fit_profiles", "normalizations", "metrics"), names(x))
  if (length(missing_fields)) {
    stop(sprintf("The experiment type record lacks the field(s) %s", toString(sQuote(missing_fields, FALSE))),
         call. = FALSE)
  }
  layouts <- x[["layouts"]]
  if (!is.null(layouts)) {
    layouts <- list(
      attribute = layouts[["attribute"]],
      values = .as_chr(layouts[["values"]]),
      per = layouts[["per"]] %||% ""
    )
  }
  profiles <- x[["profiles"]]
  if (!is.null(profiles)) {
    profiles <- lapply(profiles, .normalize_profile_body)
  }
  assays <- stats::setNames(
    lapply(.EXPERIMENT_STAGES, function(s) .as_chr(x[["assays"]][[s]])),
    .EXPERIMENT_STAGES
  )
  .new_experiment_record(
    name = x[["name"]],
    key = x[["key"]],
    status = x[["status"]] %||% "live",
    group = x[["group"]],
    description = x[["description"]] %||% "",
    nested_roles = .as_chr(x[["nested_roles"]]),
    layouts = layouts,
    assays = assays,
    required_assays = .as_chr(x[["required_assays"]]),
    required_metadata = .as_chr(x[["required_metadata"]] %||% .EXPERIMENT_DEFAULT_METADATA),
    partner_drug_allowed = x[["partner_drug_allowed"]] %||% FALSE,
    fit_profiles = .as_chr(x[["fit_profiles"]]),
    profiles = profiles,
    normalizations = .normalize_entry_list(x[["normalizations"]], "normalizations", .normalize_normalization),
    metrics = .normalize_entry_list(x[["metrics"]], "metrics", .normalize_metric),
    report = x[["report"]] %||% FALSE,
    fixed_headers = .as_chr(x[["fixed_headers"]] %||% .EXPERIMENT_FIXED_HEADERS),
    invariant_exceptions = .as_chr(x[["invariant_exceptions"]])
  )
}

# The entries of `normalizations` or `metrics` in canonical form: an unnamed list with one named list
# per entry (from a caller, or from read_json()/fromJSON(simplifyVector = FALSE)). What an entry holds
# is checked by .assert_experiment_record(), not here.
#' @noRd
.normalize_entry_list <- function(x, what, normalize_entry) {
  if (!is.list(x) || !is.null(names(x))) {
    stop(sprintf(paste0("'%s' must be a list of entries, one list per entry (for a single entry: ",
                        "%s = list(list(...)))"), what, what), call. = FALSE)
  }
  lapply(x, normalize_entry)
}

# One normalization: id, label, description, requires, direction, unit. A missing id or label stays NULL
# and is refused by .assert_experiment_record(), with a message that says which entry lacks it.
#' @noRd
.normalize_normalization <- function(x) {
  if (!is.list(x) || is.null(names(x))) {
    stop("Every entry of 'normalizations' must be a named list with at least the fields id and label, ",
         "for example list(id = \"EI\", label = \"Enzyme inhibition\")", call. = FALSE)
  }
  list(
    id = x[["id"]],
    label = x[["label"]],
    description = x[["description"]] %||% "",
    requires = .as_chr(x[["requires"]]),
    direction = x[["direction"]] %||% "none",
    unit = x[["unit"]] %||% ""
  )
}

# One metric: name, label, unit, better, normalizations (the ids it applies to; empty for all).
#' @noRd
.normalize_metric <- function(x) {
  if (!is.list(x) || is.null(names(x))) {
    stop("Every entry of 'metrics' must be a named list with at least the fields name and label, ",
         "for example list(name = \"xc50\", label = \"IC50\", unit = \"concentration\", better = \"lower\")",
         call. = FALSE)
  }
  list(
    name = x[["name"]],
    label = x[["label"]],
    unit = x[["unit"]] %||% "",
    better = x[["better"]] %||% "none",
    normalizations = .as_chr(x[["normalizations"]])
  )
}

# The normalizations a type gets when it declares none: the slicing values of its fit profiles, in
# the order of the profiles, each id once, with its id as label, no requirement and no unit. `profiles` are
# the fit profiles (get_fit_profile()) by name. A profile with no slicing values (all values found
# in the data) declares nothing.
#' @noRd
.derive_normalizations <- function(profiles) {
  out <- list()
  for (p in names(profiles)) {
    for (id in profiles[[p]][["slicing_values"]]) {
      if (!id %in% names(out)) {
        out[[id]] <- list(
          id = id,
          label = id,
          description = sprintf("Declared by the slicing values of the fit profile '%s'", p),
          requires = character(0),
          direction = "none",
          unit = ""
        )
      }
    }
  }
  unname(out)
}

# The fields of a fit profile, as .load_fit_profiles() builds them.
#' @noRd
.normalize_profile_body <- function(p) {
  sv <- p[["slicing_values"]]
  list(
    slicing_cols = .as_chr(p[["slicing_cols"]]),
    slicing_values = if (length(sv) == 0L) NULL else .as_chr(sv),
    input_assay = p[["input_assay"]],
    nested_cols = .as_chr(p[["nested_cols"]]),
    nested_cols_note = p[["nested_cols_note"]] %||% "",
    description = p[["description"]] %||% ""
  )
}

# The identifier roles: the closed list of keys of the identifier list.
#' @noRd
.assert_identifier_roles <- function(roles, what = "nested_roles") {
  checkmate::assert_character(roles, min.len = 1L, any.missing = FALSE, unique = TRUE, .var.name = what)
  bad <- setdiff(roles, names(IDENTIFIERS_LIST))
  if (length(bad)) {
    stop(sprintf(
      paste0("'%s' must hold identifier roles, not column names; %s is not a role. ",
             "A role is mapped to a column name with set_env_identifier(). Valid roles: %s"),
      what, toString(sQuote(bad, FALSE)), toString(names(IDENTIFIERS_LIST))
    ), call. = FALSE)
  }
  invisible(roles)
}

# The shape of a normalized record. What depends on the registry (a reserved name, a free key,
# a fit profile that exists) is checked by register_experiment_type().
#' @noRd
.assert_experiment_record <- function(rec) {
  no_space <- "^[^[:space:]]+$"
  checkmate::assert_string(rec[["name"]], min.chars = 1L, pattern = no_space, .var.name = "name")
  checkmate::assert_string(rec[["key"]], min.chars = 1L, pattern = no_space, .var.name = "key")
  checkmate::assert_choice(rec[["status"]], .EXPERIMENT_STATUSES, .var.name = "status")
  checkmate::assert_string(rec[["group"]], min.chars = 1L, .var.name = "group")
  checkmate::assert_string(rec[["description"]], .var.name = "description")
  .assert_identifier_roles(rec[["nested_roles"]])
  checkmate::assert_list(rec[["assays"]], types = "character", names = "unique", .var.name = "assays")
  checkmate::assert_names(names(rec[["assays"]]), must.include = .EXPERIMENT_STAGES,
                          subset.of = .EXPERIMENT_STAGES, .var.name = "names(assays)")
  all_assays <- unlist(rec[["assays"]], use.names = FALSE)
  checkmate::assert_character(all_assays, min.len = 1L, any.missing = FALSE, min.chars = 1L, unique = TRUE,
                              .var.name = "assays (every assay in one stage, at least one assay)")
  checkmate::assert_character(rec[["required_assays"]], any.missing = FALSE, min.chars = 1L, unique = TRUE,
                              .var.name = "required_assays")
  checkmate::assert_character(rec[["required_metadata"]], any.missing = FALSE, min.chars = 1L, unique = TRUE,
                              .var.name = "required_metadata")
  checkmate::assert_flag(rec[["partner_drug_allowed"]], .var.name = "partner_drug_allowed")
  checkmate::assert_character(rec[["fit_profiles"]], min.len = 1L, any.missing = FALSE, min.chars = 1L,
                              unique = TRUE, .var.name = "fit_profiles")
  checkmate::assert_flag(rec[["report"]], .var.name = "report")
  checkmate::assert_character(rec[["fixed_headers"]], any.missing = FALSE, .var.name = "fixed_headers")
  checkmate::assert_character(rec[["invariant_exceptions"]], any.missing = FALSE, unique = TRUE,
                              .var.name = "invariant_exceptions")
  checkmate::assert_subset(rec[["invariant_exceptions"]], .EXPERIMENT_INVARIANTS,
                           .var.name = "invariant_exceptions")
  .assert_normalizations(rec[["normalizations"]])
  .assert_metrics(rec[["metrics"]], rec[["normalizations"]])
  layouts <- rec[["layouts"]]
  if (!is.null(layouts)) {
    checkmate::assert_list(layouts, names = "unique", .var.name = "layouts")
    checkmate::assert_names(names(layouts), permutation.of = c("attribute", "values", "per"),
                            .var.name = "names(layouts)")
    checkmate::assert_string(layouts[["attribute"]], min.chars = 1L, .var.name = "layouts$attribute")
    checkmate::assert_character(layouts[["values"]], min.len = 1L, any.missing = FALSE, unique = TRUE,
                                .var.name = "layouts$values")
    checkmate::assert_string(layouts[["per"]], .var.name = "layouts$per")
  }
  profiles <- rec[["profiles"]]
  if (!is.null(profiles)) {
    checkmate::assert_list(profiles, names = "unique", .var.name = "profiles")
    checkmate::assert_subset(rec[["fit_profiles"]], names(profiles), .var.name = "fit_profiles (a body for each)")
  }
  invisible(rec)
}

# The normalizations of a record: every entry has an id and a label, the ids are unique, and the other
# fields (the unit among them) have the shape and the vocabulary of the layout. The id is the value of
# normalization_type in the assays, so it is a string without spaces, like the name of a type.
#' @noRd
.assert_normalizations <- function(norms) {
  for (i in seq_along(norms)) {
    n <- norms[[i]]
    if (!checkmate::test_string(n[["id"]], min.chars = 1L, pattern = "^[^[:space:]]+$")) {
      stop(sprintf(paste0("normalizations[[%d]] has no usable id (%s): every normalization needs an id, a string ",
                          "without spaces such as 'RV', and a label"),
                   i, if (is.null(n[["id"]])) "missing" else deparse(n[["id"]])), call. = FALSE)
    }
    id <- n[["id"]]
    if (!checkmate::test_string(n[["label"]], min.chars = 1L)) {
      stop(sprintf(paste0("The normalization '%s' has no label: every normalization needs an id and a label ",
                          "(the label of an axis, such as 'Relative Viability')"), id), call. = FALSE)
    }
    what <- function(field) sprintf("normalizations '%s': %s", id, field)
    checkmate::assert_string(n[["description"]], .var.name = what("description"))
    checkmate::assert_character(n[["requires"]], any.missing = FALSE, min.chars = 1L, unique = TRUE,
                                .var.name = what("requires"))
    checkmate::assert_choice(n[["direction"]], .EXPERIMENT_NORMALIZATION_DIRECTIONS, .var.name = what("direction"))
    if (!checkmate::test_choice(n[["unit"]], .EXPERIMENT_NORMALIZATION_UNITS)) {
      stop(sprintf(paste0("The normalization '%s' has the unit %s, which is not in the vocabulary: use %s, or ",
                          "'' for a unit that is not declared"),
                   id, if (checkmate::test_string(n[["unit"]])) sQuote(n[["unit"]], FALSE) else deparse(n[["unit"]]),
                   toString(sQuote(setdiff(.EXPERIMENT_NORMALIZATION_UNITS, ""), FALSE))), call. = FALSE)
    }
  }
  ids <- vapply(norms, function(n) n[["id"]], character(1))
  if (anyDuplicated(ids)) {
    stop(sprintf("The ids of the normalizations must be unique; %s is declared more than once",
                 toString(sQuote(unique(ids[duplicated(ids)]), FALSE))), call. = FALSE)
  }
  invisible(norms)
}

# The metrics of a record: every entry has a name and a label, the names are unique, `better` is in
# its vocabulary, a metric that names the normalizations it applies to names declared ones, and a metric
# with the unit "response" applies only to normalizations that declare a unit (the unit of "response" is
# the unit of the normalization). `normalizations` are the normalizations of the record.
#' @noRd
.assert_metrics <- function(metrics, normalizations) {
  normalization_ids <- vapply(normalizations, function(n) n[["id"]], character(1))
  normalization_units <- stats::setNames(vapply(normalizations, function(n) n[["unit"]], character(1)),
                                         normalization_ids)
  for (i in seq_along(metrics)) {
    m <- metrics[[i]]
    if (!checkmate::test_string(m[["name"]], min.chars = 1L, pattern = "^[^[:space:]]+$")) {
      stop(sprintf(paste0("metrics[[%d]] has no usable name (%s): every metric needs a name, the name of its ",
                          "column in the Metrics assay, and a label"),
                   i, if (is.null(m[["name"]])) "missing" else deparse(m[["name"]])), call. = FALSE)
    }
    name <- m[["name"]]
    if (!checkmate::test_string(m[["label"]], min.chars = 1L)) {
      stop(sprintf("The metric '%s' has no label: every metric needs a name and a label", name), call. = FALSE)
    }
    what <- function(field) sprintf("metrics '%s': %s", name, field)
    checkmate::assert_string(m[["unit"]], .var.name = what("unit"))
    checkmate::assert_choice(m[["better"]], .EXPERIMENT_METRIC_BETTER, .var.name = what("better"))
    checkmate::assert_character(m[["normalizations"]], any.missing = FALSE, min.chars = 1L, unique = TRUE,
                                .var.name = what("normalizations"))
    unknown <- setdiff(m[["normalizations"]], normalization_ids)
    if (length(unknown)) {
      stop(sprintf(paste0("The metric '%s' applies to the normalization(s) %s, which the record does not ",
                          "declare (declared: %s)"),
                   name, toString(sQuote(unknown, FALSE)),
                   if (length(normalization_ids)) toString(normalization_ids) else "none"), call. = FALSE)
    }
    .assert_response_unit_declared(m, normalization_units)
  }
  metric_names <- vapply(metrics, function(m) m[["name"]], character(1))
  if (anyDuplicated(metric_names)) {
    stop(sprintf("The names of the metrics must be unique; %s is declared more than once",
                 toString(sQuote(unique(metric_names[duplicated(metric_names)]), FALSE))), call. = FALSE)
  }
  invisible(metrics)
}

# A metric with the unit "response" has the unit of the normalization it applies to (all the
# normalizations of the record when it names none), so every one of them must declare a unit. A record
# without a normalization has no unit for "response" to stand for, which is refused as well.
# `normalization_units` are the units of the normalizations of the record, named by id.
#' @noRd
.assert_response_unit_declared <- function(metric, normalization_units) {
  if (!identical(metric[["unit"]], "response")) {
    return(invisible(metric))
  }
  applies_to <- if (length(metric[["normalizations"]])) metric[["normalizations"]] else names(normalization_units)
  if (!length(applies_to)) {
    stop(sprintf(paste0("The metric '%s' has the unit 'response', the unit of the normalization it applies to, ",
                        "but the record declares no normalization"), metric[["name"]]), call. = FALSE)
  }
  undeclared <- applies_to[!nzchar(normalization_units[applies_to])]
  if (length(undeclared)) {
    stop(sprintf(paste0("The metric '%s' has the unit 'response', the unit of the normalization it applies to, but ",
                        "the normalization(s) %s declare no unit. Declare a unit for each (%s), or give the metric ",
                        "another unit"),
                 metric[["name"]], toString(sQuote(undeclared, FALSE)),
                 toString(sQuote(setdiff(.EXPERIMENT_NORMALIZATION_UNITS, ""), FALSE))), call. = FALSE)
  }
  invisible(metric)
}

# Every slicing value of every fit profile of the record is a declared normalization: the fit
# helpers slice the assays by these values, so a value that is not declared would be a normalization
# nobody described. The slicing values come from the bodies of the profiles that a record carries (a
# registered type and a stored record always carry them).
#' @noRd
.assert_slicing_values_declared <- function(rec) {
  declared <- vapply(rec[["normalizations"]], function(n) n[["id"]], character(1))
  for (p in rec[["fit_profiles"]]) {
    values <- rec[["profiles"]][[p]][["slicing_values"]]
    missing <- setdiff(values, declared)
    if (length(missing)) {
      stop(sprintf(paste0("The fit profile '%s' slices by %s, but the normalization(s) %s are not declared in ",
                          "'normalizations' of '%s' (declared: %s). Declare each one with an id and a label, or ",
                          "leave 'normalizations' NULL to derive them from the fit profiles"),
                   p, toString(sQuote(values, FALSE)), toString(sQuote(missing, FALSE)), rec[["name"]],
                   if (length(declared)) toString(declared) else "none"), call. = FALSE)
    }
  }
  invisible(rec)
}

# Every required assay is a declared assay, unless the record says on purpose that it is not
# (the built-in time-course record).
#' @noRd
.assert_required_assays_declared <- function(rec) {
  if (!"required_assays_subset_of_assays" %in% rec[["invariant_exceptions"]]) {
    checkmate::assert_subset(rec[["required_assays"]], unlist(rec[["assays"]], use.names = FALSE),
                             .var.name = "required_assays (a subset of the assays)")
  }
  invisible(rec)
}

# The name and key of a record must not be the name or key of another type: a name and a key are
# accepted in the same places. `others` are the records of the registry except the record's own
# name (registering a name again replaces the earlier record).
#' @noRd
.assert_no_experiment_type_collision <- function(rec) {
  recs <- .experiment_records()
  others <- recs[setdiff(names(recs), rec[["name"]])]
  other_keys <- vapply(others, function(r) r[["key"]], character(1))
  taken <- c(names(others), other_keys)
  if (rec[["key"]] %in% taken || rec[["name"]] %in% other_keys) {
    stop(sprintf("The name '%s' and the key '%s' must not be the name or key of another experiment type (taken: %s)",
                 rec[["name"]], rec[["key"]], toString(unique(taken))), call. = FALSE)
  }
  invisible(rec)
}

# The rules of a record that is not built in: the ones register_experiment_type() applies, and the
# ones a record that an object carries must meet before it is read. One function, so that the two
# cannot drift apart:
#   - the shape of the record, with identifier roles and not column names;
#   - the name is not a built-in name, and the name and key collide with no other type;
#   - required_assays is a subset of assays; no invariant is broken on purpose (an exception is for
#     the built-in records);
#   - the bodies of the fit profiles are there, so that apply_fit() needs nothing from the session;
#   - every slicing value of a fit profile is a declared normalization.
#' @noRd
.assert_registrable_experiment_record <- function(rec) {
  .assert_experiment_record(rec)
  if (rec[["name"]] %in% .builtin_experiment_types()) {
    stop(sprintf("'%s' is a built-in experiment type and cannot be redefined. Built-in types: %s",
                 rec[["name"]], toString(.builtin_experiment_types())), call. = FALSE)
  }
  .assert_required_assays_declared(rec)
  if (length(rec[["invariant_exceptions"]])) {
    stop(sprintf("Only a built-in experiment type may break an invariant on purpose; '%s' lists %s",
                 rec[["name"]], toString(sQuote(rec[["invariant_exceptions"]], FALSE))), call. = FALSE)
  }
  if (is.null(rec[["profiles"]])) {
    stop(sprintf(paste0("The record of '%s' must carry the bodies of its fit profiles (%s): a record without ",
                        "them cannot be used by apply_fit() in a session that does not know the type"),
                 rec[["name"]], toString(rec[["fit_profiles"]])), call. = FALSE)
  }
  .assert_slicing_values_declared(rec)
  .assert_no_experiment_type_collision(rec)
  invisible(rec)
}


####
# Public API
####

#' Get the registered experiment types
#'
#' Returns the record of every experiment type known to the session: the built-in types
#' (single-agent, combination, co-dilution and time-course) and the types added with
#' \code{\link{register_experiment_type}}. A record declares a type once, for every function
#' that needs to know it: the name and short key, the group, the identifier roles that index
#' the rows inside each assay cell, the expected assays, the fit profiles and whether the
#' analysis report handles the type.
#'
#' The built-in records are read from \code{inst/extdata/experiment_types.json} the first time
#' they are needed. Co-dilution is a \emph{legacy} record: it keeps old objects valid and
#' \code{\link{get_supported_experiments}} returning its four names, and no step of the
#' pipeline treats it as a type of its own.
#'
#' @param status \code{NULL} for all records, or \code{"live"} and/or \code{"legacy"} to
#'   keep the records of that status.
#'
#' @return Named list of records, in the order of registration (built-ins first). See
#'   \code{\link{get_experiment_type}} for the fields of a record.
#'
#' @examples
#' names(get_experiment_types())
#' names(get_experiment_types(status = "live"))
#'
#' @seealso \code{\link{get_experiment_type}}, \code{\link{register_experiment_type}},
#'   \code{\link{get_supported_experiments}}
#' @export
get_experiment_types <- function(status = NULL) {
  checkmate::assert_subset(status, .EXPERIMENT_STATUSES)
  recs <- .experiment_records()
  if (!is.null(status)) {
    recs <- recs[vapply(recs, function(r) r[["status"]] %in% status, logical(1))]
  }
  recs
}


#' Get the record of one experiment type
#'
#' @param name string; the name (\code{"single-agent"}) or the key (\code{"sa"}) of the type.
#'
#' @return A named list, the record of the type. It holds plain strings, flags and lists of
#' strings, so it converts to JSON and back. Its fields are
#' \describe{
#'   \item{\code{schema_version}}{Integer; the version of the layout of the record.}
#'   \item{\code{name}, \code{key}}{The name of the experiment in a
#'     \code{MultiAssayExperiment} and its short key.}
#'   \item{\code{status}}{\code{"live"}, or \code{"legacy"} for a type that only keeps old
#'     objects valid.}
#'   \item{\code{group}}{The experiment group, see \code{\link{get_experiment_groups}}.}
#'   \item{\code{description}}{Human-readable description.}
#'   \item{\code{nested_roles}}{Identifier \emph{roles} (keys of
#'     \code{names(get_default_identifiers())}) that index the rows inside each assay cell.
#'     A role is mapped to a column name by \code{\link{get_env_identifiers}}, so a record
#'     never holds a column name.}
#'   \item{\code{layouts}}{\code{NULL}, or \code{attribute}, \code{values} and \code{per}: a
#'     label that tells apart layouts inside one experiment (for combination, the label of
#'     \code{\link{get_combo_layout}}).}
#'   \item{\code{assays}}{The assays the type has, by stage: \code{raw}, \code{controls},
#'     \code{normalized}, \code{averaged}, \code{metrics} and \code{other}.}
#'   \item{\code{required_assays}}{The assays the validators demand. A subset of
#'     \code{assays}, with one intended exception: the built-in \code{time-course} record
#'     requires \code{Normalized} and \code{Averaged}, the rule that \code{\link{validate_MAE}}
#'     applies to every type but single-agent, and declares \code{LogFoldChange}. The exception
#'     is named in \code{invariant_exceptions}; a registered type must keep the subset rule.}
#'   \item{\code{required_metadata}}{The metadata the validators demand.}
#'   \item{\code{partner_drug_allowed}}{May the rows carry a partner drug?}
#'   \item{\code{fit_profiles}}{Names of the fit profiles of the type, see
#'     \code{\link{get_fit_profile}}. The \code{input_assay} of a profile is normally one of the
#'     declared \code{assays}; the second profile of \code{time-course},
#'     \code{time-course-metrics}, reads \code{GrowthRates}, which is not declared: that assay
#'     lives in the separate SE that \code{fit_SE.timecourse()} builds, outside the
#'     \code{MultiAssayExperiment}.}
#'   \item{\code{profiles}}{\code{NULL} for a built-in type. For a registered type the bodies
#'     of its fit profiles as they were when the type was registered, so that a stored record
#'     is complete.}
#'   \item{\code{normalizations}}{The normalizations the type is analysed with, an unnamed
#'     list with one entry per normalization. An entry has \code{id} (unique in the record; the
#'     value of \code{normalization_type}, for example \code{"RV"}), \code{label} (the label of
#'     an axis), \code{description}, \code{requires} (a character vector of the data the
#'     normalization needs besides the readouts and the controls, for example
#'     \code{"cellline_ref_div_time"}, an identifier role where the data is an identifier; empty when
#'     it needs nothing more), \code{direction}
#'     (\code{"lower_is_stronger"}, \code{"higher_is_stronger"} or \code{"none"}: the direction
#'     of a stronger effect on the scale of the normalization) and \code{unit}, the scale of the
#'     normalized value: \code{"fraction"} (1 means no change from the control; shown as percent
#'     by multiplying by 100), \code{"percent"} (100 means no change), \code{"dimensionless"}
#'     (any other index) or \code{""} (not declared, the default of a registered type; a unit is
#'     never assumed). Every slicing value of a fit
#'     profile of the type is declared here. Use \code{\link{get_experiment_normalizations}} for
#'     the ids alone. A normalization that can be computed from alternative data lists in
#'     \code{requires} the data of the fallback and says in its \code{description} what the
#'     alternative is: \code{GR} uses the day 0 readouts when every well has one, and otherwise needs
#'     the reference division time of the cell line and the treatment duration. Nothing in the
#'     package reads the entries yet.}
#'   \item{\code{metrics}}{The columns of the \code{Metrics} assay that the type declares, an
#'     unnamed list with one entry per column. An entry has \code{name} (the name of the column,
#'     for example \code{"xc50"}), \code{label}, \code{unit} (a string, empty when not declared;
#'     see below for the four reserved tokens), \code{better} (\code{"lower"} or \code{"higher"}: the
#'     direction of a stronger effect; \code{"none"} for a value that does not measure the strength of an
#'     effect, such as a count or the quality of a fit) and \code{normalizations} (the ids of the normalizations
#'     the metric applies to; empty when it applies to all the normalizations of the record).
#'     The unit is a free string with four reserved tokens: \code{"concentration"} (the
#'     concentration unit of the drug, for example of \code{xc50} and \code{ec50}; a consumer
#'     resolves it from the unit that is stored for each drug),
#'     \code{"log10(concentration)"} (for \code{maxlog10Concentration}), \code{"response"} (the
#'     unit of the normalization the metric applies to) and \code{"dimensionless"} (a pure
#'     number such as \code{h}, \code{r2}, \code{p_value} or \code{N_conc}); \code{""} means not
#'     declared, for a text column and for a metric whose unit the code does not settle. A
#'     metric with the unit \code{"response"} applies only to normalizations that declare a
#'     unit. The built-in \code{x_AOC} and \code{x_AOC_range} are 1 minus a mean response, so they are
#'     on the scale of the response only for a normalization whose unit is \code{"fraction"}, and
#'     \code{x_AOC_range} is a mean over a fixed range of concentrations (\code{range_conc} of the fit,
#'     in the concentration unit of the data), so its value depends on that unit. The unit of
#'     \code{rss}, a sum of squares of the response, has no token and is left empty. Nothing in the
#'     package reads the entries yet.}
#'   \item{\code{report}}{Does the analysis report handle the type?}
#'   \item{\code{fixed_headers}}{Headers of tables the pipeline creates that are not
#'     identifier roles and cannot be customized.}
#'   \item{\code{invariant_exceptions}}{The invariants of a record that this record breaks
#'     on purpose, from \code{"required_assays_subset_of_assays"} (a required assay that is not a
#'     declared assay) and \code{"fit_profile_input_assays_declared"} (a fit profile that reads an
#'     assay that is not declared). Empty for every record but the built-in \code{time-course}
#'     record, which lists both. A consistency test reads this field to tell an intended
#'     disagreement from a mistake. Only a built-in record may list an exception.}
#'   \item{\code{steps}}{\code{NULL}; reserved for the step functions of a type.}
#' }
#' Stops, and lists the valid names, if the type does not exist.
#'
#' @section JSON form of a record:
#' A record is exported to JSON in one shape, the one of the file
#' \code{inst/extdata/experiment_types.json}: every character field (\code{nested_roles},
#' \code{required_assays}, \code{required_metadata}, \code{fit_profiles},
#' \code{fixed_headers}, \code{invariant_exceptions}, each stage of \code{assays},
#' \code{layouts$values}, the \code{requires} of every normalization, the
#' \code{normalizations} of every metric and the \code{slicing_cols}, \code{slicing_values} and
#' \code{nested_cols} of a profile body) is a JSON array, whether it holds one element or
#' several, so that a consumer outside R sees one type per field. \code{normalizations} and
#' \code{metrics} are arrays of objects. Strings are strings, flags
#' are \code{true} or \code{false}, \code{schema_version} is a number and \code{NULL} is
#' \code{null}. The internal helper \code{gDRutils:::.experiment_record_json()} writes this
#' form (compact, the fields in the order above), and \code{gDRutils:::.experiment_entry_json()}
#' does the same for a stored entry. Do not use \code{jsonlite::toJSON(rec, auto_unbox = TRUE)}
#' alone: it writes a one-element vector as a string. Read a record back with
#' \code{jsonlite::fromJSON(json, simplifyVector = FALSE)}.
#'
#' The \code{record_id} of a stored record is the first 12 characters of the hexadecimal
#' xxhash64 digest (R package \pkg{digest}, \code{algo = "xxhash64"},
#' \code{serialize = FALSE}) of the UTF-8 bytes of that JSON, so a consumer that writes the same
#' JSON gets the same id. A stored record whose id does not match its content is refused.
#'
#' @examples
#' get_experiment_type("single-agent")$nested_roles
#' get_experiment_type("combo")$layouts
#' vapply(get_experiment_type("single-agent")$normalizations, function(n) n$label, character(1))
#'
#' @seealso \code{\link{get_experiment_types}}, \code{\link{register_experiment_type}},
#'   \code{\link{get_experiment_normalizations}}
#' @export
get_experiment_type <- function(name) {
  checkmate::assert_string(name)
  hit <- .experiment_type_name(name)
  if (is.na(hit)) {
    stop(.unknown_experiment_type_message(name), call. = FALSE)
  }
  .experiment_type_env[[hit]]
}

#' Get the normalizations of an experiment type
#'
#' Returns the ids of the normalizations that the record of an experiment type declares
#' (the \code{normalizations} field, see \code{\link{get_experiment_type}}): the values that
#' \code{normalization_type} takes in the assays of the type. The built-in cell-growth types
#' (single-agent, combination and co-dilution) declare \code{"RV"} (relative viability) and
#' \code{"GR"} (growth-rate inhibition value); time-course declares \code{"NGR"} (normalized
#' growth rate). A type registered with \code{\link{register_experiment_type}} declares its own,
#' or the slicing values of its fit profiles when it declares none.
#'
#' The function reads the declaration only: nothing else in the package uses it yet.
#'
#' @param name string; the name (\code{"single-agent"}) or the key (\code{"sa"}) of the type.
#'
#' @return A plain character vector with the ids in the order of the declaration, empty
#'   (\code{character(0)}) when the type declares no normalization. Stops, and lists the valid
#'   names, if the type does not exist.
#'
#' @examples
#' get_experiment_normalizations("single-agent")
#' get_experiment_normalizations("time-course")
#'
#' @seealso \code{\link{get_experiment_type}}, \code{\link{register_experiment_type}}
#' @export
get_experiment_normalizations <- function(name) {
  rec <- get_experiment_type(name)
  vapply(rec[["normalizations"]], function(n) n[["id"]], character(1))
}

#' @noRd
.unknown_experiment_type_message <- function(name) {
  recs <- .experiment_records()
  keys <- vapply(recs, function(r) r[["key"]], character(1))
  sprintf("Unknown experiment type '%s'. Valid names: %s (keys: %s)",
          name, toString(names(recs)), toString(keys))
}


#' Register an experiment type
#'
#' Declares a new experiment type for the current R session. The type is listed by
#' \code{\link{get_supported_experiments}} and \code{\link{get_experiment_groups}} and its
#' record is returned by \code{\link{get_experiment_type}}. Nothing is saved: register the
#' type again after restarting R. To register a type for the duration of one call, run
#' the registration inside \code{\link{with_experiment_types}}, which removes it on exit.
#'
#' Registration is per R session, and per process: a type registered in the main process is
#' not known to every worker. With \pkg{BiocParallel}, \code{MulticoreParam} workers are
#' forked from the main process and see the type; \code{SnowParam} workers are new R
#' processes that know the four built-in types only, so \code{\link{get_supported_experiments}}
#' and \code{\link{validate_MAE}} fail there for a registered type. Until the definitions are
#' resolved in the main process and handed to the workers, register the type in each worker
#' (or use \code{MulticoreParam}).
#'
#' The record names identifier \emph{roles}, not columns: \code{nested_roles} must be keys of
#' \code{names(get_default_identifiers())}, for example \code{"concentration"}. Users
#' map a role to the name of their own column with \code{\link{set_env_identifier}}.
#'
#' The names of the built-in types (see \code{\link{get_experiment_types}}) are reserved and
#' cannot be registered. A key must not be the name or key of another type, because a name
#' and a key are accepted in the same places. Registering a name again replaces the record
#' of the earlier registration.
#'
#' The fit profiles named in \code{fit_profiles} must exist
#' (\code{\link{register_fit_profile}}); their bodies are copied into the record, so a
#' record that is stored with an object does not depend on the session. A fit profile that
#' was registered for the type is not removed when \code{\link{with_experiment_types}}
#' exits (nor by \code{\link{unregister_experiment_type}}): the fit-profile registry is
#' separate and has neither a scoped form nor a function to remove a profile, so the profile
#' stays registered for the rest of the session (registering it again replaces it).
#'
#' A record declares the normalizations it is analysed with and the metrics it reports. Relative
#' viability (\code{"RV"}) and growth-rate inhibition (\code{"GR"}) make sense for cell-growth
#' screens only; a biochemical type needs its own, for example enzyme inhibition (\code{"EI"}),
#' as in the last example. With \code{normalizations = NULL} (the default) they are derived from
#' the \code{slicing_values} of the fit profiles named in \code{fit_profiles}, with the id as
#' label, no requirement and the direction \code{"none"}, and \code{metrics} stays empty. An
#' explicit list overrides: it must declare every slicing value of every fit profile of the type,
#' and a missing one is reported by name. The slicing values are read as normalization ids, as the
#' built-in fit profiles slice by \code{normalization_type}; a fit profile that slices by another
#' column has to have its values declared as well. An entry without an \code{id} or without a
#' \code{label} is refused, and the ids are unique. Nothing in the package reads the two fields
#' yet; the fit helpers, the plots and the report will.
#'
#' A normalization declares the scale of its value in \code{unit}: \code{"fraction"} (1 means no
#' change from the control), \code{"percent"} (100 means no change), \code{"dimensionless"} (any
#' other index) or \code{""} (not declared, the default: a unit is never assumed). A metric
#' declares its \code{unit} as a free string with four reserved tokens, \code{"concentration"},
#' \code{"log10(concentration)"}, \code{"response"} (the unit of the normalization the metric
#' applies to) and \code{"dimensionless"}; a metric with the unit \code{"response"} may apply only
#' to normalizations that declare a unit, and the error names the metric and the normalization.
#'
#' A record that is registered, and a record that an object carries, meet the same rules: the
#' name and the key collide with no other type (the built-in names and keys included),
#' \code{required_assays} is a subset of \code{assays}, the bodies of the fit profiles are
#' there, every slicing value of a fit profile is a declared normalization, the ids of the
#' normalizations and the names of the metrics are unique, and no invariant is broken on purpose
#' (see \code{invariant_exceptions} in \code{\link{get_experiment_type}}).
#'
#' @param name string; the name of the experiment in a \code{MultiAssayExperiment}.
#' @param key string; a short name, unique among the names and keys of all types.
#' @param nested_roles character; the identifier roles that index the rows inside each
#'   assay cell (for instance \code{"concentration"}).
#' @param assays named list of character vectors, the assays of the type by stage. Any of
#'   \code{raw}, \code{controls}, \code{normalized}, \code{averaged}, \code{metrics} and
#'   \code{other}; a stage left out has no assay.
#' @param fit_profiles character; names of existing fit profiles.
#' @param group string; the experiment group. Defaults to \code{name}.
#' @param required_assays character; the assays the validators demand, a subset of
#'   \code{assays} (a registered type has no exception to this rule). Defaults to the
#'   \code{normalized}, \code{averaged} and \code{metrics} assays.
#' @param required_metadata character; the metadata the validators demand. Defaults to
#'   \code{experiment_metadata} and \code{Keys}, as \code{\link{validate_SE}} asks for;
#'   leave \code{Keys} out for data that is built without \code{gDRcore}.
#' @param partner_drug_allowed flag; may the rows carry a partner drug?
#' @param layouts \code{NULL}, or a list of \code{attribute}, \code{values} and \code{per}
#'   that names the label which tells apart layouts inside the experiment.
#' @param report flag; does the analysis report handle the type?
#' @param description string; human-readable description.
#' @param normalizations \code{NULL}, or an unnamed list with one entry per normalization, each a
#'   list with \code{id} (a string without spaces, the value of \code{normalization_type}) and
#'   \code{label} (the label of an axis), and optionally \code{description} (a string, default
#'   empty), \code{requires} (a character vector of the data the normalization needs besides the
#'   readouts and the controls, default none), \code{direction} (\code{"lower_is_stronger"},
#'   \code{"higher_is_stronger"} or \code{"none"}, the default) and \code{unit}
#'   (\code{"fraction"}, \code{"percent"}, \code{"dimensionless"} or \code{""}, the default: not
#'   declared). \code{NULL} derives the
#'   normalizations from the slicing values of the fit profiles (see Details); a list, even an
#'   empty one, declares them and must cover every slicing value.
#' @param metrics \code{NULL} for no metric, or an unnamed list with one entry per column of the
#'   \code{Metrics} assay, each a list with \code{name} and \code{label}, and optionally
#'   \code{unit} (a string, default empty; the tokens \code{"concentration"},
#'   \code{"log10(concentration)"}, \code{"response"} and \code{"dimensionless"} are reserved),
#'   \code{better} (\code{"lower"}, \code{"higher"} or
#'   \code{"none"}, the default: the direction of a stronger effect) and \code{normalizations}
#'   (the ids of the normalizations the metric applies to, default all of the record).
#'
#' @return Invisibly, the record that was registered.
#'
#' @examples
#' with_experiment_types({
#'   register_fit_profile("biochemical", slicing_cols = "normalization_type",
#'                        input_assay = "Averaged")
#'   register_experiment_type(
#'     name = "biochemical", key = "bio",
#'     nested_roles = "concentration",
#'     assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
#'     fit_profiles = "biochemical"
#'   )
#'   get_supported_experiments()
#' })
#'
#' # A biochemical type with its own normalization, enzyme inhibition (EI), and two metrics. The
#' # slicing value of the fit profile is the id of the normalization.
#' with_experiment_types({
#'   register_fit_profile("enzyme-inhibition", slicing_cols = "normalization_type",
#'                        slicing_values = "EI", input_assay = "Averaged")
#'   register_experiment_type(
#'     name = "enzyme-inhibition", key = "ei",
#'     nested_roles = "concentration",
#'     assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
#'     fit_profiles = "enzyme-inhibition",
#'     normalizations = list(
#'       list(id = "EI", label = "Enzyme inhibition (percent)",
#'            description = "Inhibition of the enzyme activity relative to the uninhibited control",
#'            requires = "enzyme_activity_control", direction = "higher_is_stronger",
#'            unit = "percent")
#'     ),
#'     metrics = list(
#'       list(name = "xc50", label = "IC50", unit = "concentration", better = "lower"),
#'       list(name = "x_max", label = "Maximal inhibition", unit = "response", better = "higher",
#'            normalizations = "EI")
#'     )
#'   )
#'   get_experiment_normalizations("enzyme-inhibition")
#' })
#'
#' @seealso \code{\link{get_experiment_types}}, \code{\link{unregister_experiment_type}},
#'   \code{\link{with_experiment_types}}, \code{\link{get_experiment_normalizations}}
#' @export
register_experiment_type <- function(name,
                                     key,
                                     nested_roles,
                                     assays,
                                     fit_profiles,
                                     group = name,
                                     required_assays = NULL,
                                     required_metadata = c("experiment_metadata", "Keys"),
                                     partner_drug_allowed = FALSE,
                                     layouts = NULL,
                                     report = FALSE,
                                     description = "",
                                     normalizations = NULL,
                                     metrics = NULL) {
  .ensure_experiment_types()
  checkmate::assert_string(name, min.chars = 1L)
  if (name %in% .builtin_experiment_types()) {
    stop(sprintf("'%s' is a built-in experiment type and cannot be redefined. Built-in types: %s",
                 name, toString(.builtin_experiment_types())), call. = FALSE)
  }
  checkmate::assert_list(assays, names = "unique", .var.name = "assays")
  checkmate::assert_subset(names(assays), .EXPERIMENT_STAGES, .var.name = "names(assays)")
  # the roles first, so that a column name is reported as such before anything else
  .assert_identifier_roles(nested_roles)
  checkmate::assert_character(fit_profiles, min.len = 1L, any.missing = FALSE)
  .assert_fit_profiles_exist(fit_profiles)

  assays <- stats::setNames(lapply(.EXPERIMENT_STAGES, function(s) .as_chr(assays[[s]])), .EXPERIMENT_STAGES)
  required <- required_assays %||%
    unlist(assays[c("normalized", "averaged", "metrics")], use.names = FALSE)
  profiles <- stats::setNames(lapply(fit_profiles, get_fit_profile), fit_profiles)
  # NULL: the normalizations the slicing values of the fit profiles name, with generic labels, and
  # no metric. A list, even an empty one, is what the caller declares.
  rec <- .normalize_experiment_record(.new_experiment_record(
    name = name, key = key, group = group, description = description,
    nested_roles = nested_roles, layouts = layouts, assays = assays,
    required_assays = required, required_metadata = required_metadata,
    partner_drug_allowed = partner_drug_allowed, fit_profiles = fit_profiles,
    profiles = profiles,
    normalizations = normalizations %||% .derive_normalizations(profiles),
    metrics = metrics %||% list(),
    report = report
  ))
  # the rules a stored record meets too
  .assert_registrable_experiment_record(rec)

  .experiment_type_env[[name]] <- rec
  .experiment_type_state$order <- union(.experiment_type_state$order, name)
  invisible(rec)
}

#' @noRd
.assert_fit_profiles_exist <- function(fit_profiles) {
  known <- names(get_fit_profiles())
  unknown <- setdiff(fit_profiles, known)
  if (length(unknown)) {
    stop(sprintf("Unknown fit profile(s) %s; register them with register_fit_profile() first. Valid fit profiles: %s",
                 toString(sQuote(unknown, FALSE)), toString(sort(known))), call. = FALSE)
  }
  invisible(fit_profiles)
}


#' Remove a registered experiment type
#'
#' Removes a type that was added with \code{\link{register_experiment_type}} from the
#' registry of the session. The fit profiles of the type are left alone. The built-in
#' types cannot be removed.
#'
#' @param name string; the name of a registered experiment type.
#'
#' @return Invisibly, the record that was removed.
#'
#' @examples
#' with_experiment_types({
#'   register_fit_profile("biochemical", slicing_cols = "normalization_type",
#'                        input_assay = "Averaged")
#'   register_experiment_type("biochemical", "bio", "concentration",
#'                            list(averaged = "Averaged"), "biochemical")
#'   unregister_experiment_type("biochemical")
#'   get_supported_experiments()
#' })
#'
#' @seealso \code{\link{register_experiment_type}}, \code{\link{with_experiment_types}}
#' @export
unregister_experiment_type <- function(name) {
  checkmate::assert_string(name)
  .ensure_experiment_types()
  if (name %in% .builtin_experiment_types()) {
    stop(sprintf("'%s' is a built-in experiment type and cannot be removed", name), call. = FALSE)
  }
  if (!name %in% .experiment_type_state$order) {
    stop(sprintf("'%s' is not a registered experiment type. Registered types: %s", name,
                 if (length(.experiment_type_state$order)) toString(.experiment_type_state$order) else "none"),
         call. = FALSE)
  }
  rec <- .experiment_type_env[[name]]
  rm(list = name, envir = .experiment_type_env)
  .experiment_type_state$order <- setdiff(.experiment_type_state$order, name)
  invisible(rec)
}


#' Use a set of experiment types for the duration of a call
#'
#' \code{local_experiment_types()} remembers the registered experiment types and restores
#' them when the calling function returns, on success or on error: a type registered in
#' between is gone, a type removed in between is back. \code{with_experiment_types()} does
#' the same around one expression. The built-in types are not affected.
#'
#' Use these for examples and tests, which must not leave a type behind: every type that
#' is registered is listed by \code{\link{get_supported_experiments}} for the rest of the
#' session. The fit profiles registered for a type are not part of what is restored.
#' Called at the top level (the console), there is no function to return from, so
#' \code{local_experiment_types()} warns and nothing is restored.
#'
#' @param .local_envir environment whose exit restores the registry.
#' @param code expression evaluated with the registry restored afterwards.
#'
#' @return \code{local_experiment_types()}: the registered types before the call, invisibly.
#'   \code{with_experiment_types()}: the value of \code{code}.
#'
#' @examples
#' with_experiment_types({
#'   register_fit_profile("biochemical", slicing_cols = "normalization_type",
#'                        input_assay = "Averaged")
#'   register_experiment_type("biochemical", "bio", "concentration",
#'                            list(averaged = "Averaged"), "biochemical")
#'   get_supported_experiments()
#' })
#' get_supported_experiments()
#'
#' @seealso \code{\link{register_experiment_type}}, \code{\link{unregister_experiment_type}}
#' @export
local_experiment_types <- function(.local_envir = parent.frame()) {
  checkmate::assert_environment(.local_envir)
  if (identical(.local_envir, globalenv())) {
    warning("local_experiment_types() called at the top level: nothing will restore the ",
            "registry, so registered types stay until the end of the session", call. = FALSE)
  }
  old <- .snapshot_experiment_types()
  restore <- .restore_experiment_types
  do.call(base::on.exit, list(bquote(.(restore)(.(old))), add = TRUE, after = FALSE),
          envir = .local_envir)
  invisible(old)
}

#' @rdname local_experiment_types
#' @export
with_experiment_types <- function(code) {
  local_experiment_types()
  force(code)
}

# the registered (not built-in) records, in the order of registration
#' @noRd
.snapshot_experiment_types <- function() {
  .ensure_experiment_types()
  nms <- .experiment_type_state$order
  stats::setNames(lapply(nms, function(nm) .experiment_type_env[[nm]]), nms)
}

#' @noRd
.restore_experiment_types <- function(snapshot) {
  .ensure_experiment_types()
  rm(list = .experiment_type_state$order, envir = .experiment_type_env)
  for (nm in names(snapshot)) {
    .experiment_type_env[[nm]] <- snapshot[[nm]]
  }
  .experiment_type_state$order <- names(snapshot)
  invisible(NULL)
}


####
# The record an object carries
####
#
# The record of a registered type, in the layout that an object stores in its metadata
# (metadata(se)$experiment_type; ST-12 writes it):
#   schema_version   integer; the layout of this entry
#   record_id        12-character hash of the canonical JSON of `record`
#   record           the record, with the bodies of its fit profiles

# The record as a list that jsonlite writes with one shape: every character field of the record is
# an array, whether it holds one element or several. (toJSON(auto_unbox = TRUE) alone writes a
# one-element vector as a string and a longer one as an array, a type that would depend on the
# length.) Strings, flags, the integer version and NULL (as null) are written as they are.
#' @noRd
.experiment_record_json_ready <- function(rec) {
  arr <- function(x) I(as.character(x))
  for (f in .EXPERIMENT_ARRAY_FIELDS) {
    rec[[f]] <- arr(rec[[f]])
  }
  rec[["assays"]] <- lapply(rec[["assays"]], arr)
  rec[["normalizations"]] <- lapply(unname(rec[["normalizations"]]), function(n) {
    n[["requires"]] <- arr(n[["requires"]])
    n
  })
  rec[["metrics"]] <- lapply(unname(rec[["metrics"]]), function(m) {
    m[["normalizations"]] <- arr(m[["normalizations"]])
    m
  })
  if (!is.null(rec[["layouts"]])) {
    rec[["layouts"]][["values"]] <- arr(rec[["layouts"]][["values"]])
  }
  if (!is.null(rec[["profiles"]])) {
    rec[["profiles"]] <- lapply(rec[["profiles"]], function(p) {
      for (f in c("slicing_cols", "nested_cols")) {
        p[[f]] <- arr(p[[f]])
      }
      if (!is.null(p[["slicing_values"]])) {
        p[["slicing_values"]] <- arr(p[["slicing_values"]])
      }
      p
    })
  }
  rec
}

# The canonical JSON of a record: the form of the shipped file (arrays for the character fields),
# compact, fields in the order of the record, null written as null. The record_id is derived from
# it, and it is the form to export a record in (jsonlite::fromJSON(simplifyVector = FALSE) and
# .normalize_experiment_record() read it back).
#' @noRd
.experiment_record_json <- function(rec) {
  as.character(jsonlite::toJSON(.experiment_record_json_ready(rec), auto_unbox = TRUE, null = "null"))
}

# The same for a stored entry (schema_version, record_id, record).
#' @noRd
.experiment_entry_json <- function(entry) {
  entry[["record"]] <- .experiment_record_json_ready(entry[["record"]])
  as.character(jsonlite::toJSON(entry, auto_unbox = TRUE, null = "null"))
}

# 12 hex characters of the xxhash64 of the canonical JSON (UTF-8 bytes, nothing else hashed), so that
# a consumer outside R that writes the same JSON gets the same id.
#' @noRd
.experiment_record_id <- function(rec) {
  substr(digest::digest(.experiment_record_json(rec), algo = "xxhash64", serialize = FALSE), 1L, 12L)
}

# The entry for a registered type. A built-in type is never stored: its name is reserved and
# the registry resolves it.
#' @noRd
.experiment_type_entry <- function(name) {
  checkmate::assert_string(name)
  if (name %in% .builtin_experiment_types()) {
    stop(sprintf("'%s' is a built-in experiment type; an object does not carry it", name), call. = FALSE)
  }
  rec <- get_experiment_type(name)
  list(
    schema_version = .EXPERIMENT_RECORD_VERSION,
    record_id = .experiment_record_id(rec),
    record = rec
  )
}

# The record in a stored entry, normalized and checked by the rules of register_experiment_type(). An
# entry written by a later major version of the layout is refused; fields that are not part of
# version 1 are ignored; a record whose id does not match its content is refused.
#' @noRd
.read_experiment_type_entry <- function(entry) {
  checkmate::assert_list(entry, names = "unique", .var.name = "stored experiment type")
  version <- entry[["schema_version"]]
  checkmate::assert_count(version, positive = TRUE, .var.name = "stored experiment type: schema_version")
  if (version > .EXPERIMENT_RECORD_VERSION) {
    stop(sprintf(paste0("The stored experiment type has schema version %s, but this version of gDRutils ",
                        "reads up to %s; update gDRutils"), version, .EXPERIMENT_RECORD_VERSION), call. = FALSE)
  }
  rec <- .normalize_experiment_record(entry[["record"]])
  # the rules of registration, in the same function: a stored record is not weaker
  .assert_registrable_experiment_record(rec)
  # the id says which definition this is (merge compatibility compares ids): it must follow the content.
  # The id covers the fields of this version of the record; a record with other fields has another
  # schema_version.
  checkmate::assert_string(entry[["record_id"]], min.chars = 1L, .var.name = "stored experiment type: record_id")
  id <- .experiment_record_id(rec)
  if (!identical(entry[["record_id"]], id)) {
    stop(sprintf(paste0("The record_id '%s' of the stored experiment type '%s' does not match its content ",
                        "(the content gives '%s'): the record was changed after the id was written"),
                 entry[["record_id"]], rec[["name"]], id), call. = FALSE)
  }
  rec
}

# The record an SE carries, or NULL.
#' @noRd
.stored_experiment_type <- function(se) {
  checkmate::assert_class(se, "SummarizedExperiment")
  entry <- S4Vectors::metadata(se)[["experiment_type"]]
  if (is.null(entry)) NULL else .read_experiment_type_entry(entry)
}

# The record that governs an experiment: the registry's for a built-in name or key ("sa" and
# "single-agent" alike), whatever the object carries; for any other name the record the object
# carries, else the registry's. NULL if none.
#' @noRd
.experiment_record_for <- function(name, se = NULL) {
  checkmate::assert_string(name)
  builtin <- .experiment_type_name(name)
  if (!is.na(builtin) && builtin %in% .builtin_experiment_types()) {
    return(.experiment_type_env[[builtin]])
  }
  stored <- if (!is.null(se)) .stored_experiment_type(se)
  if (!is.null(stored) && identical(stored[["name"]], name)) {
    return(stored)
  }
  .experiment_type_env[[name]]
}
