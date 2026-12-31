####
# Fit function registry
####
#
# A companion to the fit profile registry in fit_profiles.R. Profiles say how
# a data type is sliced; this says which fit functions exist for it.
#
# apply_fit() takes any function, so nothing here is required to fit anything.
# It exists so that a caller offering a *menu* — a skill, a Shiny panel, a
# vignette — can ask what is available instead of hardcoding a list that goes
# stale. The functions are also split across packages (the reference Hill fit
# lives here, the synergy fits in gDRcore), so a single registry is the only
# place where "what can I fit with" has one answer.
#
# An entry of a package function holds `package` and `fn_name` rather than the
# function itself, and resolves on demand. That keeps the registry printable and
# serialisable, does not pin a stale copy of a closure across a
# devtools::load_all(), and matches how refit_from_provenance() restores a
# function by reference. A function written in the session has no such name and
# is held itself, for the session only.
#
# Public API:
#   get_fit_fns(data_type)     — table of registered functions
#   get_fit_fn(name)           — resolve one to the function itself
#   register_fit_fn(name, …)   — add or update an entry at runtime
#   unregister_fit_fn(name)    — remove an entry

.fit_fn_registry_env <- new.env(parent = emptyenv())
.fit_fn_registry_state <- new.env(parent = emptyenv())

# Built-ins are registered on first use, not in .onLoad(), for the same reason
# the profiles are loaded lazily: work done during loadNamespace() is charged to
# every package that imports gDRutils, and a failure there takes all of them
# down rather than only the fitting layer.
#' @keywords internal
.ensure_fit_fns <- function() {
  if (!isTRUE(.fit_fn_registry_state$loaded)) {
    .fit_fn_registry_state$loaded <- TRUE
    .register_builtin_fit_fns()
    .fit_fn_registry_state$builtin <- ls(.fit_fn_registry_env)
  }
  invisible(NULL)
}


#' @keywords internal
.builtin_fit_fns <- function() {
  .ensure_fit_fns()
  .fit_fn_registry_state$builtin
}


# gDRutils' own fit functions. gDRcore registers its own from .onLoad(); see
# the note in get_fit_fns() about providers that have not been loaded yet.
#' @keywords internal
.register_builtin_fit_fns <- function() {
  add <- function(fn_name) {
    .fit_fn_registry_env[[fn_name]] <- c(
      .registry_ref(fn_name, "gDRutils", fn_name, NULL),
      list(data_type = "single-agent", available = NULL)
    )
  }
  add("fit_drug_response_metrics")
  add("fit_drug_response_metrics_4p")
  # The alternative curve shapes. Registered here rather than beside their
  # definitions so that every gDRutils built-in is announced from one place.
  for (nm in names(.CURVE_MODELS)) {
    add(paste0(nm, "_fit_fn"))
  }
  add("fit_drug_response_metrics_xcx")
  invisible(NULL)
}


# How an entry of the fit function or the solver registry points at its function.
# A function of a package is kept as its package and exported name and looked up
# when it is used, so the entry is the same whether it was given by name or as the
# function. Any other function (written in the session) is kept itself and lives as
# long as the session.
#' @keywords internal
.registry_ref <- function(name, package, fn_name, fn) {
  if (!is.null(fn) && !is.null(package)) {
    stop("give either 'package' or 'fn', not both", call. = FALSE)
  }
  if (is.null(fn) && is.null(package)) {
    stop("give 'package' (with 'fn_name') for a function of a package, or 'fn' for a function ",
         "of this session", call. = FALSE)
  }
  if (!is.null(fn)) {
    pkg <- .fn_package(fn)
    exported <- if (is.na(pkg)) NA_character_ else .exported_name(fn, pkg)
    if (is.na(exported)) {
      return(list(name = name, package = NA_character_, fn_name = NA_character_,
                  fn = fn, session_only = TRUE))
    }
    package <- pkg
    fn_name <- exported
  }
  list(name = name, package = package, fn_name = fn_name, session_only = FALSE)
}


# Name under which the namespace of `pkg` exports `fn`, or NA.
#' @keywords internal
.exported_name <- function(fn, pkg) {
  for (nm in getNamespaceExports(pkg)) {
    obj <- tryCatch(getExportedValue(pkg, nm), error = function(e) NULL)
    if (is.function(obj) && identical(obj, fn)) return(nm)
  }
  NA_character_
}


# The function of an entry, or NULL when its package is not installed or does not
# export it.
#' @keywords internal
.resolve_ref <- function(entry) {
  if (isTRUE(entry$session_only)) return(entry$fn)
  tryCatch(getExportedValue(entry$package, entry$fn_name), error = function(e) NULL)
}


#' Register or update a fit function
#'
#' Adds a fit function to the registry read by \code{\link{get_fit_fns}}, or
#' overwrites an entry of the same name. The built-in functions of gDRutils
#' cannot be redefined.
#'
#' A function of a package is registered by its package and exported name, and
#' is looked up each time it is used, as the built-ins are. A package registers
#' its functions from its \code{.onLoad()}; the entries are then the same as the
#' built-in ones in every respect.
#'
#' A function written in the session is registered with \code{fn}. Its entry
#' holds the function itself, is marked \code{session_only} by
#' \code{\link{get_fit_fns}} and is gone when R restarts. A function passed in
#' \code{fn} that a package exports is registered by its package and name.
#'
#' A registered function can be passed to \code{\link{apply_fit}} by its name.
#' \code{apply_fit} also takes any function, registered or not.
#'
#' @param name string; unique identifier, conventionally the function name.
#' @param package string; package exporting the function.
#' @param fn_name string; the exported name, when it differs from
#'   \code{name}.
#' @param data_type character vector of fit profile names the function is
#'   written for, e.g. \code{"single-agent"}. A vector rather than a string:
#'   a function may serve more than one profile.
#' @param available function of no arguments returning a flag, or \code{NULL}.
#'   Evaluated by \code{\link{get_fit_fns}} to decide whether the function can
#'   run here — \code{musyc_available} for a fit needing Python, for instance.
#'   \code{NULL} means available whenever the package is installed.
#' @param fn the function, for a function written in the session. Give either
#'   \code{package} or \code{fn}.
#' @param check logical; call the function on a small synthetic slice before
#'   registering it, and refuse it if the call fails or does not return a named
#'   list or a one-row \code{data.frame} with a number in it. Done for the
#'   \code{"single-agent"}, \code{"co-dilution"} and
#'   \code{"time-course-standard"} profiles, whose slices hold one row per
#'   concentration. Defaults to \code{TRUE} when \code{fn} is given; an entry
#'   given by package and name is not looked up at registration, so that
#'   registering from \code{.onLoad()} runs no code.
#'
#' @return Invisibly, the registered entry.
#'
#' @examples
#' mean_fit <- function(dt) list(x_mean = mean(dt$x, na.rm = TRUE))
#' register_fit_fn("mean_fit", fn = mean_fit, data_type = "single-agent")
#' get_fit_fns()[, c("name", "package", "session_only")]
#' unregister_fit_fn("mean_fit")
#'
#' @seealso \code{\link{get_fit_fns}}, \code{\link{unregister_fit_fn}},
#'   \code{\link{register_fit_profile}}
#' @keywords fit_registry
#' @export
#'
register_fit_fn <- function(name,
                            package = NULL,
                            fn_name = name,
                            data_type,
                            available = NULL,
                            fn = NULL,
                            check = !is.null(fn)) {
  checkmate::assert_string(name)
  checkmate::assert_string(package, null.ok = TRUE)
  checkmate::assert_string(fn_name)
  checkmate::assert_character(data_type, min.len = 1L, any.missing = FALSE)
  checkmate::assert_function(available, nargs = 0L, null.ok = TRUE)
  checkmate::assert_function(fn, null.ok = TRUE)
  checkmate::assert_flag(check)
  if (name %in% .builtin_fit_fns()) {
    stop(sprintf("'%s' is a built-in fit function and cannot be redefined. Built-in functions: %s",
                 name, toString(.builtin_fit_fns())), call. = FALSE)
  }

  entry <- c(.registry_ref(name, package, fn_name, fn),
             list(data_type = data_type, available = available))
  if (check) {
    .check_fit_fn(entry)
  }
  .fit_fn_registry_env[[name]] <- entry
  invisible(entry)
}


#' Remove a registered fit function
#'
#' @param name string; the registered identifier. The built-in functions of
#'   gDRutils cannot be removed.
#'
#' @return Invisibly, the removed entry.
#'
#' @examples
#' register_fit_fn("mean_fit", fn = function(dt) list(x_mean = mean(dt$x)),
#'                 data_type = "single-agent")
#' unregister_fit_fn("mean_fit")
#'
#' @seealso \code{\link{register_fit_fn}}
#' @keywords fit_registry
#' @export
#'
unregister_fit_fn <- function(name) {
  checkmate::assert_string(name)
  if (name %in% .builtin_fit_fns()) {
    stop(sprintf("'%s' is a built-in fit function and cannot be removed", name), call. = FALSE)
  }
  entry <- .fit_fn_registry_env[[name]]
  if (is.null(entry)) {
    stop(sprintf("'%s' is not a registered fit function. Registered: %s",
                 name, toString(ls(.fit_fn_registry_env))), call. = FALSE)
  }
  rm(list = name, envir = .fit_fn_registry_env)
  invisible(entry)
}


# The fit profiles whose slices hold one row per concentration, which a synthetic
# dose-response series can stand in for.
.CHECKED_FIT_PROFILES <- c("single-agent", "co-dilution", "time-course-standard")


#' @keywords internal
.check_fit_fn <- function(entry) {
  if (length(intersect(entry$data_type, .CHECKED_FIT_PROFILES)) == 0L) {
    return(invisible(NULL))
  }
  if (!is.null(entry$available) && !isTRUE(tryCatch(entry$available(), error = function(e) FALSE))) {
    return(invisible(NULL))
  }
  fn <- .resolve_ref(entry)
  if (is.null(fn)) {
    stop(sprintf("'%s' is registered from package '%s', which does not export it here.",
                 entry$name, entry$package), call. = FALSE)
  }
  conc <- 10 ^ seq(-3, 1, length.out = 7L)
  dt <- data.table::data.table(
    conc = conc,
    x = 0.2 + 0.8 / (1 + conc / 0.1),
    x_std = 0,
    normalization_type = "RV"
  )
  data.table::setnames(dt, "conc", get_env_identifiers("concentration"))
  res <- tryCatch(suppressWarnings(fn(dt)), error = function(e) e)
  problem <- if (inherits(res, "error")) {
    conditionMessage(res)
  } else if (!is.list(res) || is.null(names(res)) || any(names(res) == "")) {
    "it did not return a named list or a data.frame"
  } else if (is.data.frame(res) && NROW(res) != 1L) {
    sprintf("it returned %d rows instead of one", NROW(res))
  } else if (!any(vapply(res, is.numeric, logical(1)))) {
    "it returned no number"
  }
  if (!is.null(problem)) {
    stop(sprintf("fit function '%s' failed on a synthetic dose-response slice: %s",
                 entry$name, problem), call. = FALSE)
  }
  invisible(NULL)
}


#' Get a registered fit function
#'
#' Resolves a registry entry to the function itself.
#'
#' @param name string; the registered identifier.
#'
#' @return The fit function. Stops if the name is not registered, or if its
#'   package is not installed.
#'
#' @examples
#' get_fit_fn("fit_drug_response_metrics")
#'
#' @seealso \code{\link{get_fit_fns}}
#' @keywords fit_registry
#' @export
#'
get_fit_fn <- function(name) {
  checkmate::assert_string(name)
  .ensure_fit_fns()
  entry <- .fit_fn_registry_env[[name]]
  if (is.null(entry)) {
    stop(sprintf(
      "Unknown fit function '%s'. Registered: %s",
      name, toString(ls(.fit_fn_registry_env))
    ), call. = FALSE)
  }
  fn <- .resolve_ref(entry)
  if (is.null(fn)) {
    stop(sprintf(
      "'%s' is registered from package '%s', which does not export it here.",
      entry$name, entry$package
    ), call. = FALSE)
  }
  fn
}


#' List the registered fit functions
#'
#' The fit functions known to this session, with the description each one
#' carries, for presenting a choice.
#'
#' A function is listed as unavailable when its package is not installed, or
#' when its \code{available} predicate returns \code{FALSE} — a fit needing
#' Python is registered but not offered on a machine without it.
#'
#' \code{model}, \code{description} and \code{reference} are read from the
#' attributes \code{\link{set_fit_fn_info}} attaches, and are \code{NA} for a
#' function that does not carry them.
#'
#' @section Providers register when they load:
#' An entry exists only once the package registering it has been loaded, so a
#' fit function from another package is missing from this table until then.
#' Call \code{requireNamespace()} on the packages you care about first if you
#' need the full catalogue.
#'
#' @param data_type character vector; keep only functions written for these
#'   profiles. \code{NULL} keeps all.
#'
#' @return \code{data.frame}, one row per registered function, with columns
#'   \code{name}, \code{package}, \code{fn_name}, \code{data_type} (comma
#'   separated), \code{model}, \code{description}, \code{reference},
#'   \code{available} and \code{session_only} (\code{TRUE} for a function
#'   registered from the session, whose \code{package} and \code{fn_name} are
#'   \code{NA}). Zero rows when nothing matches.
#'
#' @examples
#' get_fit_fns()
#' get_fit_fns(data_type = "single-agent")
#'
#' @seealso \code{\link{register_fit_fn}}, \code{\link{get_fit_profiles}}
#' @keywords fit_registry
#' @export
#'
get_fit_fns <- function(data_type = NULL) {
  checkmate::assert_character(data_type, min.len = 1L, null.ok = TRUE,
                              any.missing = FALSE)
  .ensure_fit_fns()
  entries <- as.list(.fit_fn_registry_env)
  if (!is.null(data_type)) {
    entries <- Filter(
      function(e) length(intersect(e$data_type, data_type)) > 0L,
      entries
    )
  }
  if (length(entries) == 0L) {
    return(.empty_fit_fn_table())
  }

  rows <- lapply(entries[order(names(entries))], function(e) {
    fn <- .resolve_ref(e)
    info <- if (is.null(fn)) NULL else attr(fn, "fit_fn_info")
    data.frame(
      name = e$name,
      package = e$package,
      fn_name = e$fn_name,
      data_type = toString(e$data_type),
      model = .info_field(info, "model"),
      description = .info_field(info, "description"),
      reference = .info_field(info, "reference"),
      available = .fit_fn_available(e, fn),
      session_only = isTRUE(e$session_only),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, c(rows, list(make.row.names = FALSE)))
}


#' @keywords internal
.info_field <- function(info, key) {
  value <- info[[key]]
  if (is.null(value)) NA_character_ else as.character(value)[1]
}


# Unavailable rather than an error: a predicate that cannot answer is not the
# same as a function that cannot run, but neither should be offered.
#' @keywords internal
.fit_fn_available <- function(entry, fn) {
  if (is.null(fn)) {
    return(FALSE)
  }
  if (is.null(entry$available)) {
    return(TRUE)
  }
  isTRUE(tryCatch(entry$available(), error = function(e) FALSE))
}


#' @keywords internal
.empty_fit_fn_table <- function() {
  data.frame(
    name = character(0),
    package = character(0),
    fn_name = character(0),
    data_type = character(0),
    model = character(0),
    description = character(0),
    reference = character(0),
    available = logical(0),
    session_only = logical(0),
    stringsAsFactors = FALSE
  )
}
