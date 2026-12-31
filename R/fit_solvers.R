####
# Solvers for the Hill fit
####
#
# A solver finds the parameters of the Hill curve, the response falling from x_0 at no
# drug to x_inf at saturating drug, with half of that drop at the concentration ec50 and
# steepness h, for one dose-response series. Everything around it (preprocessing,
# capping, the constant-fit test and the metrics) is fit_drug_response_metrics(), so
# changing the optimiser does not mean rewriting the fit.
#
# A solver takes the concentrations, the responses, the model built by .hill_model() and
# a list of its own settings, and returns the fitted h, x_inf, x_0 and ec50, the residual
# sum of squares, whether it converged and a message. A solver that cannot fit reports
# converged = FALSE rather than throwing.


#' Describe the Hill model a solver has to fit
#'
#' @param x_0 numeric fixed upper asymptote, or \code{NA} to fit it (4-parameter model).
#' @param start,lower,upper named numeric vectors over the free parameters, in the
#'   order of \code{free}.
#' @return list with \code{free}, \code{fixed}, \code{start}, \code{lower}, \code{upper}.
#' @keywords internal
.hill_model <- function(x_0, start, lower, upper) {
  free <- if (is.na(x_0)) c("h", "x_inf", "x_0", "ec50") else c("h", "x_inf", "ec50")
  stopifnot(length(start) == length(free), length(lower) == length(free),
            length(upper) == length(free))
  list(
    free = free,
    fixed = if (is.na(x_0)) list() else list(x_0 = x_0),
    start = stats::setNames(as.numeric(start), free),
    lower = stats::setNames(as.numeric(lower), free),
    upper = stats::setNames(as.numeric(upper), free)
  )
}


#' Hill fit solver using drc
#'
#' The default solver of \code{\link{fit_drug_response_metrics}}: \code{drc::drm()} with
#' \code{drc::LL.3u()} (upper asymptote fixed) or \code{drc::LL.4()} (upper asymptote
#' fitted), within the bounds of the model. With bounds, drc optimises with
#' \code{stats::optim(method = "L-BFGS-B")}.
#'
#' A solver is any function with this signature returning the same list, and can be
#' passed to \code{fit_drug_response_metrics(solver = )} or through
#' \code{apply_fit(fit_args = list(solver = ))}.
#'
#' @param conc numeric vector of concentrations (not logged).
#' @param x numeric vector of responses, the same length as \code{conc}.
#' @param model list describing the model to fit: \code{free} parameter names,
#'   \code{fixed} values (\code{x_0} for the 3-parameter model), and \code{start},
#'   \code{lower}, \code{upper} over the free parameters.
#' @param control named list of \code{drc::drmc()} settings overriding the defaults
#'   (\code{relTol = 1e-4}, \code{errorm = FALSE}, \code{noMessage = TRUE},
#'   \code{rmNA = TRUE}). With the bounds of the model drc optimises with L-BFGS-B, which
#'   ignores \code{relTol}.
#'
#' @return list with \code{params} (named \code{h}, \code{x_inf}, \code{x_0},
#'   \code{ec50}), \code{rss}, \code{converged} and \code{message}.
#'
#' @examples
#' model <- list(free = c("h", "x_inf", "ec50"), fixed = list(x_0 = 1),
#'               start = c(h = 2, x_inf = 0.4, ec50 = 0.1),
#'               lower = c(h = 0.1, x_inf = 0, ec50 = 1e-4),
#'               upper = c(h = 5, x_inf = 1, ec50 = 100))
#' solver_drc(c(0.001, 0.01, 0.1, 1, 10), c(0.95, 0.8, 0.5, 0.2, 0.1), model)
#'
#' @keywords fit_curves
#' @export
solver_drc <- function(conc, x, model, control = list()) {
  checkmate::assert_numeric(conc)
  checkmate::assert_numeric(x, len = length(conc))
  checkmate::assert_list(control, names = "unique")

  four_param <- is.null(model$fixed$x_0)
  fct <- if (four_param) {
    drc::LL.4(names = c("h", "x_inf", "x_0", "ec50"))
  } else {
    drc::LL.3u(upper = model$fixed$x_0, names = c("h", "x_inf", "ec50"))
  }
  ctrl <- utils::modifyList(
    list(relTol = 1e-04, errorm = FALSE, noMessage = TRUE, rmNA = TRUE), control
  )

  # drc >= 4.0-0 writes its na.action argument into the global option and never
  # restores it, so one fit changes how every later model.frame() in the session
  # behaves. Restore it here, and keep the name unqualified: stored as
  # "stats::na.omit" the option breaks stats::lm() with
  # could not find function "stats::na.omit".
  old_na_action <- getOption("na.action")
  on.exit(options(na.action = old_na_action), add = TRUE)

  fit <- tryCatch(
    drc::drm(x ~ conc,
             data = data.table::data.table(x = x, conc = conc),
             logDose = NULL,
             fct = fct,
             start = unname(model$start),
             lowerl = unname(model$lower),
             upperl = unname(model$upper),
             control = do.call(drc::drmc, ctrl),
             na.action = na.omit),
    error = function(e) e
  )
  # With errorm = FALSE a failed optimisation is not an error: drm() warns and returns a
  # plain list with convergence = FALSE, which has no coefficients.
  if (inherits(fit, "error") || !inherits(fit, "drc") || !isTRUE(fit$fit$convergence)) {
    msg <- if (inherits(fit, "error")) conditionMessage(fit) else "drc::drm() did not converge"
    return(list(params = c(h = NA_real_, x_inf = NA_real_, x_0 = NA_real_, ec50 = NA_real_),
                rss = NA_real_, converged = FALSE, message = msg))
  }

  coefs <- stats::coef(fit)
  get_coef <- function(nm) unname(coefs[[paste0(nm, ":(Intercept)")]])
  list(
    params = c(h = get_coef("h"), x_inf = get_coef("x_inf"),
               x_0 = if (four_param) get_coef("x_0") else model$fixed$x_0,
               ec50 = get_coef("ec50")),
    rss = sum(stats::residuals(fit)^2, na.rm = TRUE),
    converged = TRUE,
    message = NA_character_
  )
}


####
# Solver registry
####

.solver_registry <- new.env(parent = emptyenv())
.solver_registry_state <- new.env(parent = emptyenv())

# Built-ins are registered on first use, as the fit functions are (see
# .ensure_fit_fns()): nothing runs during loadNamespace().
#' @keywords internal
.ensure_solvers <- function() {
  if (!isTRUE(.solver_registry_state$loaded)) {
    .solver_registry_state$loaded <- TRUE
    .register_default_solvers()
    .solver_registry_state$builtin <- ls(.solver_registry)
  }
  invisible(NULL)
}


#' @keywords internal
.builtin_solvers <- function() {
  .ensure_solvers()
  .solver_registry_state$builtin
}


#' Register a solver for the Hill fit
#'
#' Records a solver under a name. A registered solver can be chosen by its name,
#' \code{fit_args = list(solver = "name")} in \code{\link{apply_fit}} or
#' \code{fit_drug_response_metrics(solver = "name")}, and is listed by
#' \code{get_solvers()}. Any function with the \code{\link{solver_drc}}
#' signature can also be passed itself, registered or not. The built-in solvers
#' cannot be redefined.
#'
#' Solvers are registered as fit functions are (see \code{\link{register_fit_fn}}):
#' a solver of a package by its package and exported name, from the package's
#' \code{.onLoad()}, and looked up when it is used; a solver written in the session
#' with \code{fn}, for the session only.
#'
#' @param name string, the solver's name.
#' @param fn the solver function, for a solver written in the session. Give either
#'   \code{fn} or \code{package}. Its argument names are checked here.
#' @param description string, what it does.
#' @param available function of no arguments returning \code{TRUE} when the solver can
#'   run (e.g. its package is installed). Defaults to always available.
#' @param package string; package exporting the solver.
#' @param fn_name string; the exported name, when it differs from \code{name}.
#'
#' @return \code{NULL}, invisibly.
#'
#' @examples
#' my_solver <- function(conc, x, model, control = list()) solver_drc(conc, x, model, control)
#' register_solver("my_drc", my_solver, "drc, registered for the example")
#' get_solver_info()
#' unregister_solver("my_drc")
#'
#' @seealso \code{\link{unregister_solver}}, \code{\link{get_solver}}
#' @keywords fit_curves
#' @export
register_solver <- function(name, fn = NULL, description = NA_character_,
                            available = function() TRUE, package = NULL, fn_name = name) {
  checkmate::assert_string(name)
  checkmate::assert_function(fn, args = c("conc", "x", "model", "control"), null.ok = TRUE)
  checkmate::assert_string(description, na.ok = TRUE)
  checkmate::assert_function(available)
  checkmate::assert_string(package, null.ok = TRUE)
  checkmate::assert_string(fn_name)
  if (name %in% .builtin_solvers()) {
    stop(sprintf("'%s' is a built-in solver and cannot be redefined. Built-in solvers: %s",
                 name, toString(.builtin_solvers())), call. = FALSE)
  }
  entry <- c(.registry_ref(name, package, fn_name, fn),
             list(description = description, available = available))
  assign(name, entry, envir = .solver_registry)
  invisible(NULL)
}


#' Remove a registered solver
#'
#' @param name string, the solver's name. The built-in solvers cannot be removed.
#'
#' @return Invisibly, the removed entry.
#'
#' @examples
#' my_solver <- function(conc, x, model, control = list()) solver_drc(conc, x, model, control)
#' register_solver("my_drc", my_solver)
#' unregister_solver("my_drc")
#'
#' @seealso \code{\link{register_solver}}
#' @keywords fit_curves
#' @export
unregister_solver <- function(name) {
  checkmate::assert_string(name)
  if (name %in% .builtin_solvers()) {
    stop(sprintf("'%s' is a built-in solver and cannot be removed", name), call. = FALSE)
  }
  if (!exists(name, envir = .solver_registry, inherits = FALSE)) {
    stop(sprintf("'%s' is not a registered solver. Registered: %s",
                 name, toString(ls(.solver_registry))), call. = FALSE)
  }
  entry <- get(name, envir = .solver_registry)
  rm(list = name, envir = .solver_registry)
  invisible(entry)
}


#' Get a registered solver
#'
#' @param name string, the solver's name.
#'
#' @return The solver function. Stops if the name is not registered, or if its
#'   package is not installed.
#'
#' @examples
#' get_solver("drc")
#'
#' @seealso \code{\link{get_solvers}}
#' @keywords fit_curves
#' @export
get_solver <- function(name) {
  checkmate::assert_string(name)
  .ensure_solvers()
  if (!exists(name, envir = .solver_registry, inherits = FALSE)) {
    stop(sprintf("Unknown solver '%s'. Registered: %s",
                 name, toString(ls(.solver_registry))), call. = FALSE)
  }
  entry <- get(name, envir = .solver_registry)
  fn <- .resolve_ref(entry)
  if (is.null(fn)) {
    stop(sprintf("solver '%s' is registered from package '%s', which does not export it here.",
                 name, entry$package), call. = FALSE)
  }
  fn
}


#' List the registered solvers
#'
#' @param available_only logical; if \code{TRUE} (default), only solvers whose
#'   \code{available()} check passes.
#'
#' @return named list of solver functions. A solver whose package is not installed
#'   is left out.
#'
#' @examples
#' names(get_solvers())
#'
#' @keywords fit_curves
#' @export
get_solvers <- function(available_only = TRUE) {
  checkmate::assert_flag(available_only)
  .ensure_solvers()
  entries <- mget(ls(.solver_registry), envir = .solver_registry)
  if (available_only) {
    entries <- Filter(function(s) isTRUE(tryCatch(s$available(), error = function(e) FALSE)), entries)
  }
  Filter(Negate(is.null), lapply(entries, .resolve_ref))
}


#' Describe the registered solvers
#'
#' The menu \code{get_solvers()} returns, with what each solver does and whether it
#' can run here, so a caller can offer a choice without knowing the solvers in
#' advance.
#'
#' @param available_only logical; if \code{TRUE}, only solvers whose
#'   \code{available()} check passes and whose package is installed. Defaults to
#'   \code{FALSE}, so a solver that cannot run is still listed, and marked.
#'
#' @return \code{data.frame} with one row per solver: \code{name},
#'   \code{description}, \code{available}, \code{package}, \code{fn_name} and
#'   \code{session_only} (\code{TRUE} for a solver registered from the session,
#'   whose \code{package} and \code{fn_name} are \code{NA}).
#'
#' @examples
#' get_solver_info()
#'
#' @keywords fit_curves
#' @export
get_solver_info <- function(available_only = FALSE) {
  checkmate::assert_flag(available_only)
  .ensure_solvers()
  nms <- ls(.solver_registry)
  entries <- mget(nms, envir = .solver_registry)
  out <- data.frame(
    name = nms,
    description = vapply(entries, function(s) as.character(s$description), character(1)),
    available = vapply(entries, function(s) {
      !is.null(.resolve_ref(s)) && isTRUE(tryCatch(s$available(), error = function(e) FALSE))
    }, logical(1)),
    package = vapply(entries, function(s) as.character(s$package), character(1)),
    fn_name = vapply(entries, function(s) as.character(s$fn_name), character(1)),
    session_only = vapply(entries, function(s) isTRUE(s$session_only), logical(1)),
    stringsAsFactors = FALSE
  )
  if (available_only) {
    out <- out[out$available, , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}


# The registered name of a solver function, or NULL when it is not registered.
#' @keywords internal
.solver_name <- function(fn) {
  .ensure_solvers()
  for (nm in ls(.solver_registry)) {
    if (identical(.resolve_ref(get(nm, envir = .solver_registry)), fn)) return(nm)
  }
  NULL
}


# A solver given by name or as a function, as a function.
#' @keywords internal
.as_solver <- function(solver) {
  if (is.character(solver) && length(solver) == 1L) get_solver(solver) else solver
}


#' @keywords internal
.register_default_solvers <- function() {
  assign("drc", c(
    .registry_ref("drc", "gDRutils", "solver_drc", NULL),
    list(description = "drc::drm with LL.3u/LL.4 within the model bounds (stats::optim L-BFGS-B)",
         available = function() TRUE)
  ), envir = .solver_registry)
}
