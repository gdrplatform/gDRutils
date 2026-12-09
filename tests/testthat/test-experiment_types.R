# The constants of the base, as they were before the registry: the built-in types must give back
# exactly these.
old_supported <- c(sa = "single-agent", combo = "combination", "cd" = "co-dilution",
                   "time-course" = "time-course")
old_groups <- list(`single-agent` = c(`single-agent` = "single-agent", `co-dilution` = "co-dilution"),
                   combination = "combination",
                   `time-course` = "time-course")

# A toy type and its fit profile. Every toy type uses the fit profile "biochemical", whatever its
# name (a built-in fit profile must never be touched); the fit-profile registry has no scoped
# form, so the profile is removed on exit.
register_toy <- function(name = "biochemical", key = "bio", ...) {
  register_fit_profile("biochemical", slicing_cols = "normalization_type", slicing_values = c("GR", "RV"),
                       input_assay = "Averaged")
  args <- list(name = name, key = key, nested_roles = "concentration",
               assays = list(normalized = "Normalized", averaged = "Averaged", metrics = "Metrics"),
               fit_profiles = "biochemical")
  args[names(list(...))] <- list(...)
  do.call(register_experiment_type, args)
}

with_toy_scope <- function(code) {
  on.exit({
    if (exists("biochemical", envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
      rm(list = "biochemical", envir = gDRutils:::.fit_profile_env)
    }
  }, add = TRUE)
  with_experiment_types(code)
}

toy_se <- function() get_synthetic_data("finalMAE_small")[["single-agent"]]


test_that("the built-in types return what the old constants returned", {
  expect_identical(get_supported_experiments(), unname(old_supported))
  for (k in names(old_supported)) {
    expect_identical(get_supported_experiments(k), unname(old_supported[[k]]))
  }
  expect_identical(get_experiment_groups(), old_groups)
  for (g in names(old_groups)) {
    expect_identical(get_experiment_groups(g), old_groups[[g]])
  }
})


test_that("get_supported_experiments accepts the key and the name", {
  expect_identical(get_supported_experiments("sa"), "single-agent")
  expect_identical(get_supported_experiments("single-agent"), "single-agent")
  expect_identical(get_supported_experiments("combo"), "combination")
  expect_identical(get_supported_experiments("combination"), "combination")
  expect_identical(get_supported_experiments("cd"), "co-dilution")
  expect_identical(get_supported_experiments("time-course"), "time-course")
  # an invalid value is refused with the choices
  expect_error(get_supported_experiments("bogus"), "single-agent")
  expect_error(get_supported_experiments("bogus"), "combo")
  expect_error(get_experiment_groups("bogus"), "single-agent")
})


test_that("the built-in records declare the live types and a legacy co-dilution", {
  recs <- get_experiment_types()
  expect_identical(names(recs), unname(old_supported))
  status <- vapply(recs, function(r) r$status, character(1))
  expect_identical(status, c("single-agent" = "live", combination = "live",
                             "co-dilution" = "legacy", "time-course" = "live"))
  expect_identical(names(get_experiment_types(status = "live")),
                   c("single-agent", "combination", "time-course"))
  expect_identical(names(get_experiment_types(status = "legacy")), "co-dilution")
  expect_error(get_experiment_types(status = "bogus"))

  # the combination record carries the layout attribute of get_combo_layout()
  layouts <- get_experiment_type("combination")$layouts
  expect_identical(layouts$attribute, "combo_layout")
  expect_identical(layouts$values, c("matrix", "cotreatment", "codilution"))
  expect_null(get_experiment_type("single-agent")$layouts)

  # a time-course type has two fit profiles
  expect_identical(get_experiment_type("time-course")$fit_profiles, c("time-course", "time-course-metrics"))
})


test_that("the built-in records hold roles, never column names, and agree with the fit profiles", {
  roles <- names(get_default_identifiers())
  for (rec in get_experiment_types()) {
    expect_true(all(rec$nested_roles %in% roles), info = rec$name)
    expect_true(all(rec$fit_profiles %in% names(get_fit_profiles())), info = rec$name)
    # the rows inside each cell are indexed by the roles of the (first) fit profile
    expect_identical(rec$nested_roles, get_fit_profile(rec$fit_profiles[[1]])$nested_cols, info = rec$name)
    expect_null(rec$profiles)
    expect_true(all(c("normalization_type", "fit_source", "ReadoutValue") %in% rec$fixed_headers))
    expect_identical(rec$schema_version, 1L)
  }
  # every group of a record is a group of get_experiment_groups()
  expect_true(all(vapply(get_experiment_types(), function(r) r$group, "") %in% names(get_experiment_groups())))
})


test_that("get_experiment_type finds a type by name or key and lists the valid names on failure", {
  expect_identical(get_experiment_type("sa"), get_experiment_type("single-agent"))
  expect_identical(get_experiment_type("combo")$name, "combination")
  expect_error(get_experiment_type("bogus"), "Unknown experiment type 'bogus'")
  expect_error(get_experiment_type("bogus"), "single-agent, combination, co-dilution, time-course")
  expect_error(get_experiment_type("bogus"), "sa, combo, cd, time-course")
  expect_error(get_experiment_type(1))
})


test_that("a record is JSON-serializable and round-trips", {
  expect_true(all(vapply(get_experiment_types(), function(rec) {
    json <- jsonlite::toJSON(rec, auto_unbox = TRUE, null = "null")
    back <- gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE))
    identical(back, rec)
  }, logical(1))))
  # the version is a field of the record
  expect_identical(get_experiment_type("sa")$schema_version, 1L)
  # a record holds only strings, flags and lists of them (no functions, no environments)
  with_toy_scope({
    rec <- register_toy(layouts = list(attribute = "toy_layout", values = c("a", "b"), per = "pair"))
    json <- jsonlite::toJSON(rec, auto_unbox = TRUE, null = "null")
    back <- gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE))
    expect_identical(back, rec)
    expect_identical(back$profiles$biochemical$input_assay, "Averaged")
  })
})


test_that("a toy type is registered, read everywhere the vocabulary is read, and removed", {
  with_toy_scope({
    rec <- register_toy(description = "A toy")
    expect_identical(rec, get_experiment_type("biochemical"))
    expect_identical(get_experiment_type("bio"), rec)
    expect_identical(rec$status, "live")
    expect_identical(rec$group, "biochemical")
    expect_identical(rec$required_assays, c("Normalized", "Averaged", "Metrics"))
    expect_identical(rec$required_metadata, c("experiment_metadata", "Keys"))
    expect_false(rec$partner_drug_allowed)
    expect_identical(rec$fit_profiles, "biochemical")
    expect_identical(rec$profiles$biochemical, gDRutils:::.normalize_profile_body(get_fit_profile("biochemical")))

    expect_identical(get_supported_experiments(), c(unname(old_supported), "biochemical"))
    expect_identical(get_supported_experiments("bio"), "biochemical")
    expect_identical(get_supported_experiments("biochemical"), "biochemical")
    expect_identical(get_experiment_groups("biochemical"), "biochemical")
    expect_identical(names(get_experiment_groups()), c(names(old_groups), "biochemical"))
    expect_identical(names(get_experiment_types(status = "live")),
                     c("single-agent", "combination", "time-course", "biochemical"))
    # the existing tests read the global list: every supported type has a fit profile
    expect_true(all(get_supported_experiments() %in% names(get_fit_profiles())))

    expect_identical(unregister_experiment_type("biochemical"), rec)
    expect_identical(get_supported_experiments(), unname(old_supported))
    expect_error(get_experiment_type("biochemical"), "Unknown experiment type")
    expect_error(get_supported_experiments("bio"))
  })
  # and nothing is left behind
  expect_identical(get_supported_experiments(), unname(old_supported))
  expect_identical(get_experiment_groups(), old_groups)
})


test_that("with_experiment_types restores the registry on return and on error", {
  expect_identical(
    with_toy_scope({
      register_toy()
      get_supported_experiments()
    }),
    c(unname(old_supported), "biochemical")
  )
  expect_identical(get_supported_experiments(), unname(old_supported))

  expect_error(with_toy_scope({
    register_toy()
    stop("boom")
  }), "boom")
  expect_identical(get_supported_experiments(), unname(old_supported))

  # a type removed inside the scope is back after it
  with_toy_scope({
    register_toy()
    with_experiment_types({
      unregister_experiment_type("biochemical")
      expect_false("biochemical" %in% get_supported_experiments())
    })
    expect_true("biochemical" %in% get_supported_experiments())
    # a type registered inside a nested scope is gone, one outside stays
    with_experiment_types(register_toy("other_toy", "oth"))
    expect_false("other_toy" %in% get_supported_experiments())
    expect_true("biochemical" %in% get_supported_experiments())
  })
  expect_identical(get_supported_experiments(), unname(old_supported))

  f <- function() {
    local_experiment_types()
    register_toy()
    get_supported_experiments()
  }
  on.exit(rm(list = "biochemical", envir = gDRutils:::.fit_profile_env), add = TRUE)
  expect_true("biochemical" %in% f())
  expect_identical(get_supported_experiments(), unname(old_supported))
})


test_that("registering the same name again replaces the record and keeps one entry", {
  with_toy_scope({
    register_toy(description = "first")
    register_toy(description = "second")
    expect_identical(get_experiment_type("biochemical")$description, "second")
    expect_identical(sum(get_supported_experiments() == "biochemical"), 1L)
    # the key of the same type is not a collision with itself
    register_toy(key = "bio2")
    expect_identical(get_supported_experiments("bio2"), "biochemical")
    expect_error(get_supported_experiments("bio"))
  })
})


test_that("the names of the built-in types are reserved", {
  with_toy_scope({
    register_fit_profile("biochemical", slicing_cols = "normalization_type", input_assay = "Averaged")
    for (nm in c("single-agent", "combination", "co-dilution", "time-course")) {
      expect_error(register_toy(nm, "zz"), "built-in experiment type")
      expect_error(unregister_experiment_type(nm), "built-in experiment type")
    }
    # unchanged by the attempts
    expect_identical(get_experiment_type("single-agent")$key, "sa")
    expect_identical(get_supported_experiments(), unname(old_supported))
  })
})


test_that("a record that names a column instead of a role is refused", {
  with_toy_scope({
    register_fit_profile("biochemical", slicing_cols = "normalization_type", input_assay = "Averaged")
    reg <- function(roles) {
      register_experiment_type("biochemical", "bio", roles, list(averaged = "Averaged"), "biochemical")
    }
    expect_error(reg("Dose"), "identifier roles, not column names")
    expect_error(reg("Dose"), "'Dose'")
    # also the default name of a role is a column name, not a role
    expect_error(reg("Concentration"), "not column names")
    expect_error(reg(c("concentration", "Dose")), "'Dose'")
    # the message lists the valid roles
    expect_error(reg("Dose"), "concentration2")
    expect_error(reg(character(0)))
    expect_error(reg(c("concentration", "concentration")))
    expect_error(reg(NULL))
    expect_false("biochemical" %in% get_supported_experiments())
    # a role is accepted
    expect_silent(reg(c("concentration", "duration")))
  })
})


test_that("a key or a name must not collide with another type", {
  with_toy_scope({
    expect_error(register_toy(key = "sa"), "must not be the name or key")
    expect_error(register_toy(key = "single-agent"), "must not be the name or key")
    expect_error(register_toy("sa", "bio"), "must not be the name or key")
    register_toy()
    expect_error(register_toy("other_toy", "bio"), "must not be the name or key")
    expect_error(register_toy("bio", "zz"), "must not be the name or key")
    expect_identical(get_supported_experiments(), c(unname(old_supported), "biochemical"))
  })
})


test_that("registration is refused for a malformed record, and the errors name the valid values", {
  with_toy_scope({
    # a fit profile that does not exist: the valid ones are listed
    expect_error(register_experiment_type("biochemical", "bio", "concentration",
                                          list(averaged = "Averaged"), "no_such_profile"),
                 "Valid fit profiles: .*single-agent")
    register_fit_profile("biochemical", slicing_cols = "normalization_type", input_assay = "Averaged")
    reg <- function(...) {
      args <- list(name = "biochemical", key = "bio", nested_roles = "concentration",
                   assays = list(averaged = "Averaged"), fit_profiles = "biochemical")
      args[names(list(...))] <- list(...)
      do.call(register_experiment_type, args)
    }
    expect_error(reg(assays = list(avg = "Averaged")), "raw")
    expect_error(reg(assays = list()), "assays")
    expect_error(reg(assays = list(averaged = character(0))), "at least one assay")
    expect_error(reg(assays = list(normalized = "A", averaged = "A")), "one stage")
    expect_error(reg(required_assays = "Metrics"), "subset")
    expect_error(reg(name = "two words"), "name")
    expect_error(reg(key = ""), "key")
    expect_error(reg(report = "yes"), "report")
    expect_error(reg(partner_drug_allowed = NA), "partner_drug_allowed")
    expect_error(reg(layouts = list(attribute = "x")), "layouts")
    expect_error(reg(layouts = list(attribute = "x", values = character(0), per = "")), "layouts")
    expect_identical(get_supported_experiments(), unname(old_supported))
    # a complete record is accepted, the others did not leave anything behind
    expect_silent(reg(layouts = list(attribute = "x", values = c("a", "b"), per = "pair"),
                      required_assays = "Averaged"))
    expect_identical(get_experiment_type("bio")$required_assays, "Averaged")
  })
})


test_that("a toy type is registered when the identifiers are customized in the session", {
  reset_env_identifiers()
  set_env_identifier("drug", "DrugID")
  set_env_identifier("concentration", "Dose")
  on.exit(reset_env_identifiers(), add = TRUE)
  with_toy_scope({
    rec <- register_toy()
    # the record holds the role; the session resolves it to the name the user chose
    expect_identical(rec$nested_roles, "concentration")
    expect_identical(unname(get_env_identifiers(rec$nested_roles, simplify = TRUE)), "Dose")
    # a column name is still refused, whatever the session says
    expect_error(register_toy("other_toy", "oth", nested_roles = "Dose"), "not column names")
    expect_error(register_toy("other_toy", "oth", nested_roles = "DrugID"), "not column names")
    expect_identical(get_supported_experiments("bio"), "biochemical")
  })
  # the built-in records are read the same way
  expect_identical(get_experiment_type("single-agent")$nested_roles, "concentration")
  expect_identical(get_supported_experiments(), unname(old_supported))
})


test_that("the MAE-level schema enum reads the registry", {
  se <- toy_se()
  mae_of <- function(...) MultiAssayExperiment::MultiAssayExperiment(experiments = list(...))
  mae_level <- function(mae) isTRUE(validate_mae_with_schema(mae)[["mae"]])
  toy_mae <- mae_of(biochemical = se)

  # the file and the registry agree for the built-in types
  schema_file <- file.path(system.file("schemas", package = "gDRutils"), "mae.json")
  enum <- unlist(jsonlite::read_json(schema_file)$properties$experiment_names$items$enum)
  expect_setequal(enum, get_supported_experiments())
  # with nothing registered the file itself is used
  expect_identical(gDRutils:::.mae_schema_with_registered_types(schema_file), schema_file)

  expect_false(mae_level(toy_mae))
  expect_true(mae_level(mae_of("single-agent" = se)))
  with_toy_scope({
    register_toy()
    expect_true(mae_level(toy_mae))
    expect_true(mae_level(mae_of("single-agent" = se, biochemical = se)))
    # a name that is not registered is still refused
    expect_false(mae_level(mae_of(other_toy = se)))
  })
  expect_false(mae_level(toy_mae))
})


test_that("a schema without the list of experiment names is used as it is", {
  tmp <- tempfile(fileext = ".json")
  on.exit(unlink(tmp), add = TRUE)
  writeLines('{"type": "object"}', tmp)
  with_toy_scope({
    register_toy()
    expect_identical(gDRutils:::.mae_schema_with_registered_types(tmp), tmp)
  })
})


####
# The record that an object carries
####

test_that("the stored record has the layout of the spike: version, record_id, plain record", {
  with_toy_scope({
    register_toy()
    entry <- gDRutils:::.experiment_type_entry("biochemical")
    expect_identical(names(entry), c("schema_version", "record_id", "record"))
    expect_identical(entry$schema_version, 1L)
    expect_match(entry$record_id, "^[0-9a-f]{12}$")
    expect_identical(entry$record, get_experiment_type("biochemical"))
    # the stored record carries the body of the fit profile, so apply_fit() needs no session
    expect_identical(entry$record$profiles$biochemical$input_assay, "Averaged")
    expect_identical(entry$record$profiles$biochemical$slicing_values, c("GR", "RV"))

    # the id follows the content
    expect_identical(gDRutils:::.experiment_type_entry("biochemical")$record_id, entry$record_id)
    register_toy(description = "changed")
    expect_false(identical(gDRutils:::.experiment_type_entry("biochemical")$record_id, entry$record_id))

    # a built-in type is not stored: its name is reserved and the registry resolves it
    expect_error(gDRutils:::.experiment_type_entry("single-agent"), "built-in")
    expect_error(gDRutils:::.experiment_type_entry("bogus"), "Unknown experiment type")
  })
})


test_that("the stored record survives JSON and qs2 and is read in a session that knows nothing of it", {
  entry <- with_toy_scope({
    register_toy()
    gDRutils:::.experiment_type_entry("biochemical")
  })
  expect_false("biochemical" %in% get_supported_experiments())

  # JSON
  json <- jsonlite::toJSON(entry, auto_unbox = TRUE, null = "null")
  back <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(gDRutils:::.read_experiment_type_entry(back), entry$record)
  expect_identical(gDRutils:::.experiment_record_id(gDRutils:::.read_experiment_type_entry(back)), entry$record_id)

  # in the metadata of an SE, through qs2
  se <- toy_se()
  S4Vectors::metadata(se)[["experiment_type"]] <- entry
  f <- tempfile(fileext = ".qs2")
  on.exit(unlink(f), add = TRUE)
  qs2::qs_save(se, f)
  se2 <- qs2::qs_read(f)
  expect_identical(gDRutils:::.stored_experiment_type(se2), entry$record)
  expect_null(gDRutils:::.stored_experiment_type(toy_se()))

  # the record of the object governs a type the session does not know; the registry knows nothing
  expect_identical(gDRutils:::.experiment_record_for("biochemical", se2), entry$record)
  expect_null(gDRutils:::.experiment_record_for("biochemical"))
  expect_null(gDRutils:::.experiment_record_for("biochemical", toy_se()))
  # a record for another name does not govern this one
  expect_null(gDRutils:::.experiment_record_for("other_toy", se2))
})


test_that("the object's record wins over the session's for a registered type", {
  with_toy_scope({
    register_toy(description = "carried")
    entry <- gDRutils:::.experiment_type_entry("biochemical")
    register_toy(description = "session")
    se <- toy_se()
    S4Vectors::metadata(se)[["experiment_type"]] <- entry
    expect_identical(gDRutils:::.experiment_record_for("biochemical", se)$description, "carried")
    expect_identical(gDRutils:::.experiment_record_for("biochemical")$description, "session")
  })
})


test_that("a stored record under a built-in name does not override the built-in", {
  with_toy_scope({
    register_toy()
    entry <- gDRutils:::.experiment_type_entry("biochemical")
  })
  # forge: the record of the toy, under every built-in name
  se <- toy_se()
  for (nm in c("single-agent", "combination", "co-dilution", "time-course")) {
    forged <- entry
    forged$record$name <- nm
    forged$record$key <- paste0("forged_", nm)
    forged$record$nested_roles <- c("concentration", "duration")
    forged$record$required_assays <- "Averaged"
    S4Vectors::metadata(se)[["experiment_type"]] <- forged
    # the stored record is readable, but the registry's record governs
    expect_identical(gDRutils:::.stored_experiment_type(se)$name, nm)
    expect_identical(gDRutils:::.experiment_record_for(nm, se), get_experiment_type(nm))
    expect_false(identical(gDRutils:::.experiment_record_for(nm, se)$key, forged$record$key))
  }
})


test_that("a stored record of a later major version is refused, unknown fields are ignored", {
  with_toy_scope({
    register_toy()
    entry <- gDRutils:::.experiment_type_entry("biochemical")
  })
  later <- entry
  later$schema_version <- 2L
  expect_error(gDRutils:::.read_experiment_type_entry(later), "schema version 2")
  expect_error(gDRutils:::.read_experiment_type_entry(later), "update gDRutils")

  extra <- entry
  extra$comment <- "from a later minor version"
  extra$record$new_field <- list(a = 1)
  expect_identical(gDRutils:::.read_experiment_type_entry(extra), entry$record)

  # a stored record is checked like a registered one: a column instead of a role is refused
  bad <- entry
  bad$record$nested_roles <- "Dose"
  expect_error(gDRutils:::.read_experiment_type_entry(bad), "not column names")
  expect_error(gDRutils:::.read_experiment_type_entry(list(schema_version = 1L, record = list(name = "x"))),
               "lacks the field")
  expect_error(gDRutils:::.read_experiment_type_entry(list(record = entry$record)))
})
