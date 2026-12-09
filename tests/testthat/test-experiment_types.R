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
register_toy <- function(name = "biochemical", key = "bio", slicing_values = c("GR", "RV"), ...) {
  register_fit_profile("biochemical", slicing_cols = "normalization_type", slicing_values = slicing_values,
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

# The entry that an object would carry for a toy type, read in a session that does not know the type.
toy_entry <- function(...) {
  with_toy_scope({
    register_toy(...)
    gDRutils:::.experiment_type_entry("biochemical")
  })
}

# A forged entry: the fields given in `...` replace those of the record and the id is rewritten to
# match, so that a refusal can only come from the rule under test and not from the id.
forge_entry <- function(entry, ...) {
  fields <- list(...)
  entry$record[names(fields)] <- fields
  entry$record_id <- gDRutils:::.experiment_record_id(gDRutils:::.normalize_experiment_record(entry$record))
  entry
}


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
    expect_true(all(rec$invariant_exceptions %in% c("required_assays_subset_of_assays",
                                                    "fit_profile_input_assays_declared")), info = rec$name)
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
    json <- gDRutils:::.experiment_record_json(rec)
    back <- gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE))
    identical(back, rec)
  }, logical(1))))
  # the version is a field of the record
  expect_identical(get_experiment_type("sa")$schema_version, 1L)
  # a record holds only strings, flags and lists of them (no functions, no environments)
  with_toy_scope({
    rec <- register_toy(layouts = list(attribute = "toy_layout", values = c("a", "b"), per = "pair"))
    json <- gDRutils:::.experiment_record_json(rec)
    back <- gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE))
    expect_identical(back, rec)
    expect_identical(back$profiles$biochemical$input_assay, "Averaged")
    # one-element and several-element fields, in the record and in the body of its profile
    rec1 <- register_toy(slicing_values = "RV", layouts = list(attribute = "toy_layout", values = "a", per = "pair"))
    back1 <- gDRutils:::.normalize_experiment_record(
      jsonlite::fromJSON(gDRutils:::.experiment_record_json(rec1), simplifyVector = FALSE)
    )
    expect_identical(back1, rec1)
    expect_identical(back1$profiles$biochemical$slicing_values, "RV")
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
  json <- gDRutils:::.experiment_entry_json(entry)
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


test_that("a stored record under a built-in name or key does not override the built-in", {
  entry <- toy_entry()
  # forge: the record of the toy, under every built-in name, with a key that is free
  se <- toy_se()
  for (nm in c("single-agent", "combination", "co-dilution", "time-course")) {
    forged <- forge_entry(entry, name = nm, key = paste0("forged_", nm),
                          nested_roles = c("concentration", "duration"), required_assays = "Averaged")
    S4Vectors::metadata(se)[["experiment_type"]] <- forged
    # the built-in governs, by name and by key; the forged record is not read at all
    expect_identical(gDRutils:::.experiment_record_for(nm, se), get_experiment_type(nm))
    expect_identical(gDRutils:::.experiment_record_for(get_experiment_type(nm)$key, se), get_experiment_type(nm))
    expect_false(identical(gDRutils:::.experiment_record_for(nm, se)$key, paste0("forged_", nm)))
    # reading it as a stored record is refused like registering the name
    expect_error(gDRutils:::.stored_experiment_type(se), "built-in experiment type")
  }
  # a stored record whose name is the key of a built-in does not govern that key either
  for (k in c("sa", "combo", "cd")) {
    forged <- forge_entry(entry, name = k)
    S4Vectors::metadata(se)[["experiment_type"]] <- forged
    expect_identical(gDRutils:::.experiment_record_for(k, se), get_experiment_type(k))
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


test_that("a stored record meets the rules of registration, not weaker ones", {
  entry <- toy_entry()
  read <- gDRutils:::.read_experiment_type_entry
  # the entry as it is, and its forged variants with a matching id
  expect_identical(read(entry), entry$record)
  forge <- function(...) forge_entry(entry, ...)

  # keys: a built-in key, a built-in name, the key of a type registered in the session
  expect_error(read(forge(key = "sa")), "must not be the name or key")
  expect_error(read(forge(key = "combo")), "must not be the name or key")
  expect_error(read(forge(key = "single-agent")), "must not be the name or key")
  expect_error(read(forge(key = "time-course")), "must not be the name or key")
  # names: a built-in key (the built-in governs it), a built-in name
  expect_error(read(forge(name = "sa")), "must not be the name or key")
  expect_error(read(forge(name = "combo")), "must not be the name or key")
  expect_error(read(forge(name = "combination")), "built-in experiment type")
  with_toy_scope({
    register_toy("other_toy", "oth")
    expect_error(read(forge(key = "oth")), "must not be the name or key")
    expect_error(read(forge(name = "oth")), "must not be the name or key")
    # the same name and key as the registered type is not a collision with itself
    register_toy()
    expect_identical(read(entry), entry$record)
  })

  # required_assays must be a subset of assays, and a stored record may not claim the exception
  expect_error(read(forge(required_assays = c("Normalized", "Nonexistent"))),
               "subset")
  expect_error(read(forge(invariant_exceptions = "required_assays_subset_of_assays")),
               "Only a built-in experiment type")
  expect_error(read(forge(invariant_exceptions = "required_assays_subset_of_assays",
                          required_assays = "Nonexistent")), "Only a built-in experiment type")
  expect_error(read(forge(invariant_exceptions = "no_such_invariant")),
               "invariant_exceptions")

  # the bodies of the fit profiles are required (apply_fit() needs them in a fresh session)
  expect_error(read(forge(profiles = NULL)), "must carry the bodies")
  expect_error(read(forge(profiles = list(other = entry$record$profiles$biochemical))),
               "a body for each")
  no_profiles <- entry
  no_profiles$record$profiles <- NULL
  no_profiles$record_id <- gDRutils:::.experiment_record_id(gDRutils:::.normalize_experiment_record(no_profiles$record))
  expect_error(read(no_profiles), "must carry the bodies")

  # the id must follow the content
  edited <- entry
  edited$record$description <- "tampered"
  expect_error(read(edited), "does not match its content")
  expect_error(read(edited), "biochemical")
  wrong_id <- entry
  wrong_id$record_id <- "000000000000"
  expect_error(read(wrong_id), "record_id '000000000000'")
  no_id <- entry
  no_id$record_id <- NULL
  expect_error(read(no_id), "record_id")
  # an entry through JSON keeps its id
  back <- jsonlite::fromJSON(gDRutils:::.experiment_entry_json(entry), simplifyVector = FALSE)
  expect_identical(read(back), entry$record)
  back$record$key <- "bio2"
  expect_error(read(back), "does not match its content")

  # and through an SE: the reader of the object refuses the same
  se <- toy_se()
  S4Vectors::metadata(se)[["experiment_type"]] <- edited
  expect_error(gDRutils:::.stored_experiment_type(se), "does not match its content")
  expect_error(gDRutils:::.experiment_record_for("biochemical", se), "does not match its content")
})


####
# Pins of the built-in records
####

test_that("the built-in records declare what validate_SE() demands today", {
  se_sa <- get_synthetic_data("small")[["single-agent"]]
  se_combo <- get_synthetic_data("combo_matrix_small")[["combination"]]
  fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
  without <- function(se, a) {
    SummarizedExperiment::assay(se, a) <- NULL
    se
  }
  # both objects are valid as they are
  expect_false(fails(validate_SE(se_sa, expect_single_agent = TRUE)))
  expect_false(fails(validate_SE(se_combo)))

  recs <- get_experiment_types()
  for (rec in recs) {
    # validate_MAE() asks for the single-agent rules for the single-agent experiment and for no other
    flag <- identical(rec$name, "single-agent")
    expect_identical("Metrics" %in% rec$required_assays,
                     fails(validate_SE(without(se_sa, "Metrics"), expect_single_agent = flag)),
                     info = rec$name)
    for (a in c("Normalized", "Averaged")) {
      expect_true(fails(validate_SE(without(se_sa, a), expect_single_agent = flag)), info = rec$name)
      expect_true(a %in% rec$required_assays, info = rec$name)
    }
    # the single-agent content check refuses a partner drug, the others do not
    expect_identical(rec$partner_drug_allowed, !fails(validate_SE(se_combo, expect_single_agent = flag)),
                     info = rec$name)
  }

  # and the values themselves, so that an edit of the file is noticed
  expect_identical(lapply(recs, function(r) r$required_assays),
                   list("single-agent" = c("Normalized", "Averaged", "Metrics"),
                        combination = c("Normalized", "Averaged"),
                        "co-dilution" = c("Normalized", "Averaged"),
                        "time-course" = c("Normalized", "Averaged")))
  expect_identical(vapply(recs, function(r) r$partner_drug_allowed, logical(1)),
                   c("single-agent" = FALSE, combination = TRUE, "co-dilution" = TRUE, "time-course" = TRUE))
  expect_identical(vapply(recs, function(r) r$report, logical(1)),
                   c("single-agent" = TRUE, combination = TRUE, "co-dilution" = FALSE, "time-course" = FALSE))
})


test_that("the fixed headers of the built-in records are headers the pipeline creates", {
  fixed <- c("normalization_type", "fit_source", "ReadoutValue")
  recs <- get_experiment_types()
  expect_identical(lapply(recs, function(r) r$fixed_headers),
                   list("single-agent" = fixed, combination = c(fixed, "combo_layout"),
                        "co-dilution" = fixed, "time-course" = fixed))
  # fit_source, ReadoutValue and combo_layout are not identifier roles, so they cannot be customized;
  # normalization_type is the exception: it is also the role of the same name (the 27th key of the
  # identifier list), which a user may map to another column. Pinned so that the overlap is not lost
  # from sight; a record never uses it as a nested role.
  expect_identical(intersect(unlist(lapply(recs, function(r) r$fixed_headers)), names(get_default_identifiers())),
                   "normalization_type")
  expect_false("normalization_type" %in% unlist(lapply(recs, function(r) r$nested_roles)))

  se_sa <- get_synthetic_data("small")[["single-agent"]]
  se_combo <- get_synthetic_data("combo_matrix_small")[["combination"]]
  expect_true(all(c("normalization_type", "fit_source") %in% names(convert_se_assay_to_dt(se_sa, "Metrics"))))
  expect_true("ReadoutValue" %in% names(convert_se_assay_to_dt(se_combo, "RawTreated")))
  expect_true("combo_layout" %in% names(get_combo_layout(convert_se_assay_to_dt(se_combo, "Averaged"))))
})


test_that("the declared assays of the built-in records are the assays of the golden objects", {
  files <- list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$",
                      full.names = TRUE)
  skip_if(length(files) == 0L, "no golden objects in gDRtestData")
  seen <- character(0)
  for (f in files) {
    mae <- qs2::qs_read(f)
    for (e in names(mae)) {
      declared <- unlist(get_experiment_type(e)$assays, use.names = FALSE)
      expect_true(setequal(SummarizedExperiment::assayNames(mae[[e]]), declared),
                  info = paste(basename(f), e, "has", toString(SummarizedExperiment::assayNames(mae[[e]])),
                               "but the record declares", toString(declared)))
      seen <- union(seen, e)
    }
  }
  # there is no golden object of a time-course experiment, and since gDRtestData 1.13.5 none of a
  # co-dilution experiment either: the co-dilution data are combination experiments now, so the
  # legacy record is checked against the pipeline lists below
  expect_setequal(seen, c("single-agent", "combination"))

  # the assays by step of the gDRcore pipeline (get_assays_per_pipeline_step()): the record keeps the stages
  stage <- function(name, ...) unlist(get_experiment_type(name)$assays[c(...)], use.names = FALSE)
  for (name in c("single-agent", "combination", "co-dilution")) {
    expect_identical(stage(name, "raw", "controls"), c("RawTreated", "Controls"))
    expect_identical(stage(name, "normalized"), "Normalized")
    expect_identical(stage(name, "averaged"), "Averaged")
  }
  expect_identical(stage("single-agent", "metrics", "other"), "Metrics")
  expect_setequal(stage("combination", "metrics", "other"),
                  c("Metrics", "excess", "all_iso_points", "isobolograms", "scores"))
  expect_identical(stage("time-course", "raw", "controls", "normalized"),
                   c("RawTreated", "Controls", "LogFoldChange"))
})


test_that("the built-in records keep the invariants, except the ones they name", {
  recs <- get_experiment_types()
  for (rec in recs) {
    declared <- unlist(rec$assays, use.names = FALSE)
    inputs <- vapply(rec$fit_profiles, function(p) get_fit_profile(p)$input_assay, character(1))
    expect_identical(all(rec$required_assays %in% declared),
                     !"required_assays_subset_of_assays" %in% rec$invariant_exceptions, info = rec$name)
    expect_identical(all(inputs %in% declared),
                     !"fit_profile_input_assays_declared" %in% rec$invariant_exceptions, info = rec$name)
  }
  # only the time-course record breaks them, on purpose, and says so
  tc <- recs[["time-course"]]
  expect_identical(names(Filter(length, lapply(recs, function(r) r$invariant_exceptions))), "time-course")
  expect_identical(tc$invariant_exceptions, c("required_assays_subset_of_assays", "fit_profile_input_assays_declared"))
  expect_identical(setdiff(tc$required_assays, unlist(tc$assays)), c("Normalized", "Averaged"))
  expect_identical(get_fit_profile("time-course-metrics")$input_assay, "GrowthRates")
  expect_match(tc$description, "required_assays is not a subset of assays", fixed = TRUE)
  expect_match(tc$description, "GrowthRates", fixed = TRUE)
  expect_match(tc$description, "fit_SE.timecourse()", fixed = TRUE)
})


test_that("registered types keep the order of registration", {
  with_toy_scope({
    register_toy("toy_b", "tb")
    register_toy("toy_a", "ta")
    expected <- c(unname(old_supported), "toy_b", "toy_a")
    expect_identical(get_supported_experiments(), expected)
    expect_identical(names(get_experiment_types()), expected)
    expect_identical(names(get_experiment_groups()), c(names(old_groups), "toy_b", "toy_a"))
    # a name registered again keeps its place
    register_toy("toy_b", "tb", description = "again")
    expect_identical(get_supported_experiments(), expected)
    # a name removed and registered again goes to the end
    unregister_experiment_type("toy_b")
    register_toy("toy_b", "tb")
    expect_identical(get_supported_experiments(), c(unname(old_supported), "toy_a", "toy_b"))
  })
})


test_that("unregister_experiment_type refuses what is not registered and lists what is", {
  with_toy_scope({
    expect_error(unregister_experiment_type("nope"), "'nope' is not a registered experiment type")
    expect_error(unregister_experiment_type("nope"), "Registered types: none")
    register_toy()
    expect_error(unregister_experiment_type("nope"), "Registered types: biochemical")
    # a key is not a name
    expect_error(unregister_experiment_type("bio"), "not a registered experiment type")
    expect_error(unregister_experiment_type(1))
    # nothing changed by the failed calls
    expect_identical(get_supported_experiments(), c(unname(old_supported), "biochemical"))
  })
})


test_that("local_experiment_types warns at the top level and nowhere else", {
  expect_warning(local_experiment_types(globalenv()), "top level")
  expect_identical(get_supported_experiments(), unname(old_supported))
  f <- function() {
    local_experiment_types()
    invisible(NULL)
  }
  expect_no_warning(f())
})


test_that("a type registered again inside a scope has its earlier record back on exit", {
  with_toy_scope({
    register_toy(description = "first")
    with_experiment_types({
      register_toy(description = "second")
      expect_identical(get_experiment_type("biochemical")$description, "second")
      # a third level
      with_experiment_types({
        register_toy(description = "third", key = "bio3")
        expect_identical(get_supported_experiments("bio3"), "biochemical")
      })
      expect_identical(get_experiment_type("biochemical")$description, "second")
      expect_identical(get_supported_experiments("bio"), "biochemical")
    })
    expect_identical(get_experiment_type("biochemical")$description, "first")
    expect_identical(get_experiment_type("bio")$description, "first")
    expect_identical(sum(get_supported_experiments() == "biochemical"), 1L)
  })
  # also when the scope ends with an error
  with_toy_scope({
    register_toy(description = "first")
    expect_error(with_experiment_types({
      register_toy(description = "second")
      stop("boom")
    }), "boom")
    expect_identical(get_experiment_type("biochemical")$description, "first")
  })
})


test_that("unregister_experiment_type removes the record from the registry", {
  with_toy_scope({
    rec <- register_toy()
    expect_identical(gDRutils:::.experiment_record_for("biochemical"), rec)
    expect_true(exists("biochemical", envir = gDRutils:::.experiment_type_env, inherits = FALSE))
    unregister_experiment_type("biochemical")
    expect_false(exists("biochemical", envir = gDRutils:::.experiment_type_env, inherits = FALSE))
    expect_null(gDRutils:::.experiment_record_for("biochemical"))
    expect_null(gDRutils:::.experiment_record_for("biochemical", toy_se()))
    expect_error(get_experiment_type("biochemical"), "Unknown experiment type")
  })
})


####
# One JSON shape
####

test_that("a record is exported to JSON with every character field as an array", {
  shipped <- jsonlite::read_json(system.file("extdata", "experiment_types.json", package = "gDRutils"))
  for (nm in names(get_experiment_types())) {
    rec <- get_experiment_type(nm)
    json <- gDRutils:::.experiment_record_json(rec)
    parsed <- jsonlite::fromJSON(json, simplifyVector = FALSE)
    for (f in c("nested_roles", "required_assays", "required_metadata", "fit_profiles", "fixed_headers",
                "invariant_exceptions")) {
      expect_true(is.list(parsed[[f]]) && is.null(names(parsed[[f]])), info = paste(nm, f))
    }
    for (stage in names(parsed$assays)) {
      expect_true(is.list(parsed$assays[[stage]]) && is.null(names(parsed$assays[[stage]])), info = paste(nm, stage))
    }
    # the shape of the shipped file, field for field
    expect_identical(parsed[setdiff(names(parsed), "schema_version")], shipped$experiment_types[[nm]], info = nm)
  }
  # a field of one element is an array as well as a field of several
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"nested_roles":["concentration"]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("combination")),
               '"nested_roles":["concentration","concentration2"]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"other":[]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("combination")),
               '"layouts":{"attribute":"combo_layout","values":["matrix","cotreatment","codilution"]',
               fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"layouts":null', fixed = TRUE)
  # jsonlite alone writes a one-element vector as a string: this is why the helper exists
  expect_match(as.character(jsonlite::toJSON(get_experiment_type("single-agent"), auto_unbox = TRUE)),
               '"nested_roles":"concentration"', fixed = TRUE)

  with_toy_scope({
    rec <- register_toy(slicing_values = "RV", layouts = list(attribute = "toy_layout", values = "a", per = "pair"))
    json <- gDRutils:::.experiment_record_json(rec)
    expect_match(json, '"slicing_values":["RV"]', fixed = TRUE)
    expect_match(json, '"slicing_cols":["normalization_type"]', fixed = TRUE)
    expect_match(json, '"values":["a"]', fixed = TRUE)
    expect_match(json, '"fit_profiles":["biochemical"]', fixed = TRUE)
    # a profile that has no slicing values keeps them as null
    rec0 <- rec
    rec0$profiles$biochemical$slicing_values <- NULL
    rec0$profiles$biochemical["slicing_values"] <- list(NULL)
    expect_match(gDRutils:::.experiment_record_json(rec0), '"slicing_values":null', fixed = TRUE)
  })
})


test_that("the record_id is the digest of the JSON of one shape and is stable", {
  entry <- toy_entry()
  # reproduced from the JSON, as a consumer outside R would
  json <- gDRutils:::.experiment_record_json(entry$record)
  expect_identical(entry$record_id, substr(digest::digest(json, algo = "xxhash64", serialize = FALSE), 1L, 12L))
  # stable: the same content gives the same id, however the record is built or read
  expect_identical(toy_entry()$record_id, entry$record_id)
  back <- gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE))
  expect_identical(gDRutils:::.experiment_record_id(back), entry$record_id)
  # pinned: the canonical JSON of the toy and its id, so that a change of the form is noticed
  expect_identical(
    json,
    paste0('{"schema_version":1,"name":"biochemical","key":"bio","status":"live","group":"biochemical",',
           '"description":"","nested_roles":["concentration"],"layouts":null,',
           '"assays":{"raw":[],"controls":[],"normalized":["Normalized"],"averaged":["Averaged"],',
           '"metrics":["Metrics"],"other":[]},',
           '"required_assays":["Normalized","Averaged","Metrics"],',
           '"required_metadata":["experiment_metadata","Keys"],"partner_drug_allowed":false,',
           '"fit_profiles":["biochemical"],"profiles":{"biochemical":{"slicing_cols":["normalization_type"],',
           '"slicing_values":["GR","RV"],"input_assay":"Averaged","nested_cols":[],',
           '"nested_cols_note":"","description":""}},"report":false,',
           '"fixed_headers":["normalization_type","fit_source","ReadoutValue"],',
           '"invariant_exceptions":[],"steps":null}')
  )
  expect_identical(entry$record_id, "b834f701bd59")
  # the id follows the content, also for a field of one element
  expect_false(identical(toy_entry(slicing_values = "RV")$record_id, entry$record_id))
  expect_false(identical(toy_entry(description = "x")$record_id, entry$record_id))
})


####
# The schema copy
####

# the temporary copies of the MAE schema that this package leaves in the temporary directory
toy_files_in_tempdir <- function() list.files(tempdir(), pattern = "^gDR_mae_schema_")

test_that("the temporary copy of the MAE schema means what the file means", {
  schema_file <- file.path(system.file("schemas", package = "gDRutils"), "mae.json")
  original <- jsonlite::read_json(schema_file)
  with_toy_scope({
    register_toy()
    copy <- gDRutils:::.mae_schema_with_registered_types(schema_file)
    on.exit(unlink(copy), add = TRUE)
    expect_false(identical(copy, schema_file))
    expect_identical(dirname(normalizePath(copy)), normalizePath(tempdir()))
    expected <- original
    names_in_file <- unlist(original$properties$experiment_names$items$enum)
    expected$properties$experiment_names$items$enum <- as.list(c(names_in_file, "biochemical"))
    # the parsed copy is the parsed file with the longer list, nothing else changed
    expect_identical(jsonlite::read_json(copy), expected)
  })
})


test_that("the copy of a schema keeps a JSON null and full precision", {
  dir <- tempfile("schema_null_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  schema_file <- file.path(dir, "mae.json")
  writeLines(paste0('{"type": "object", "properties": {',
                    '"experiment_names": {"type": "array", "items": {"enum": ["single-agent"]}},',
                    '"note": {"type": ["string", "null"], "default": null},',
                    '"eps": {"type": "number", "minimum": 0.000012345}}}'), schema_file)
  with_toy_scope({
    register_toy()
    copy <- gDRutils:::.mae_schema_with_registered_types(schema_file)
    on.exit(unlink(copy), add = TRUE)
    expect_false(identical(copy, schema_file))
    parsed <- jsonlite::read_json(copy)
    expect_true("default" %in% names(parsed$properties$note))
    expect_null(parsed$properties$note$default)
    expect_false(grepl('"default": *\\{\\}', paste(readLines(copy), collapse = "")))
    expect_equal(parsed$properties$eps$minimum, 0.000012345, tolerance = 1e-12)
    expect_identical(unlist(parsed$properties$experiment_names$items$enum), c("single-agent", "biochemical"))
    expected <- jsonlite::read_json(schema_file)
    expected$properties$experiment_names$items$enum <- list("single-agent", "biochemical")
    expect_equal(parsed, expected, tolerance = 1e-12)
  })
})


test_that("the copy of a schema with a reference to another file is written next to it", {
  skip_on_os("windows")
  dir <- tempfile("schema_ref_")
  dir.create(dir)
  on.exit({
    Sys.chmod(dir, "755")
    unlink(dir, recursive = TRUE)
  }, add = TRUE)
  writeLines('{"type": "string", "enum": ["a", "b"]}', file.path(dir, "defs.json"))
  schema_file <- file.path(dir, "mae.json")
  writeLines(paste0('{"type": "object", "properties": {',
                    '"experiment_names": {"type": "array", "items": {"enum": ["single-agent"]}},',
                    '"v": {"$ref": "defs.json"}}}'), schema_file)
  ok <- '{"experiment_names": ["biochemical"], "v": "a"}'
  bad_v <- '{"experiment_names": ["biochemical"], "v": "zzz"}'
  # with nothing registered the file itself is used
  expect_identical(gDRutils:::.mae_schema_with_registered_types(schema_file), schema_file)
  expect_false(isTRUE(validate_json(ok, schema_file)))

  with_toy_scope({
    register_toy()
    copy <- gDRutils:::.mae_schema_with_registered_types(schema_file)
    on.exit(unlink(copy), add = TRUE)
    # next to the original, so that the relative reference is found
    expect_identical(normalizePath(dirname(copy)), normalizePath(dir))
    expect_identical(jsonlite::read_json(copy)$properties$v, list(`$ref` = "defs.json"))
    expect_true(isTRUE(validate_json(ok, copy)))
    expect_false(isTRUE(validate_json(bad_v, copy)))

    # a directory that is not writable: the file as it is, and a warning that says so
    unlink(copy)
    Sys.chmod(dir, "555")
    skip_if(file.access(dir, 2L) == 0L, "the directory is writable whatever its mode (root)")
    expect_warning(unused <- gDRutils:::.mae_schema_with_registered_types(schema_file),
                   "refers to other files and its directory is not writable")
    expect_identical(unused, schema_file)
    Sys.chmod(dir, "755")
  })
})


test_that("the copy of a schema with a reference inside the file goes to the temporary directory", {
  dir <- tempfile("schema_def_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  schema_file <- file.path(dir, "mae.json")
  writeLines(paste0('{"type": "object", "definitions": {"d": {"type": "string", "enum": ["a"]}}, "properties": {',
                    '"experiment_names": {"type": "array", "items": {"enum": ["single-agent"]}},',
                    '"v": {"$ref": "#/definitions/d"}}}'), schema_file)
  with_toy_scope({
    register_toy()
    copy <- gDRutils:::.mae_schema_with_registered_types(schema_file)
    on.exit(unlink(copy), add = TRUE)
    expect_identical(normalizePath(dirname(copy)), normalizePath(tempdir()))
    expect_true(isTRUE(validate_json('{"experiment_names": ["biochemical"], "v": "a"}', copy)))
    expect_false(isTRUE(validate_json('{"experiment_names": ["biochemical"], "v": "zzz"}', copy)))
  })
  expect_false(gDRutils:::.schema_has_external_ref(list(a = list(`$ref` = "#/x"))))
  expect_true(gDRutils:::.schema_has_external_ref(list(a = list(b = list(`$ref` = "other.json")))))
  expect_false(gDRutils:::.schema_has_external_ref(list()))
})


test_that("the temporary schema copy of validate_mae_with_schema is removed, after success and after an error", {
  se <- toy_se()
  toy_mae <- MultiAssayExperiment::MultiAssayExperiment(experiments = list(biochemical = se))
  mae_level_valid <- function(res) if (is.list(res)) isTRUE(res[["mae"]]) else isTRUE(res)
  before <- toy_files_in_tempdir()
  with_toy_scope({
    register_toy()
    expect_true(mae_level_valid(validate_mae_with_schema(toy_mae)))
    expect_identical(toy_files_in_tempdir(), before)
    # an error after the copy was made: the SE schema does not exist
    expect_error(validate_mae_with_schema(toy_mae, schema = c(se = "no_such_se.json", mae = "mae.json")))
    expect_identical(toy_files_in_tempdir(), before)
  })
  # with nothing registered no copy is made at all, and the type is refused
  expect_false(mae_level_valid(validate_mae_with_schema(toy_mae)))
  expect_identical(toy_files_in_tempdir(), before)
})
