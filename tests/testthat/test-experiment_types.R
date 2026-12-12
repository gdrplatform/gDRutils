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
    for (profile in c("biochemical", "biochemical2", "enzyme-inhibition")) {
      if (exists(profile, envir = gDRutils:::.fit_profile_env, inherits = FALSE)) {
        rm(list = profile, envir = gDRutils:::.fit_profile_env)
      }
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

  # the time-course type is fitted with the standard profile only; the first profile of a record is
  # the one the standard fit uses. The profiles 'time-course' and 'time-course-metrics' of the legacy
  # fit_SE.timecourse() stay registered, but no record lists them
  expect_identical(get_experiment_type("time-course")$fit_profiles, "time-course-standard")
  expect_true(all(c("time-course", "time-course-metrics") %in% names(get_fit_profiles())))
})


test_that("the built-in records hold roles, never column names, and agree with the fit profiles", {
  roles <- names(get_default_identifiers())
  # The rows inside each cell are indexed by the roles of the (first) fit profile, with ONE documented
  # exception: the time-course record lists the duration as well. The cells of RawTreated, Controls and
  # LogFoldChange nest the concentration and the duration (the time of each frame), and the nested
  # identifiers of the pipeline are built from this field; the cells of the assays of the window design
  # (Normalized, Averaged, Metrics), which the first profile (time-course-standard) reads, nest the
  # concentration only. No other record may list a role that its profile does not nest.
  extra_roles <- list("time-course" = "duration")
  for (rec in get_experiment_types()) {
    expect_true(all(rec$nested_roles %in% roles), info = rec$name)
    expect_true(all(rec$fit_profiles %in% names(get_fit_profiles())), info = rec$name)
    expect_identical(rec$nested_roles,
                     c(get_fit_profile(rec$fit_profiles[[1]])$nested_cols, extra_roles[[rec$name]]),
                     info = rec$name)
    expect_null(rec$profiles)
    expect_true(all(c("normalization_type", "fit_source", "ReadoutValue") %in% rec$fixed_headers))
    expect_identical(rec$invariant_exceptions, character(0), info = rec$name)
    expect_identical(rec$schema_version, 1L)
  }
  # every group of a record is a group of get_experiment_groups()
  expect_true(all(vapply(get_experiment_types(), function(r) r$group, "") %in% names(get_experiment_groups())))
})


test_that("only time-course nests more roles than its first fit profile, and the extra role is the duration", {
  recs <- get_experiment_types()
  first_cols <- lapply(recs, function(r) get_fit_profile(r$fit_profiles[[1]])$nested_cols)
  differs <- vapply(names(recs), function(nm) !identical(recs[[nm]]$nested_roles, first_cols[[nm]]), logical(1))
  expect_identical(names(recs)[differs], "time-course")

  tc <- recs[["time-course"]]
  # RawTreated, Controls and LogFoldChange nest the concentration and the duration ...
  expect_identical(tc$nested_roles, c("concentration", "duration"))
  # ... the first profile, which reads Averaged (no duration), the concentration only ...
  expect_identical(first_cols[["time-course"]], "concentration")
  expect_identical(setdiff(tc$nested_roles, first_cols[["time-course"]]), "duration")
  # ... and the legacy profile that reads LogFoldChange nests what the record lists
  expect_identical(tc$nested_roles, get_fit_profile("time-course")$nested_cols)
  expect_identical(get_fit_profile("time-course")$input_assay, "LogFoldChange")
  # the description of the record says so
  expect_match(tc$description, "whose cells nest the concentration and the duration, the two roles of nested_roles",
               fixed = TRUE)
  expect_match(tc$description, "nest the concentration only", fixed = TRUE)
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
  for (rec in recs[names(recs) != "time-course"]) {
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
                        "time-course" = c("RawTreated", "Controls", "LogFoldChange")))
  expect_identical(vapply(recs, function(r) r$partner_drug_allowed, logical(1)),
                   c("single-agent" = FALSE, combination = TRUE, "co-dilution" = TRUE, "time-course" = TRUE))
  expect_identical(vapply(recs, function(r) r$report, logical(1)),
                   c("single-agent" = TRUE, combination = TRUE, "co-dilution" = FALSE, "time-course" = FALSE))
})


test_that("the time-course record requires what validate_SE() demands of a time-course SE", {
  skip_if(!"data_type" %in% names(formals(validate_SE)),
          paste("validate_SE() of the installed gDRutils does not accept",
                "data_type = 'time-course' (the time-course support is not merged yet)"))
  required <- c("RawTreated", "Controls", "LogFoldChange")
  expect_identical(get_experiment_type("time-course")$required_assays, required)
  # a minimal SE that holds exactly the required assays: RawTreated and Controls of a combination SE
  # and LogFoldChange (the same layout as Normalized)
  se <- get_synthetic_data("combo_matrix_small")[["combination"]]
  SummarizedExperiment::assay(se, "LogFoldChange") <- SummarizedExperiment::assay(se, "Normalized")
  SummarizedExperiment::assays(se) <- SummarizedExperiment::assays(se)[required]
  expect_setequal(SummarizedExperiment::assayNames(se), required)
  fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
  expect_false(fails(validate_SE(se, data_type = "time-course")))
  # each required assay is needed, and the assays of the other types are not
  for (a in required) {
    se_a <- se
    SummarizedExperiment::assay(se_a, a) <- NULL
    expect_true(fails(validate_SE(se_a, data_type = "time-course")), info = a)
  }
  expect_true(fails(validate_SE(se)))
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
  # legacy record is checked against the pipeline lists below. Which golden objects exist may change:
  # the test needs single-agent and combination ones among them.
  expect_true(all(c("single-agent", "combination") %in% seen))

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
  # time-course: the standard assays next to RawTreated, Controls and LogFoldChange, as the end-point types
  expect_identical(stage("time-course", "raw", "controls", "normalized"),
                   c("RawTreated", "Controls", "LogFoldChange", "Normalized"))
  expect_identical(stage("time-course", "averaged"), "Averaged")
  expect_identical(stage("time-course", "metrics", "other"), "Metrics")
  # what is declared and not required yet is what validate_SE() validates when present
  tc <- get_experiment_type("time-course")
  expect_setequal(setdiff(unlist(tc$assays, use.names = FALSE), tc$required_assays),
                  gDRutils:::.TIME_COURSE_STANDARD_ASSAYS)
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
  # no built-in record breaks one: the time-course record read the undeclared GrowthRates through
  # the profile time-course-metrics until it was given the standard profile, which reads Averaged
  tc <- recs[["time-course"]]
  expect_length(Filter(length, lapply(recs, function(r) r$invariant_exceptions)), 0L)
  expect_identical(tc$invariant_exceptions, character(0))
  expect_identical(setdiff(tc$required_assays, unlist(tc$assays)), character(0))
  expect_identical(get_fit_profile(tc$fit_profiles[[1]])$input_assay, "Averaged")
  expect_true("Averaged" %in% tc$assays$averaged)
  # the legacy profile that reads GrowthRates is not in the record any more
  expect_identical(get_fit_profile("time-course-metrics")$input_assay, "GrowthRates")
  expect_false("time-course-metrics" %in% tc$fit_profiles)
  expect_false(grepl("An intentional exception", tc$description, fixed = TRUE))
  expect_match(tc$description, "time-course-standard", fixed = TRUE)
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
    # normalizations and metrics are arrays of objects, whose character fields are arrays too
    expect_true(is.list(parsed$normalizations) && is.null(names(parsed$normalizations)), info = nm)
    expect_true(is.list(parsed$metrics) && is.null(names(parsed$metrics)), info = nm)
    for (n in parsed$normalizations) {
      expect_true(is.list(n$requires) && is.null(names(n$requires)), info = paste(nm, n$id))
    }
    for (m in parsed$metrics) {
      expect_true(is.list(m$normalizations) && is.null(names(m$normalizations)), info = paste(nm, m$name))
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
  # a requirement of one element, of two, and of none; a metric that applies to all normalizations
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("time-course")),
               '"requires":["duration"]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"requires":["cellline_ref_div_time","duration"]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"requires":[]', fixed = TRUE)
  expect_match(gDRutils:::.experiment_record_json(get_experiment_type("single-agent")),
               '"better":"lower","normalizations":[]', fixed = TRUE)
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
           '"nested_cols_note":"","description":""}},',
           '"normalizations":[{"id":"GR","label":"GR","description":',
           '"Declared by the slicing values of the fit profile \'biochemical\'","requires":[],',
           '"direction":"none","unit":""},',
           '{"id":"RV","label":"RV","description":"Declared by the slicing values of the fit profile ',
           '\'biochemical\'","requires":[],"direction":"none","unit":""}],"metrics":[],"report":false,',
           '"fixed_headers":["normalization_type","fit_source","ReadoutValue"],',
           '"invariant_exceptions":[],"steps":null}')
  )
  expect_identical(entry$record_id, "d535c94e5576")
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


####
# Normalizations and metrics of a record
####

# The entries of a toy type for an enzyme: its own normalization, enzyme inhibition (EI), and two metrics.
ei_normalizations <- function() {
  list(list(id = "EI", label = "Enzyme inhibition (percent)",
            description = "Inhibition of the enzyme activity relative to the uninhibited control",
            requires = "enzyme_activity_control", direction = "higher_is_stronger", unit = "percent"))
}
ei_metrics <- function() {
  list(list(name = "xc50", label = "IC50", better = "lower"),
       list(name = "x_max", label = "Maximal inhibition", better = "higher",
            normalizations = "EI"))
}
register_ei <- function(...) {
  register_toy("enzyme-inhibition", "ei", slicing_values = "EI", ...)
}

# the ids of the normalizations of a record, and the names of its metrics
norm_ids <- function(rec) vapply(rec$normalizations, function(n) n$id, character(1))
metric_names <- function(rec) vapply(rec$metrics, function(m) m$name, character(1))


test_that("a registered type declares its own normalizations and metrics, EI for an enzyme", {
  with_toy_scope({
    rec <- register_ei(normalizations = ei_normalizations(), metrics = ei_metrics())
    expect_identical(norm_ids(rec), "EI")
    expect_identical(get_experiment_normalizations("enzyme-inhibition"), "EI")
    expect_identical(get_experiment_normalizations("ei"), "EI")
    n <- rec$normalizations[[1]]
    expect_identical(names(n), c("id", "label", "description", "requires", "direction", "unit"))
    expect_identical(n$label, "Enzyme inhibition (percent)")
    expect_identical(n$requires, "enzyme_activity_control")
    expect_identical(n$direction, "higher_is_stronger")
    expect_identical(n$unit, "percent")
    expect_identical(metric_names(rec), c("xc50", "x_max"))
    expect_identical(names(rec$metrics[[1]]), c("name", "label", "better", "normalizations"))
    # a metric with no list of normalizations applies to all, one with a list keeps it
    expect_identical(rec$metrics[[1]]$normalizations, character(0))
    expect_identical(rec$metrics[[2]]$normalizations, "EI")
    expect_null(rec$metrics[[1]]$unit)
    expect_null(rec$metrics[[2]]$unit)
    expect_identical(rec$metrics[[2]]$better, "higher")
    # the record is what the registry returns, by name and by key
    expect_identical(get_experiment_type("ei"), rec)
    # the fields are in the record after the fit profiles, in the order of the layout
    expect_identical(names(rec)[match(c("profiles", "normalizations", "metrics", "report"), names(rec))],
                     c("profiles", "normalizations", "metrics", "report"))
    expect_identical(which(names(rec) == "normalizations"), which(names(rec) == "profiles") + 1L)
    expect_identical(which(names(rec) == "metrics"), which(names(rec) == "normalizations") + 1L)
  })
})


test_that("the entries of normalizations and metrics get defaults, and an explicit list overrides the derivation", {
  with_toy_scope({
    # only id and label: description empty, nothing required, no direction, no unit declared;
    # unknown fields are dropped
    rec <- register_ei(normalizations = list(list(id = "EI", label = "Enzyme inhibition", comment = "dropped")),
                       metrics = list(list(name = "xc50", label = "IC50")))
    expect_identical(rec$normalizations,
                     list(list(id = "EI", label = "Enzyme inhibition", description = "", requires = character(0),
                               direction = "none", unit = "")))
    expect_identical(rec$metrics,
                     list(list(name = "xc50", label = "IC50", better = "none",
                               normalizations = character(0))))
    # an explicit list overrides the derivation: the derived label would be the id, here it is not;
    # more ids than the slicing values are allowed
    rec2 <- register_toy(slicing_values = c("GR", "RV"),
                         normalizations = list(list(id = "RV", label = "Relative viability"),
                                               list(id = "GR", label = "GR value"),
                                               list(id = "EI", label = "Enzyme inhibition")))
    expect_identical(get_experiment_normalizations("biochemical"), c("RV", "GR", "EI"))
    expect_identical(vapply(rec2$normalizations, function(n) n$label, character(1)),
                     c("Relative viability", "GR value", "Enzyme inhibition"))
  })
})


test_that("normalizations are derived from the slicing values of the fit profiles, with generic labels", {
  with_toy_scope({
    rec <- register_toy()
    expect_identical(get_experiment_normalizations("biochemical"), c("GR", "RV"))
    for (n in rec$normalizations) {
      # generic: the id is the label, nothing is required, no direction, the description names the profile
      expect_identical(n$label, n$id)
      expect_identical(n$requires, character(0))
      expect_identical(n$direction, "none")
      # a derived normalization declares no unit: a unit is never assumed
      expect_identical(n$unit, "")
      expect_identical(n$description, "Declared by the slicing values of the fit profile 'biochemical'")
    }
    # the metrics stay empty
    expect_identical(rec$metrics, list())
    expect_identical(metric_names(rec), character(0))

    # one slicing value, another one
    expect_identical(get_experiment_normalizations(register_toy(slicing_values = "EI")$name), "EI")
    # a profile without slicing values (all values found in the data) declares nothing
    rec0 <- register_toy(slicing_values = NULL)
    expect_identical(rec0$normalizations, list())
    expect_identical(get_experiment_normalizations("biochemical"), character(0))

    # two profiles: the union, in the order of the profiles, each id once
    register_fit_profile("biochemical2", slicing_cols = "normalization_type", slicing_values = c("RV", "EI"),
                         input_assay = "Averaged")
    rec2 <- register_toy(fit_profiles = c("biochemical", "biochemical2"))
    expect_identical(norm_ids(rec2), c("GR", "RV", "EI"))
    expect_match(rec2$normalizations[[3]]$description, "'biochemical2'", fixed = TRUE)
    expect_match(rec2$normalizations[[2]]$description, "'biochemical'", fixed = TRUE)
    # a profile with slicing values and one without
    register_fit_profile("biochemical2", slicing_cols = "normalization_type", input_assay = "Averaged")
    expect_identical(get_experiment_normalizations(register_toy(fit_profiles = c("biochemical", "biochemical2"))$name),
                     c("GR", "RV"))
  })
})


test_that("every slicing value of a fit profile must be declared, and the error names the missing id", {
  with_toy_scope({
    declared <- function(...) lapply(c(...), function(id) list(id = id, label = id))
    expect_error(register_toy(normalizations = declared("RV")),
                 "normalization(s) 'GR' are not declared", fixed = TRUE)
    expect_error(register_toy(normalizations = declared("GR")),
                 "normalization(s) 'RV' are not declared", fixed = TRUE)
    expect_error(register_toy(normalizations = declared("RV")), "fit profile 'biochemical' slices by 'GR', 'RV'")
    expect_error(register_toy(normalizations = list()),
                 "normalization(s) 'GR', 'RV' are not declared", fixed = TRUE)
    # an empty list is a declaration, not the default
    expect_error(register_toy(normalizations = list()), "declared: none")
    expect_error(register_toy(normalizations = declared("EI")), "declared: EI")
    # the second profile of the type counts too, and the message says which one
    register_fit_profile("biochemical2", slicing_cols = "normalization_type", slicing_values = "EI",
                         input_assay = "Averaged")
    expect_error(register_toy(fit_profiles = c("biochemical", "biochemical2"), normalizations = declared("GR", "RV")),
                 "fit profile 'biochemical2' slices by 'EI'")
    expect_error(register_toy(fit_profiles = c("biochemical", "biochemical2"), normalizations = declared("GR", "RV")),
                 "normalization(s) 'EI' are not declared", fixed = TRUE)
    # nothing was registered by the failed calls
    expect_identical(get_supported_experiments(), unname(old_supported))
    # all of them declared: accepted
    expect_silent(register_toy(fit_profiles = c("biochemical", "biochemical2"),
                               normalizations = declared("GR", "RV", "EI")))
    # a type whose profiles slice by nothing needs no declaration
    register_fit_profile("biochemical", slicing_cols = "normalization_type", input_assay = "Averaged")
    expect_silent(register_experiment_type("bare", "bar", "concentration", list(averaged = "Averaged"), "biochemical",
                                           normalizations = list()))
  })
})


test_that("only a fit profile that slices by normalization_type has to declare its slicing values", {
  with_toy_scope({
    # a profile that slices by assay_type: its values are not normalizations
    register_fit_profile("biochemical2", slicing_cols = "assay_type", slicing_values = c("Averaged", "Normalized"),
                         input_assay = "Averaged")
    rec <- register_toy(fit_profiles = "biochemical2", normalizations = list())
    expect_identical(rec$normalizations, list())
    expect_silent(register_toy(name = "assay-sliced", key = "asl", fit_profiles = "biochemical2"))
    # not derived either, when none are given
    expect_identical(get_experiment_normalizations("assay-sliced"), character(0))
    # declaring some other normalization is fine
    expect_identical(get_experiment_normalizations(
      register_toy(name = "assay-sliced2", key = "asl2", fit_profiles = "biochemical2",
                   normalizations = list(list(id = "RV", label = "RV")))$name), "RV")
    # a profile that slices by normalization_type with an undeclared value is still refused, by id
    expect_error(register_toy(name = "mixed", key = "mix", slicing_values = c("RV", "EI"),
                              fit_profiles = c("biochemical", "biochemical2"),
                              normalizations = list(list(id = "RV", label = "RV"))),
                 "normalization(s) 'EI' are not declared", fixed = TRUE)
    # a profile that slices by several columns, normalization_type among them, is held to the rule
    register_fit_profile("biochemical2", slicing_cols = c("assay_type", "normalization_type"),
                         slicing_values = "EI", input_assay = "Averaged")
    expect_error(register_toy(name = "both", key = "bth", fit_profiles = "biochemical2", normalizations = list()),
                 "normalization(s) 'EI' are not declared", fixed = TRUE)
  })

  # the stored-record reader applies the same rule
  entry <- with_toy_scope({
    register_toy()
    gDRutils:::.experiment_type_entry("biochemical")
  })
  read <- gDRutils:::.read_experiment_type_entry
  body <- entry$record$profiles$biochemical
  by_assay <- body
  by_assay$slicing_cols <- "assay_type"
  by_norm <- body
  by_norm$slicing_values <- "EI"
  expect_error(read(forge_entry(entry, profiles = list(biochemical = by_norm), normalizations = list())),
               "normalization(s) 'EI' are not declared", fixed = TRUE)
  expect_error(read(forge_entry(entry, profiles = list(biochemical = by_norm),
                                normalizations = list(list(id = "RV", label = "RV")))),
               "normalization(s) 'EI' are not declared", fixed = TRUE)
  stored <- forge_entry(entry, profiles = list(biochemical = by_assay), normalizations = list())
  expect_identical(read(stored)$normalizations, list())
})


test_that("a normalization without an id or without a label is refused", {
  with_toy_scope({
    reg <- function(n) register_ei(normalizations = n)
    expect_error(reg(list(list(label = "Enzyme inhibition"))), "normalizations[[1]] has no usable id (missing)",
                 fixed = TRUE)
    expect_error(reg(list(list(id = "EI", label = "x"), list(label = "No id"))), "normalizations[[2]] has no usable id",
                 fixed = TRUE)
    expect_error(reg(list(list(id = "EI"))), "The normalization 'EI' has no label", fixed = TRUE)
    expect_error(reg(list(list(id = "EI", label = ""))), "The normalization 'EI' has no label", fixed = TRUE)
    expect_error(reg(list(list(id = "EI", label = NA_character_))), "has no label")
    expect_error(reg(list(list(id = "EI", label = c("a", "b")))), "has no label")
    expect_error(reg(list(list(id = "", label = "x"))), "has no usable id")
    expect_error(reg(list(list(id = "E I", label = "x"))), "has no usable id")
    expect_error(reg(list(list(id = NA_character_, label = "x"))), "has no usable id")
    expect_error(reg(list(list(id = 1, label = "x"))), "has no usable id")
    expect_false("enzyme-inhibition" %in% get_supported_experiments())
    # an entry that is not a named list, a bare entry, a character vector
    expect_error(reg(list("EI")), "must be a named list with at least the fields id and label")
    expect_error(reg(list(id = "EI", label = "x")), "must be a list of entries")
    expect_error(reg("EI"), "must be a list of entries")
    # the id and the label alone are enough
    expect_silent(reg(list(list(id = "EI", label = "Enzyme inhibition"))))
  })
})


test_that("the ids of the normalizations are unique", {
  with_toy_scope({
    dup <- list(list(id = "EI", label = "one"), list(id = "EI", label = "two"))
    expect_error(register_ei(normalizations = dup),
                 "The ids of the normalizations must be unique; 'EI' is declared more than once", fixed = TRUE)
    both <- c(dup, list(list(id = "RV", label = "RV"), list(id = "RV", label = "RV")))
    expect_error(register_ei(normalizations = both), "'EI', 'RV' is declared", fixed = TRUE)
    expect_false("enzyme-inhibition" %in% get_supported_experiments())
    # ids that differ by case are different ids
    expect_silent(register_toy(slicing_values = NULL,
                               normalizations = list(list(id = "EI", label = "a"), list(id = "ei", label = "b"))))
  })
})


test_that("the other fields of a normalization are checked against their vocabulary", {
  with_toy_scope({
    one <- function(...) register_ei(normalizations = list(c(list(id = "EI", label = "Enzyme inhibition"), list(...))))
    expect_error(one(direction = "up"), "direction")
    expect_error(one(direction = "up"), "lower_is_stronger")
    expect_error(one(direction = c("lower_is_stronger", "none")), "direction")
    expect_error(one(direction = NA_character_), "direction")
    expect_error(one(description = 1), "description")
    expect_error(one(requires = c("a", "a")), "requires")
    expect_error(one(requires = ""), "requires")
    for (d in c("lower_is_stronger", "higher_is_stronger", "none")) {
      expect_identical(one(direction = d)$normalizations[[1]]$direction, d)
    }
    expect_identical(one(requires = c("a", "b"))$normalizations[[1]]$requires, c("a", "b"))
  })
})


test_that("the unit of a normalization is from a vocabulary, and is never assumed", {
  # the vocabulary, as the documentation gives it
  expect_identical(gDRutils:::.EXPERIMENT_NORMALIZATION_UNITS, c("dimensionless", "percent", ""))
  with_toy_scope({
    one <- function(...) {
      register_ei(normalizations = list(c(list(id = "EI", label = "Enzyme inhibition"), list(...))))
    }
    # every word of the vocabulary is accepted and kept
    for (u in c("dimensionless", "percent", "")) {
      expect_identical(one(unit = u)$normalizations[[1]]$unit, u, info = u)
    }
    # a registered type that says nothing declares nothing: the default is "", never "dimensionless"
    expect_identical(one()$normalizations[[1]]$unit, "")
    expect_identical(
      register_ei(normalizations = list(list(id = "EI", label = "x", unit = NULL)))$normalizations[[1]]$unit, "")
    # the derived normalizations (normalizations = NULL) declare no unit either
    expect_identical(vapply(register_toy()$normalizations, function(n) n$unit, character(1)), c("", ""))
    # anything else is refused, with the vocabulary in the message
    unregister_experiment_type("enzyme-inhibition")
    for (bad in c("fraction", "Fraction", "PERCENT", "Dimensionless", "pct", "%", "uM", "ratio", " percent",
                  "percent ")) {
      expect_error(one(unit = bad), "has the unit", info = bad)
      expect_error(one(unit = bad), "'dimensionless', 'percent'", fixed = TRUE, info = bad)
    }
    expect_error(one(unit = "pct"), "The normalization 'EI' has the unit 'pct'", fixed = TRUE)
    expect_error(one(unit = NA_character_), "has the unit")
    expect_error(one(unit = 1), "has the unit")
    # "fraction" is not in the vocabulary
    expect_error(one(unit = "fraction"), "The normalization 'EI' has the unit 'fraction'", fixed = TRUE)
    expect_error(one(unit = c("dimensionless", "percent")), "has the unit")
    expect_error(one(unit = TRUE), "has the unit")
    expect_false("enzyme-inhibition" %in% get_supported_experiments())
  })
})


test_that("a metric has no unit field: a unit given for a metric is dropped like any unknown field", {
  with_toy_scope({
    norm <- list(list(id = "EI", label = "Enzyme inhibition", unit = "percent"))
    metrics <- list(list(name = "xc50", label = "IC50", better = "lower"))
    plain <- register_ei(normalizations = norm, metrics = metrics)
    expect_identical(names(plain$metrics[[1]]), c("name", "label", "better", "normalizations"))
    # an unknown field of a metric is dropped without an error, the unit among them, whatever its value
    for (u in list("concentration", "uM", "", NA_character_, 1, c("a", "b"), NULL)) {
      given <- list(list(name = "xc50", label = "IC50", better = "lower", unit = u, comment = "dropped"))
      rec <- register_ei(normalizations = norm, metrics = given)
      expect_identical(rec$metrics, plain$metrics, info = deparse(u))
    }
    # the normalization keeps its unit
    expect_identical(plain$normalizations[[1]]$unit, "percent")
  })
})


test_that("a metric needs a name and a label, unique names, and a vocabulary for better", {
  with_toy_scope({
    reg <- function(m) register_ei(normalizations = ei_normalizations(), metrics = m)
    expect_error(reg(list(list(label = "IC50"))), "metrics[[1]] has no usable name (missing)", fixed = TRUE)
    expect_error(reg(list(list(name = "x c", label = "IC50"))), "metrics[[1]] has no usable name", fixed = TRUE)
    expect_error(reg(list(list(name = "xc50"))), "The metric 'xc50' has no label", fixed = TRUE)
    expect_error(reg(list(list(name = "xc50", label = ""))), "The metric 'xc50' has no label", fixed = TRUE)
    expect_error(reg(list(list(name = "xc50", label = "IC50", better = "best"))), "better")
    expect_error(reg(list(list(name = "xc50", label = "IC50", better = "best"))), "lower")
    expect_error(reg(list(list(name = "xc50", label = "IC50"), list(name = "xc50", label = "again"))),
                 "The names of the metrics must be unique; 'xc50' is declared more than once", fixed = TRUE)
    # an entry that is not a named list, a bare entry, a character vector
    expect_error(reg(list("xc50")), "must be a named list with at least the fields name and label")
    expect_error(reg(list(name = "xc50", label = "IC50")), "must be a list of entries")
    expect_error(reg("xc50"), "must be a list of entries")
    # a metric applies to normalizations the record declares
    expect_error(reg(list(list(name = "xc50", label = "IC50", normalizations = "RV"))),
                 paste0("The metric 'xc50' applies to the normalization(s) 'RV', which the record does not declare ",
                        "(declared: EI)"),
                 fixed = TRUE)
    expect_error(reg(list(list(name = "xc50", label = "IC50", normalizations = c("EI", "GR", "RV")))),
                 "'GR', 'RV'", fixed = TRUE)
    expect_error(reg(list(list(name = "xc50", label = "IC50", normalizations = c("EI", "EI")))), "normalizations")
    expect_false("enzyme-inhibition" %in% get_supported_experiments())
    for (b in c("lower", "higher", "none")) {
      expect_identical(reg(list(list(name = "xc50", label = "IC50", better = b)))$metrics[[1]]$better, b)
    }
    # no metric at all is a declaration too
    expect_identical(reg(list())$metrics, list())
  })
})


test_that("get_experiment_normalizations returns the ids as a plain character vector", {
  expect_identical(get_experiment_normalizations("single-agent"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("sa"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("combination"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("combo"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("co-dilution"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("cd"), c("RV", "GR"))
  expect_identical(get_experiment_normalizations("time-course"), c("RV", "GR"))
  for (nm in names(get_experiment_types())) {
    ids <- get_experiment_normalizations(nm)
    expect_type(ids, "character")
    expect_null(names(ids))
    expect_null(attributes(ids))
  }
  # a type that declares none
  with_toy_scope({
    register_toy(slicing_values = NULL)
    expect_identical(get_experiment_normalizations("biochemical"), character(0))
  })
  # the valid names are listed for an unknown type
  expect_error(get_experiment_normalizations("bogus"), "Unknown experiment type 'bogus'")
  expect_error(get_experiment_normalizations("bogus"), "single-agent, combination, co-dilution, time-course")
  expect_error(get_experiment_normalizations(1))
  expect_error(get_experiment_normalizations(c("sa", "combo")))
})


test_that("the registry returns the normalizations of a registered type and drops them with the type", {
  with_toy_scope({
    register_ei(normalizations = ei_normalizations())
    expect_true("EI" %in% unlist(lapply(get_experiment_types(), norm_ids)))
    expect_identical(get_experiment_normalizations("enzyme-inhibition"), "EI")
    unregister_experiment_type("enzyme-inhibition")
    expect_error(get_experiment_normalizations("enzyme-inhibition"), "Unknown experiment type")
  })
  expect_false("EI" %in% unlist(lapply(get_experiment_types(), norm_ids)))
})


####
# The stored record with normalizations and metrics
####

test_that("a record with normalizations and metrics survives JSON and qs2 and keeps its id", {
  entry <- with_toy_scope({
    register_ei(normalizations = ei_normalizations(), metrics = ei_metrics())
    gDRutils:::.experiment_type_entry("enzyme-inhibition")
  })
  expect_false("enzyme-inhibition" %in% get_supported_experiments())
  read <- gDRutils:::.read_experiment_type_entry

  # the entry as it is, through JSON, and through an SE
  expect_identical(read(entry), entry$record)
  back <- jsonlite::fromJSON(gDRutils:::.experiment_entry_json(entry), simplifyVector = FALSE)
  expect_identical(read(back), entry$record)
  expect_identical(norm_ids(read(back)), "EI")
  expect_identical(metric_names(read(back)), c("xc50", "x_max"))
  se <- toy_se()
  S4Vectors::metadata(se)[["experiment_type"]] <- entry
  f <- tempfile(fileext = ".qs2")
  on.exit(unlink(f), add = TRUE)
  qs2::qs_save(se, f)
  expect_identical(gDRutils:::.stored_experiment_type(qs2::qs_read(f)), entry$record)
  expect_identical(gDRutils:::.experiment_record_for("enzyme-inhibition", qs2::qs_read(f)), entry$record)
  # the JSON of the record, read back as a record, is the record
  json <- gDRutils:::.experiment_record_json(entry$record)
  expect_identical(gDRutils:::.normalize_experiment_record(jsonlite::fromJSON(json, simplifyVector = FALSE)),
                   entry$record)
  # one-element and several-element arrays inside the entries
  expect_match(json, '"requires":["enzyme_activity_control"]', fixed = TRUE)
  expect_match(json, '"normalizations":["EI"]', fixed = TRUE)
  expect_match(json, '"normalizations":[]', fixed = TRUE)
})


test_that("the record_id covers the normalizations and the metrics", {
  id <- function(normalizations = ei_normalizations(), metrics = ei_metrics(), ...) {
    with_toy_scope({
      register_ei(normalizations = normalizations, metrics = metrics, ...)
      gDRutils:::.experiment_type_entry("enzyme-inhibition")$record_id
    })
  }
  base_id <- id()
  expect_match(base_id, "^[0-9a-f]{12}$")
  # the same content, the same id
  expect_identical(id(), base_id)

  # a field of the first normalization changed
  with_norm <- function(field, value) {
    n <- ei_normalizations()
    n[[1]][[field]] <- value
    id(normalizations = n)
  }
  new_values <- list(label = "Other label", description = "other", direction = "none", unit = "dimensionless")
  for (field in names(new_values)) {
    expect_false(identical(with_norm(field, new_values[[field]]), base_id), info = paste("normalization", field))
  }
  expect_false(identical(with_norm("requires", "another_requirement"), base_id), info = "requires")
  expect_false(identical(with_norm("requires", c("a", "b")), base_id), info = "two requirements")
  expect_false(identical(with_norm("requires", character(0)), base_id), info = "no requirement")
  # a normalization added (the profile slices by EI only, so a second one is allowed but not needed)
  expect_false(identical(id(normalizations = c(ei_normalizations(), list(list(id = "RV", label = "RV")))), base_id),
               info = "a normalization added")

  # a field of the first metric changed
  with_metric <- function(field, value, which = 1L) {
    m <- ei_metrics()
    m[[which]][[field]] <- value
    id(metrics = m)
  }
  new_values <- list(name = "xc50_other", label = "Other", better = "higher")
  for (field in names(new_values)) {
    expect_false(identical(with_metric(field, new_values[[field]]), base_id), info = paste("metric", field))
  }
  # a unit given for a metric is dropped, so the id does not change
  expect_identical(with_metric("unit", "nM"), base_id)
  expect_false(identical(with_metric("normalizations", character(0), 2L), base_id), info = "metric normalizations")
  expect_false(identical(id(metrics = ei_metrics()[1]), base_id), info = "a metric removed")
  expect_false(identical(id(metrics = list()), base_id), info = "no metric")
  # the order of the metrics is part of the record
  expect_false(identical(id(metrics = rev(ei_metrics())), base_id), info = "order of the metrics")
})


test_that("a stored record meets the rules of normalizations and metrics, not weaker ones", {
  entry <- with_toy_scope({
    register_ei(normalizations = ei_normalizations(), metrics = ei_metrics())
    gDRutils:::.experiment_type_entry("enzyme-inhibition")
  })
  read <- gDRutils:::.read_experiment_type_entry
  forge <- function(...) forge_entry(entry, ...)
  rec <- entry$record
  expect_identical(read(entry), rec)

  # normalizations changed, and no metric (the metric x_max applies to EI, so it would be refused first)
  with_norms <- function(f) forge(normalizations = f(rec$normalizations), metrics = list())
  # the fit profile slices by EI: EI must be declared (the rule of registration, in the reader)
  expect_error(read(forge(normalizations = list(), metrics = list())), "normalization(s) 'EI' are not declared",
               fixed = TRUE)
  expect_error(read(with_norms(function(n) list(list(id = "RV", label = "Relative viability")))),
               "normalization(s) 'EI' are not declared", fixed = TRUE)
  expect_error(read(with_norms(function(n) list(list(id = "RV", label = "Relative viability")))),
               "declared: RV", fixed = TRUE)
  # ids unique
  expect_error(read(with_norms(function(n) c(n, n))), "ids of the normalizations must be unique")
  # an entry without id or without label
  expect_error(read(with_norms(function(n) c(n, list(list(label = "No id"))))), "has no usable id")
  expect_error(read(with_norms(function(n) c(n, list(list(id = "RV"))))), "'RV' has no label")
  without_label <- function(n) {
    n[[1]]$label <- ""
    n
  }
  without_id <- function(n) {
    n[[1]]$id <- NULL
    n
  }
  expect_error(read(with_norms(without_label)), "'EI' has no label")
  expect_error(read(with_norms(without_id)), "has no usable id")
  # the vocabulary
  bad_direction <- function(n) {
    n[[1]]$direction <- "up"
    n
  }
  expect_error(read(with_norms(bad_direction)), "direction")
  # the unit of a normalization is from its vocabulary: a forged unit is refused, whatever the id says
  bad_unit <- function(n) {
    n[[1]]$unit <- "pct"
    n
  }
  expect_error(read(with_norms(bad_unit)), "The normalization 'EI' has the unit 'pct'", fixed = TRUE)
  expect_error(read(with_norms(function(n) {
    n[[1]]$unit <- "Percent"
    n
  })), "has the unit 'Percent'", fixed = TRUE)
  expect_error(read(with_norms(function(n) {
    n[[1]]$unit <- NA_character_
    n
  })), "has the unit")
  # "fraction" is not in the vocabulary: a forged stored record with it is refused
  expect_error(read(with_norms(function(n) {
    n[[1]]$unit <- "fraction"
    n
  })), "The normalization 'EI' has the unit 'fraction'", fixed = TRUE)
  for (u in c("dimensionless", "percent", "")) {
    expect_identical(read(with_norms(function(n) {
      n[[1]]$unit <- u
      n
    }))$normalizations[[1]]$unit, u)
  }
  # a metric of a stored record that still carries a unit key (written by an earlier head of the design) is
  # read, and the key is ignored like any unknown field; the record_id covers the content without it
  for (u in list("concentration", "tampered", "", 1, c("a", "b"))) {
    with_unit <- rec$metrics
    with_unit[[1]]$unit <- u
    expect_identical(read(forge(metrics = with_unit)), rec, info = deparse(u))
  }
  # metrics
  with_metrics <- function(f) forge(metrics = f(rec$metrics))
  expect_error(read(with_metrics(function(m) c(m, m))), "names of the metrics must be unique")
  expect_error(read(with_metrics(function(m) c(m, list(list(label = "No name"))))), "has no usable name")
  expect_error(read(with_metrics(function(m) c(m, list(list(name = "rss"))))), "'rss' has no label")
  bad_better <- function(m) {
    m[[1]]$better <- "best"
    m
  }
  unknown_normalization <- function(m) {
    m[[1]]$normalizations <- "RV"
    m
  }
  expect_error(read(with_metrics(bad_better)), "better")
  expect_error(read(with_metrics(unknown_normalization)),
               "applies to the normalization(s) 'RV', which the record does not declare", fixed = TRUE)
  # the fields are required in a stored record (the layout of version 1 has them)
  for (field in c("normalizations", "metrics")) {
    lacking <- entry
    lacking$record[[field]] <- NULL
    expect_error(read(lacking), paste0("lacks the field(s) '", field, "'"), fixed = TRUE)
  }
  not_list <- entry
  not_list$record$normalizations <- "EI"
  expect_error(read(not_list), "must be a list of entries")
  # the id follows the content: an edit of a label without a new id is refused
  edited <- entry
  edited$record$normalizations[[1]]$label <- "tampered"
  expect_error(read(edited), "does not match its content")
  edited <- entry
  edited$record$metrics[[1]]$label <- "tampered"
  expect_error(read(edited), "does not match its content")
  # an unknown key of a metric is not content: the id still matches
  edited <- entry
  edited$record$metrics[[1]]$unit <- "tampered"
  expect_identical(read(edited), rec)
  edited <- entry
  edited$record$normalizations[[1]]$unit <- "dimensionless"
  expect_error(read(edited), "does not match its content")
  # and through an SE
  se <- toy_se()
  S4Vectors::metadata(se)[["experiment_type"]] <- forge(normalizations = list(), metrics = list())
  expect_error(gDRutils:::.stored_experiment_type(se), "normalization(s) 'EI' are not declared", fixed = TRUE)
  expect_error(gDRutils:::.experiment_record_for("enzyme-inhibition", se), "are not declared")
})


####
# Pins of the normalizations and metrics of the built-in records
####

test_that("the built-in records declare RV and GR, the time-course record with its own descriptions", {
  # the ids, in the order of the declaration
  recs <- get_experiment_types()
  expect_identical(lapply(recs, norm_ids),
                   list("single-agent" = c("RV", "GR"), combination = c("RV", "GR"),
                        "co-dilution" = c("RV", "GR"), "time-course" = c("RV", "GR")))
  # LogFoldChange, the assay of the time-course record, is not a normalization of its own, and neither
  # NGR nor RATE is declared by any record
  expect_false("LogFoldChange" %in% norm_ids(recs[["time-course"]]))
  expect_false(any(c("NGR", "RATE") %in% unlist(lapply(recs, norm_ids))))

  rv <- list(id = "RV", label = "Relative Viability",
             description = paste("Corrected readout of the treated wells divided by the untreated readout of the",
                                 "control wells; 1 means no change from untreated cells"),
             requires = character(0), direction = "lower_is_stronger", unit = "dimensionless")
  gr <- list(id = "GR", label = "GR value",
             description = paste("Growth-rate corrected response. Computed from the day 0 readouts when every well",
                                 "has one, otherwise back-calculated from the reference division time of the cell",
                                 "line and the treatment duration (the data listed in requires); NA when neither is",
                                 "available or the division time is longer than 1.5 times the duration"),
             requires = c("cellline_ref_div_time", "duration"), direction = "lower_is_stronger",
             unit = "dimensionless")
  tc_rv <- list(id = "RV", label = "Relative Viability",
                description = paste("Mean over the frames of a time window [start, end) of the relative viability",
                                    "of each frame, per well first and then over the replicate wells. The relative",
                                    "viability of a frame is the readout of the treated well divided by the 25",
                                    "percent trimmed mean of the vehicle readouts of the same plate, cell line and",
                                    "frame; 1 means no change from the vehicle. A frame without a vehicle readout",
                                    "has no value: it is left out of the mean, with a warning that gives the number",
                                    "of frames dropped, and the window has no value (NA) when no frame has one. One",
                                    "value per window: period is its name; the values of single frames are not",
                                    "stored"),
                requires = "duration", direction = "lower_is_stronger", unit = "dimensionless")
  tc_gr <- list(id = "GR", label = "GR value",
                description = paste("Growth-rate inhibition over a time window [start, end): 2^(rate / control rate)",
                                    "- 1 per well, where rate is the slope of LogFoldChange against Duration over",
                                    "all the frames of the window (per day) and control rate is the mean of the",
                                    "slopes of the vehicle wells of the same plate, cell line and window; the value",
                                    "is the mean over the replicate wells. 1 means no effect on growth, 0",
                                    "cytostatic, -1 complete killing. One value per window: period is its name"),
                requires = "duration", direction = "lower_is_stronger", unit = "dimensionless")
  for (nm in c("single-agent", "combination", "co-dilution")) {
    expect_identical(recs[[nm]]$normalizations, list(rv, gr), info = nm)
  }
  expect_identical(recs[["time-course"]]$normalizations, list(tc_rv, tc_gr))
  # RV and GR are treated alike: a value of a window, named by period, over the frames [start, end)
  for (d in c(tc_rv$description, tc_gr$description)) {
    expect_match(d, "time window [start, end)", fixed = TRUE)
    expect_match(d, "period is its name", fixed = TRUE)
  }
  # the frames without a value (no vehicle) are left out of the mean, and none left means NA
  expect_match(tc_rv$description, "left out of the mean", fixed = TRUE)
  expect_match(tc_rv$description, "(NA) when no frame has one", fixed = TRUE)
})


test_that("the normalizations of the built-in records agree with the fit profiles and the labels of the code", {
  # the pristine fit profiles of the package, not the session's registry, which a user may have changed
  profiles <- jsonlite::read_json(system.file("extdata", "fit_profiles.json", package = "gDRutils"))
  slicing <- function(p) as.character(unlist(profiles$profiles[[p]]$slicing_values))
  for (rec in get_experiment_types()) {
    values <- unique(unlist(lapply(rec$fit_profiles, slicing)))
    # every slicing value is declared, and nothing else is: for the built-in records the declaration is
    # exactly the slicing values of the profiles of the record (time-course: GR and RV of the standard profile)
    expect_setequal(norm_ids(rec), values)
  }
  expect_identical(slicing("time-course-standard"), c("GR", "RV"))
  # the legacy profiles of fit_SE.timecourse() are in no record
  expect_identical(slicing("time-course"), character(0))
  expect_identical(slicing("time-course-metrics"), "NGR")
  expect_false(any(c("time-course", "time-course-metrics") %in%
                     unlist(lapply(get_experiment_types(), function(r) r$fit_profiles))))
  # the fit configuration has bounds and a threshold for every declared normalization; NGR, the one key
  # that no record declares, is the configuration of the legacy profile 'time-course-metrics'
  fit_config <- names(profiles$fit_config)
  fit_config <- fit_config[!startsWith(fit_config, "_")]
  legacy_fit_config <- "NGR"
  expect_setequal(setdiff(fit_config, legacy_fit_config), unique(unlist(lapply(get_experiment_types(), norm_ids))))
  expect_true(all(legacy_fit_config %in% fit_config))
  expect_true(all(legacy_fit_config %in% slicing("time-course-metrics")))
  expect_identical(profiles$fit_config[["_default"]], "RV")

  # the labels of RV and GR are those that gDRutils itself gives them when it prettifies a column
  labels <- function(name) {
    stats::setNames(vapply(get_experiment_type(name)$normalizations, function(n) n$label, character(1)),
                    norm_ids(get_experiment_type(name)))
  }
  pretty <- gDRutils:::.prettify_metric_columns(c("RelativeViability", "GRvalue"))
  expect_identical(unname(labels("single-agent")[c("RV", "GR")]), pretty)
  # and the short and long names of the two normalizations in gDRutils agree with the ids
  expect_identical(shorten_normalization_type_name("RelativeViability"), "RV")
  expect_identical(shorten_normalization_type_name("GRvalue"), "GR")
  expect_identical(extend_normalization_type_name("RV"), "RelativeViability")

  # what GR needs is described by identifier roles, which have a description and a column in the objects
  roles <- names(get_default_identifiers())
  gr <- get_experiment_type("single-agent")$normalizations[[2]]
  expect_true(all(gr$requires %in% roles))
  expect_identical(unname(unlist(get_default_identifiers()[gr$requires])), c("ReferenceDivisionTime", "Duration"))
  desc <- get_identifiers_dt(get_description = TRUE)
  expect_match(desc[["cellline_ref_div_time"]], "reference division time")
  expect_match(desc[["duration"]], "Duration of treatment")
  # time-course: RV and GR are values of a time window, so both need the duration (the time of the frames,
  # which places them in a window and over which the GR slope is taken), a role as well; and not the
  # reference division time that the two-point GR of the end-point types may use
  tc_norms <- get_experiment_type("time-course")$normalizations
  expect_identical(lapply(tc_norms, function(n) n$requires), list("duration", "duration"))
  expect_true(all(unlist(lapply(tc_norms, function(n) n$requires)) %in% roles))
  # RV of an end-point type needs nothing more
  expect_identical(get_experiment_type("single-agent")$normalizations[[1]]$requires, character(0))
  # the direction of every built-in normalization is a lower value for a stronger effect
  expect_true(all(vapply(unlist(lapply(get_experiment_types(), function(r) r$normalizations), recursive = FALSE),
                         function(n) n$direction == "lower_is_stronger", logical(1))))
})


test_that("the normalizations of the built-in records are the normalizations of the golden objects", {
  files <- list.files(system.file("testdata", package = "gDRtestData"), pattern = "^finalMAE_.*\\.qs2$",
                      full.names = TRUE)
  expect_gt(length(files), 0L)
  seen <- character(0)
  for (f in files) {
    mae <- qs2::qs_read(f)
    for (e in names(mae)) {
      for (a in intersect(c("Normalized", "Averaged", "Metrics"), SummarizedExperiment::assayNames(mae[[e]]))) {
        types <- unique(as.character(convert_se_assay_to_dt(mae[[e]], a)$normalization_type))
        expect_setequal(types, get_experiment_normalizations(e))
        seen <- union(seen, e)
      }
    }
  }
  expect_true(all(c("single-agent", "combination") %in% seen))
})


# The declaration of a metric as the test expects it: name, label, better. A metric has no unit field:
# the scale of the response is declared once, on the normalization, and the concentration-derived metrics
# (xc50, ec50, maxlog10Concentration) are in the concentration unit of the data.
expected_metrics <- function() {
  m <- function(name, label, better) {
    list(name = name, label = label, better = better, normalizations = character(0))
  }
  list(
    m("x_mean", "Mean response of the fitted curve over the observed concentrations", "lower"),
    m("x_AOC", "Area over the curve (1 minus x_mean)", "higher"),
    m("x_AOC_range", "Area over the curve over a fixed concentration range", "higher"),
    m("xc50", "Concentration at the response threshold (xc50)", "lower"),
    m("x_max", "Response at the highest concentrations", "lower"),
    m("ec50", "Concentration at the midpoint of the fitted curve (ec50)", "lower"),
    m("x_inf", "Response of the fitted curve at infinite concentration", "lower"),
    m("x_0", "Response of the fitted curve at zero concentration", "none"),
    m("h", "Hill coefficient of the fitted curve", "none"),
    m("r2", "Coefficient of determination of the fit", "none"),
    m("p_value", "p-value of the fit against a flat line", "none"),
    m("rss", "Residual sum of squares of the fit", "none"),
    m("maxlog10Concentration", "log10 of the highest concentration", "none"),
    m("N_conc", "Number of distinct concentrations", "none"),
    m("x_sd_avg", "Mean standard deviation of the replicate responses", "none"),
    m("fit_type", "Kind of fit that produced the row", "none"),
    m("fit_message", "Message of the solver when the fit failed", "none")
  )
}

test_that("the built-in records declare the metrics of the reference fit, entry by entry", {
  recs <- get_experiment_types()
  # the same declaration for the four types: one fit writes the Metrics of all of them
  for (nm in names(recs)) {
    expect_identical(recs[[nm]]$metrics, expected_metrics(), info = nm)
  }
  expected <- expected_metrics()
  # each entry on its own, so that a failure names the entry
  for (nm in names(recs)) {
    for (m in expected_metrics()) {
      declared <- Filter(function(x) identical(x$name, m$name), recs[[nm]]$metrics)
      expect_length(declared, 1L)
      expect_identical(declared[[1]], m, info = paste(nm, m$name))
    }
  }
  # every metric applies to all the normalizations of its record (an empty list of ids)
  expect_true(all(vapply(unlist(lapply(recs, function(r) r$metrics), recursive = FALSE),
                         function(m) identical(m$normalizations, character(0)), logical(1))))
  # a stronger effect: a lower value for the response and the concentration, a larger area over the curve
  better <- stats::setNames(vapply(recs[["single-agent"]]$metrics, function(m) m$better, character(1)),
                            metric_names(recs[["single-agent"]]))
  expect_identical(names(better)[better == "higher"], c("x_AOC", "x_AOC_range"))
  expect_identical(names(better)[better == "lower"], c("x_mean", "xc50", "x_max", "ec50", "x_inf"))
  expect_identical(names(better)[better == "none"],
                   c("x_0", "h", "r2", "p_value", "rss", "maxlog10Concentration", "N_conc", "x_sd_avg", "fit_type",
                     "fit_message"))
  expect_identical(length(expected), 17L)
})


test_that("the metrics of the built-in records are the columns that the reference fit and the objects have", {
  declared <- metric_names(get_experiment_type("single-agent"))

  # the columns that the reference fit returns, other than the normalization it was fitted for
  dt <- data.table::data.table(Concentration = c(0.001, 0.01, 0.1, 1, 10), x = c(0.95, 0.8, 0.5, 0.2, 0.1),
                               normalization_type = "RV")
  fitted <- fit_drug_response_metrics(dt)
  expect_identical(fitted$fit_type, "DRC3pHillFitModelFixS0")
  expect_setequal(declared, setdiff(names(fitted), "normalization_type"))
  # and the fallback fits return the same columns
  too_few <- fit_drug_response_metrics(dt[1:2])
  expect_identical(too_few$fit_type, "DRCTooFewPointsToFit")
  expect_setequal(declared, setdiff(names(too_few), "normalization_type"))

  # the header list of the package: the metrics without the _sd columns of averaged replicates, and the message
  header <- get_header("response_metrics")
  expect_identical(declared, c(header[!endsWith(header, "_sd")], "fit_message"))

  # the Metrics assay of the golden single-agent and combination objects has every declared column
  objects <- list(get_synthetic_data("small")[["single-agent"]],
                  get_synthetic_data("combo_matrix_small")[["combination"]])
  for (obj in objects) {
    expect_true(all(declared %in% names(convert_se_assay_to_dt(obj, "Metrics"))))
  }
})


####
# Pins of the units of the built-in records, against the code that computes the values
####
#
# The units are decided from the code (gDRcore normalize_SE() and calculate_GR_value() for RV and GR of the
# end-point types; for the time-course RV and GR per time window, a ratio of readouts and 2^(rate / control
# rate) - 1, both dimensionless numbers; the fit of gDRutils for the metrics), and the tests below check
# what gDRutils can check of it: the fit and the golden objects that the gDRcore pipeline wrote.

# the units of the normalizations of a record, by id
norm_units <- function(rec) {
  stats::setNames(vapply(rec$normalizations, function(n) n$unit, character(1)), norm_ids(rec))
}

test_that("the JSON file of the built-in records declares a unit for every normalization and none for a metric", {
  # the raw file, not the record: reading a record fills a missing unit with "" and would hide a missing field
  path <- system.file("extdata", "experiment_types.json", package = "gDRutils")
  types <- jsonlite::read_json(path)[["experiment_types"]]
  expect_identical(length(types), 4L)
  for (type in types) {
    for (n in type$normalizations) {
      expect_identical(names(n), c("id", "label", "description", "requires", "direction", "unit"), info = type$name)
      expect_true(is.character(n$unit) && length(n$unit) == 1L, info = paste(type$name, n$id))
    }
    for (m in type$metrics) {
      expect_identical(names(m), c("name", "label", "better", "normalizations"), info = type$name)
    }
  }
  # as the file says, so the records say
  for (type in types) {
    rec <- get_experiment_type(type$name)
    expect_identical(unname(norm_units(rec)), vapply(type$normalizations, function(n) n$unit, character(1)))
    expect_identical(metric_names(rec), vapply(type$metrics, function(m) m$name, character(1)))
  }
})


test_that("the built-in normalizations RV and GR are dimensionless, in every record", {
  both <- c(RV = "dimensionless", GR = "dimensionless")
  expect_identical(lapply(get_experiment_types(), norm_units),
                   list("single-agent" = both, combination = both, "co-dilution" = both, "time-course" = both))
  # time-course: RV is a ratio of readouts and GR is 2^(rate / control rate) - 1, both plain numbers whose
  # anchors the description states (1 no effect on growth, 0 cytostatic, -1 complete killing for GR)
  gr <- get_experiment_type("time-course")$normalizations[[2]]
  expect_match(gr$description, "1 means no effect on growth, 0 cytostatic, -1 complete killing", fixed = TRUE)
})


test_that("no metric of the built-in records has a unit field", {
  for (rec in get_experiment_types()) {
    for (m in rec$metrics) {
      expect_false("unit" %in% names(m), info = paste(rec$name, m$name))
    }
  }
})


# one dose-response curve, with the columns of the averaged data that the fit reads
unit_test_curve <- function(norm, scale = 1, x = c(0.95, 0.8, 0.5, 0.2, 0.1),
                            x_std = c(0.01, 0.02, 0.03, 0.04, 0.05)) {
  data.table::data.table(Concentration = c(0.001, 0.01, 0.1, 1, 10) * scale, x = x, x_std = x_std,
                         normalization_type = norm)
}

test_that("the concentration-derived metrics follow the concentration unit of the data, the others do not", {
  scale <- 1000
  for (type in c("single-agent", "combination", "co-dilution", "time-course")) {
    rec <- get_experiment_type(type)
    names_declared <- metric_names(rec)
    for (norm in norm_ids(rec)) {
      base <- as.list(fit_drug_response_metrics(unit_test_curve(norm)))
      scaled <- as.list(fit_drug_response_metrics(unit_test_curve(norm, scale)))
      info <- paste(type, norm)
      expect_identical(base$fit_type, "DRC3pHillFitModelFixS0", info = info)
      # the columns of the fit are the metrics of the record, the time-course ones included
      expect_setequal(names_declared, setdiff(names(base), "normalization_type"))
      for (m in names_declared) {
        if (!is.numeric(base[[m]])) next
        what <- paste(info, m)
        if (m == "x_AOC_range") {
          # the mean over a fixed range of concentrations (range_conc, in the concentration unit of the data),
          # so the value depends on the unit unless the range follows it
          expect_false(isTRUE(all.equal(base[[m]], scaled[[m]])), info = what)
          follows <- as.list(fit_drug_response_metrics(unit_test_curve(norm, scale),
                                                       range_conc = c(5e-3, 5) * scale))
          expect_equal(follows[[m]], base[[m]], tolerance = 1e-6, info = what)
        } else if (m %in% c("xc50", "ec50")) {
          expect_equal(scaled[[m]], base[[m]] * scale, tolerance = 1e-6, info = what)
        } else if (m == "maxlog10Concentration") {
          expect_equal(scaled[[m]], base[[m]] + log10(scale), tolerance = 1e-6, info = what)
        } else {
          expect_equal(scaled[[m]], base[[m]], tolerance = 1e-6, info = what)
        }
      }
    }
  }
})


test_that("the metrics of the response are in the scale of the normalized value, the others are not", {
  response_metrics <- c("x_mean", "x_AOC", "x_AOC_range", "x_max", "x_inf", "x_0", "x_sd_avg")
  # a flat response gives a constant fit, which reports the response itself
  # (the spread of the replicates is a response too, so it follows the level)
  level <- function(v) {
    as.list(fit_drug_response_metrics(unit_test_curve("RV", x = rep(v, 5), x_std = rep(v / 10, 5))))
  }
  high <- level(0.7)
  low <- level(0.4)
  expect_identical(high$fit_type, "DRCConstantFitResult")
  for (m in response_metrics) {
    expect_false(isTRUE(all.equal(high[[m]], low[[m]])), info = m)
  }
  # the response metrics are the response, or its complement to 1, the value of an unchanged control
  for (m in c("x_mean", "x_max", "x_inf", "x_0")) {
    expect_equal(high[[m]], 0.7, info = m)
  }
  for (m in c("x_AOC", "x_AOC_range")) {
    expect_equal(high[[m]], 1 - 0.7, info = m)
  }
  expect_equal(high$x_sd_avg, 0.07)
  # the Hill coefficient, the fit statistics, the text and the sum of squares do not follow the response
  for (m in c("h", "r2", "p_value", "N_conc", "fit_type", "rss")) {
    expect_identical(high[[m]], low[[m]], info = m)
  }
  # N_conc counts the concentrations
  expect_identical(high$N_conc, 5L)
  # a fit with a curve: the area over the curve is 1 minus the mean of the curve, and x_0 is the control value
  fit <- as.list(fit_drug_response_metrics(unit_test_curve("RV")))
  expect_equal(fit$x_AOC, 1 - fit$x_mean)
  expect_identical(fit$x_0, 1)
})


test_that("the rss of the fit is a sum of squares of the response", {
  # rss is the sum of the squared differences between the response and the curve
  curve <- unit_test_curve("RV")
  fit <- as.list(fit_drug_response_metrics(curve))
  fitted <- predict_efficacy_from_conc(curve$Concentration, fit$x_inf, fit$x_0, fit$ec50, fit$h)
  expect_equal(fit$rss, sum((curve$x - fitted)^2), tolerance = 1e-6)
})


test_that("RV and GR have 1 for an unchanged control, in the fit and in the golden objects", {
  # the upper asymptote of the fit of RV and of GR is 1 by default (gDRcore normalize_SE() writes RV as the
  # corrected readout over the untreated readout, and calculate_GR_value() gives GR = 1 for a treated readout that
  # equals the untreated one), so the scale is a plain ratio and not a percent
  expect_identical(formals(fit_drug_response_metrics)$x_0, 1)
  expect_identical(formals(fit_curves)$e_0, 1)
  expect_identical(formals(fit_curves)$GR_0, 1)
  for (norm in c("RV", "GR")) {
    expect_identical(as.list(fit_drug_response_metrics(unit_test_curve(norm)))$x_0, 1, info = norm)
  }
  # the golden single-agent object, written by the gDRcore pipeline: at the lowest concentration of each curve
  # the response is about 1, and the fitted x_0 never exceeds 1; a percent would be about 100
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  conc <- get_env_identifiers("concentration")
  by <- c("normalization_type", get_env_identifiers("drug_name"), get_env_identifiers("cellline_name"))
  averaged <- data.table::as.data.table(convert_se_assay_to_dt(se, "Averaged"))
  lowest <- averaged[get(conc) > 0, .SD[get(conc) == min(get(conc))], by = by]
  metrics <- data.table::as.data.table(convert_se_assay_to_dt(se, "Metrics"))
  for (norm in c("RV", "GR")) {
    expect_gt(sum(lowest$normalization_type == norm), 0L)
    expect_gt(stats::median(lowest[normalization_type == norm]$x), 0.95)
    expect_lt(stats::median(lowest[normalization_type == norm]$x), 1.05)
    expect_equal(max(metrics[normalization_type == norm]$x_0), 1)
    expect_lte(max(metrics[normalization_type == norm]$x_0), 1)
  }
})
