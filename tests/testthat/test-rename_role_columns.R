test_that("rename_role_columns renames the role columns, records the names and copies the table", {
  dt <- data.table::data.table(Gnumber = "G1", DrugName = "drug_1", CellLineName = "line_1",
                               Concentration = 1, x = 0.5)
  reset_env_identifiers()
  out <- rename_role_columns(dt, list(drug_name = "drug_label", concentration = "dose"))
  expect_identical(get_env_identifiers(), IDENTIFIERS_LIST)
  expect_identical(names(out), c("Gnumber", "drug_label", "CellLineName", "dose", "x"))
  expect_identical(names(dt), c("Gnumber", "DrugName", "CellLineName", "Concentration", "x"))
  ids <- attr(out, "gdr_identifiers")
  expect_identical(names(ids), names(IDENTIFIERS_LIST))
  expect_identical(ids$drug_name, "drug_label")
  expect_identical(ids$concentration, "dose")
  expect_identical(ids$drug, "Gnumber")
  expect_null(attributes(ids)$assumed)

  # a role whose column is absent is only recorded
  out <- rename_role_columns(dt, list(cellline = "line_id"))
  expect_identical(names(out), names(dt))
  expect_identical(attr(out, "gdr_identifiers")$cellline, "line_id")
})


test_that("rename_role_columns starts from the names stored on the table, then from the session", {
  dt <- data.table::data.table(DrugName = "drug_1", Concentration = 1)
  once <- rename_role_columns(dt, list(drug_name = "drug_label"))
  twice <- rename_role_columns(once, list(drug_name = "drug_text", concentration = "dose"))
  expect_identical(names(twice), c("drug_text", "dose"))
  expect_identical(attr(twice, "gdr_identifiers")$drug_name, "drug_text")

  # without a record, the session names the current columns (DrugLabel in the guarded session)
  other <- data.table::data.table(DrugLabel = "drug_1")
  out <- expect_session_unchanged(rename_role_columns(other, list(drug_name = "drug")))
  expect_identical(names(out), "drug")
  # the second and third drug are roles of their own
  combo <- data.table::data.table(Gnumber = "G1", Gnumber_2 = "G2")
  expect_identical(names(rename_role_columns(combo, list(drug = "drug_id"))), c("drug_id", "Gnumber_2"))
})


test_that("rename_role_columns stops, and leaves the session alone, on a role or name it cannot use", {
  dt <- data.table::data.table(Gnumber = "G1", DrugName = "drug_1")
  expect_session_unchanged(expect_error(rename_role_columns(dt, list(bogus = "x")), "bogus"))
  expect_error(rename_role_columns(dt, list(untreated_tag = "x")), "untreated_tag")
  expect_error(rename_role_columns(dt, list(drug_name = "Gnumber")), "already has a column named 'Gnumber'")
  expect_error(rename_role_columns(dt, list(drug = "a", drug_name = "a")), "same column: a")
  expect_error(rename_role_columns(dt, list(drug_name = c("a", "b"))), "roles\\$drug_name")
  expect_error(rename_role_columns(dt, list("x")), "names")
  # renaming a column to its own name is allowed
  expect_identical(names(rename_role_columns(dt, list(drug = "Gnumber"))), names(dt))
})


test_that("a table renamed by rename_role_columns is the table of the SE renamed the same way", {
  se <- get_synthetic_data("finalMAE_small")[["single-agent"]]
  roles <- list(drug_name = "drug_label", cellline_name = "line_label", concentration = "dose")
  for (assay in c("Averaged", "Normalized", "Metrics")) {
    from_table <- rename_role_columns(convert_se_assay_to_dt(se, assay), roles)
    from_object <- convert_se_assay_to_dt(.rename_se_roles(se, roles), assay)
    expect_identical(attr(from_table, "gdr_identifiers")[names(roles)], roles, info = assay)
    data.table::setattr(from_table, "gdr_identifiers", NULL)
    expect_equal(from_table, from_object, info = assay)
  }
})
