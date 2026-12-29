# The functions below keep the name of the concentration column in a local variable called conc (and
# conc_2); a column with that very name must be read as a column, not mistaken for the variable.

test_that("convert_se_assay_to_dt drops the rows without a concentration in a column named conc", {
  dt <- data.table::CJ(drug = c("a", "b"), line = c("x", "y"), conc = c(0.1, 1, NA), sorted = FALSE)
  dt[, x := seq_len(.N) / 10]
  se <- convert_dt_to_se(dt, "drug", "line", "Averaged")

  out <- with_identifiers(list(concentration = "conc"),
                          convert_se_assay_to_dt(se, "Averaged", include_metadata = FALSE))
  expect_equal(NROW(out), 8L)
  expect_false(anyNA(out$conc))
})

test_that("cap_assay_infinities reads a concentration column named conc", {
  se <- get_synthetic_data("finalMAE_medium")[[get_supported_experiments("sa")]]
  averaged <- convert_se_assay_to_dt(se, "Averaged")
  metrics <- convert_se_assay_to_dt(se, "Metrics")
  metrics$xc50[1:30] <- -Inf
  metrics$xc50[100:103] <- Inf
  expected <- cap_assay_infinities(averaged, metrics, experiment_name = get_supported_experiments("sa"))

  data.table::setnames(averaged, get_env_identifiers("concentration"), "conc")
  out <- with_identifiers(list(concentration = "conc"),
                          cap_assay_infinities(averaged, metrics, experiment_name = get_supported_experiments("sa")))
  expect_identical(out$xc50, expected$xc50)
})

test_that("get_combo_layout reads concentration columns named conc and conc_2", {
  se <- get_synthetic_data("finalMAE_combo_matrix_small")[[get_supported_experiments("combo")]]
  averaged <- convert_se_assay_to_dt(se, "Averaged")
  expected <- get_combo_layout(averaged)

  conc_cols <- unlist(get_env_identifiers(c("concentration", "concentration2"), simplify = FALSE))
  data.table::setnames(averaged, conc_cols, c("conc", "conc_2"))
  out <- with_identifiers(list(concentration = "conc", concentration2 = "conc_2"), get_combo_layout(averaged))
  expect_identical(out, expected)
})

test_that("cap_assay_infinities reads combination concentration columns named conc and conc_2", {
  # the matrix data have infinite xc50 values on both dilution drugs and in co-dilution
  se <- get_synthetic_data("finalMAE_combo_matrix")[[get_supported_experiments("combo")]]
  averaged <- convert_se_assay_to_dt(se, "Averaged")
  metrics <- convert_se_assay_to_dt(se, "Metrics")
  expect_true(all(c("drug_1", "codilution") %in% metrics[is.infinite(xc50), dilution_drug]))
  expected <- cap_assay_infinities(averaged, metrics, experiment_name = get_supported_experiments("combo"))

  conc_cols <- unlist(get_env_identifiers(c("concentration", "concentration2"), simplify = FALSE))
  data.table::setnames(averaged, conc_cols, c("conc", "conc_2"))
  out <- with_identifiers(list(concentration = "conc", concentration2 = "conc_2"),
                          cap_assay_infinities(averaged, metrics, experiment_name = get_supported_experiments("combo")))
  expect_identical(out$xc50, expected$xc50)
})
