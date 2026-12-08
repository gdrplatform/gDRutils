library(testthat)
context("combo-related functions")

test_that("convert_combo_data_to_dt", {
  test_mae <- get_synthetic_data("finalMAE_combo_matrix_small")
  res_l <- convert_combo_data_to_dt(test_mae[[1]])

  # expected assays converted
  exp_as <- as.character(get_combo_assay_names())
  expect_identical(sort(names(res_l)), sort(exp_as))

  # check content of data.table
  expect_true(NROW(res_l[[1]]) > 1 && NCOL(res_l[[1]]) > 1)
  exp_idfs <- get_prettified_identifiers(c("drug_name", "drug_name2", "cellline"), simplify = FALSE)
  expect_true(all(exp_idfs %in% colnames(res_l[[1]])))

  # errors
  expect_error(
    convert_combo_data_to_dt(data.table::data.table(a = 1)),
    paste("Assertion on 'se' failed: Must inherit from class 'SummarizedExperiment',",
          "but has classes 'data.table','data.frame'."),
    fixed = TRUE
  )
  err_msg <-
    "Assertion on 'dummy' failed. Must be element(s) of {'excess, scores, "
  err_msg2 <-
    "isobolograms'} set."
  expect_error(
    convert_combo_data_to_dt(test_mae[[1]], c_assays = c("dummy", "excess")),
    sprintf("%s%s", err_msg, err_msg2),
    fixed = TRUE
  )
  expect_error(
    convert_combo_data_to_dt(test_mae[[1]], normalization_type = 1),
    "Assertion on 'normalization_type' failed: Must be of type 'character', not 'double'.",
    fixed = TRUE
  )
  expect_error(
    convert_combo_data_to_dt(test_mae[[1]], prettify = "true"),
    "Assertion on 'prettify' failed: Must be of type 'logical flag', not 'character'.",
    fixed = TRUE
  )
})

test_that("shorten_normalization_type_name", {
  ### expected values
  expect_identical(shorten_normalization_type_name("GRvalue"), "GR")

  ### errors
  err_msg <- "Assertion on 'x' failed: Must be element of set"
  expect_error(shorten_normalization_type_name("invalid"), err_msg)
})

test_that("define_matrix_grid_positions", {
  conc <- c(0, 10^(seq(-3, 1, 0.5)))
  conc_2 <- rep(conc[2:3], length.out = NROW(conc))

  output <- data.table::data.table(
    conc = round_concentration(conc),
    log10conc = log10(round_concentration(conc)),
    pos = log10(round_concentration(conc)),
    marks = sprintf("%.2g", conc)
  )
  output$pos[1] <-
    2 * log10(round_concentration(conc))[2] - log10(round_concentration(conc))[3] - log10(1.5)

  res <- define_matrix_grid_positions(conc, conc_2)
  expect_is(res, "list")
  expect_length(res, 2)
  expect_equal(names(res), c("axis_1", "axis_2"))
  expect_equal(dim(res[[1]]), c(NROW(conc), 4))
  expect_equal(dim(res[[2]]), c(NROW(unique(conc_2)), 4))
  expect_equal(res[[1]]$conc_1, round_concentration(conc))
  expect_equal(res[[1]]$log10conc_1, output$log10conc)
  expect_equal(res[[1]]$pos_y, output$pos)
  expect_equal(res[[1]]$marks_y, output$marks)

  res_2 <- define_matrix_grid_positions(conc, NA)
  expect_is(res_2, "list")
  expect_length(res_2, 2)
  expect_equal(names(res_2), c("axis_1", "axis_2"))
  expect_equal(res_2$axis_1, res$axis_1)
  expect_equal(dim(res_2$axis_2), c(0, 4))

  res_3 <- define_matrix_grid_positions(conc, c(1.2))
  expect_is(res_3, "list")
  expect_length(res_3, 2)
  expect_equal(res_3[["axis_2"]]$pos_x, log10(1.2))

  res_4 <- define_matrix_grid_positions(conc, c(0, 1.2))
  expect_is(res_4, "list")
  expect_length(res_4, 2)
  expect_equal(res_4[["axis_2"]][conc_2 == 0, ]$pos_x, log10(1.2) - 0.5)

  expect_error(define_matrix_grid_positions(conc, LETTERS[1:5]))
  expect_error(define_matrix_grid_positions(NULL, conc))
})

test_that("round_concentration", {
  x <- c(0.00175, 0.00324, 0.0091)
  expect_equal(round_concentration(x), c(0.00175, 0.00324, 0.00910))
  expect_equal(round_concentration(x, ndigit = 1), c(0.002, 0.003, 0.010))

  expect_error(round_concentration(LETTERS[1:5]))
  expect_error(round_concentration(NULL))
  expect_error(round_concentration(x, ndigit = 1.5))
  expect_error(round_concentration(x, ndigit = "str"))
})

test_that("get_combo_layout labels the layouts of the synthetic combination data", {
  layout_of <- function(name, experiment = get_supported_experiments("combo")) {
    se <- get_synthetic_data(name)[[experiment]]
    get_combo_layout(convert_se_assay_to_dt(se, "Averaged"))
  }

  mx <- layout_of("finalMAE_combo_matrix_small")
  expect_true(all(mx$combo_layout == "matrix"))
  expect_true(all(is.na(mx$fixed_drug)))
  expect_true(all(mx$n_conc_1 == 8 & mx$n_conc_2 == 8))
  expect_equal(unique(mx$grid_fill), 1)

  ct <- layout_of("finalMAE_combo_2dose_nonoise")
  expect_true(all(ct$combo_layout == "cotreatment"))
  expect_true(all(ct$fixed_drug == "drug_2"))
  expect_true(all(ct$n_conc_2 == 2))

  cd <- layout_of("finalMAE_combo_codilution_small", get_supported_experiments("cd"))
  expect_true(all(cd$combo_layout == "codilution"))
  expect_true(all(cd$n_ratios == 1))

  # one experiment with both matrix and co-treatment pairs
  tr <- layout_of("finalMAE_combo_triple")
  expect_setequal(unique(tr[DrugName_2 == "drug_010"]$combo_layout), "cotreatment")
  expect_setequal(unique(tr[DrugName_2 != "drug_010"]$combo_layout), "matrix")
})

test_that("get_combo_layout handles the edge cases", {
  conc <- 10 ^ seq(-3, 0.5, 0.5)
  grid <- function(c1, c2, drug_2 = "drug_b") {
    dt <- data.table::CJ(Concentration = c(0, c1), Concentration_2 = c(0, c2))
    cbind(data.table::data.table(DrugName = "drug_a", DrugName_2 = drug_2, CellLineName = "cl_1"), dt)
  }

  # drug 1 at fixed concentrations, drug 2 diluted
  res <- get_combo_layout(grid(c(0.1, 1), conc))
  expect_identical(res$combo_layout, "cotreatment")
  expect_identical(res$fixed_drug, "drug_1")

  # 3 concentrations are a co-treatment, 4 a matrix
  expect_identical(get_combo_layout(grid(conc, conc[1:3]))$combo_layout, "cotreatment")
  expect_identical(get_combo_layout(grid(conc, conc[1:4]))$combo_layout, "matrix")
  expect_identical(get_combo_layout(grid(conc, conc[1:4]), max_fixed = 4L)$combo_layout, "cotreatment")

  # two dose ratios are a co-dilution
  diag_dt <- rbind(
    data.table::data.table(Concentration = conc, Concentration_2 = conc),
    data.table::data.table(Concentration = conc, Concentration_2 = conc / 10))
  diag_dt <- cbind(data.table::data.table(DrugName = "drug_a", DrugName_2 = "drug_b", CellLineName = "cl_1"),
                   diag_dt)
  res <- get_combo_layout(diag_dt)
  expect_identical(res$combo_layout, "codilution")
  expect_identical(res$n_ratios, 2L)

  # share of the grid with a well
  half <- grid(conc, conc)[!(Concentration > 0 & Concentration_2 > 0 & Concentration < Concentration_2)]
  expect_lt(get_combo_layout(half)$grid_fill, 1)

  # one row per drug pair and cell line, none for a pair without wells with both drugs
  two <- rbind(grid(conc, conc), grid(conc, conc[1:2], drug_2 = "drug_c"), grid(0, conc, drug_2 = "drug_d"))
  res <- get_combo_layout(two)
  expect_identical(NROW(res), 2L)
  expect_identical(res[DrugName_2 == "drug_c"]$combo_layout, "cotreatment")

  # two drugs with the same name are not pooled when their identifiers differ
  same_name <- rbind(cbind(grid(conc, conc), Gnumber = "G00001"), cbind(grid(conc, conc[1:2]), Gnumber = "G00002"))
  res <- get_combo_layout(same_name)
  expect_identical(NROW(res), 2L)
  expect_identical(res[Gnumber == "G00002"]$combo_layout, "cotreatment")

  # near-equal dose ratios of one design count as one, as in the co-dilution fits
  near_one <- diag_dt[Concentration_2 == Concentration]
  near_one[, Concentration_2 := Concentration * c(0.98, 1.02)]
  res <- get_combo_layout(near_one)
  expect_identical(res$n_ratios, 1L)
  expect_identical(res$combo_layout, "codilution")

  # a small grid of both drugs is a co-treatment with drug 2 as the fixed drug
  res <- get_combo_layout(grid(conc[1:3], conc[1:3]))
  expect_identical(res$combo_layout, "cotreatment")
  expect_identical(res$fixed_drug, "drug_2")

  expect_error(get_combo_layout(data.table::data.table(a = 1)), "must include the elements")
  expect_error(get_combo_layout(grid(conc, conc), max_fixed = 0L), "Element 1 is not >= 1")
})
