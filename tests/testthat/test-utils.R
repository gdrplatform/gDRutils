### input MAEs ###
empty_se <-
  SummarizedExperiment::SummarizedExperiment(assays = list(data.frame()))
empty_mae <-
  MultiAssayExperiment::MultiAssayExperiment(experiments = MultiAssayExperiment::ExperimentList(test = empty_se))
maeReal <-
  get_synthetic_data("finalMAE_combo_2dose_nonoise2")

partially_empty_mae <-
  MultiAssayExperiment::MultiAssayExperiment(experiments = (MultiAssayExperiment::ExperimentList(
    experiments = c(
      MultiAssayExperiment::experiments(empty_mae),
      MultiAssayExperiment::experiments(maeReal)
    )
  )))

test_that(".clean_key_inputs works as expected", {
  keys <- LETTERS[1:5]
  cols <- LETTERS[1:3]
  expect_warning(out <- .clean_key_inputs(keys, cols))
  expect_equal(out, cols)
})


test_that("assert_equal_input_len works as expected", {
  ec50 <- 0.5
  x_0 <- 1
  x_inf <- 0.1
  h <- 2
  efficacy <- 0.6
  expect_equal(assert_equal_input_len(outlier = efficacy, ec50, x_0, x_inf, h), NULL)

  # Bad lengths.
  ec50 <- c(0.5, 0.5)
  expect_error(assert_equal_input_len(outlier = efficacy, ec50, x_0, x_inf, h))

  # Length 1 fit parameters.
  ec50 <- 0.5
  efficacy <- c(0.6, 0.7, 0.8)
  expect_equal(assert_equal_input_len(outlier = efficacy, ec50, x_0, x_inf, h), NULL)

  # Length 1 outlier.
  ec50 <- c(0.5, 0.6)
  x_0 <- c(1, 0.9)
  x_inf <- c(0.1, 0.15)
  h <- c(2, 2)
  efficacy <- 0.6
  expect_equal(assert_equal_input_len(outlier = efficacy, ec50, x_0, x_inf, h), NULL)
})

test_that("assert_choices", {
  ### expected values
  expect_null(assert_choices(letters[1], letters))
  expect_null(assert_choices(letters[1:2], letters))
  expect_null(assert_choices(1:5, 1:10))
  expect_null(assert_choices(1, 1:10))

  ### errors
  err_msg <- sprintf("Assertion on '%s' failed.", letters[8])
  expect_error(assert_choices(letters[5:8], letters[1:7]), err_msg)
  err_msg <-
    sprintf("Assertion on '%s, %s' failed.", letters[7], letters[8])
  expect_error(assert_choices(letters[5:8], letters[1:6]), err_msg)
})

test_that("MAEpply works as expected", {
  list1 <- MAEpply(maeReal, SummarizedExperiment::assayNames)
  expect_length(list1, 2)
  expect_true(inherits(list1, "list"))
  v1 <- unique(MAEpply(maeReal, SummarizedExperiment::assayNames, unify = TRUE))
  expect_length(v1, 9)
  expect_true(inherits(v1, "character"))

  v2 <- unique(MAEpply(maeReal, SummarizedExperiment::rowData, unify = TRUE))
  expect_equal(dim(v2), c(7, 7))
  checkmate::expect_data_table(v2)
})

test_that("is_mae_empty works as expected", {
  expect_false(is_mae_empty(maeReal))
  expect_true(is_mae_empty(empty_mae))
})

test_that("is_any_exp_empty works as expected", {
  expect_false(is_any_exp_empty(maeReal))
  expect_true(is_any_exp_empty(empty_mae))
  expect_true(is_any_exp_empty(partially_empty_mae))
})

test_that("is_exp_empty works as expected", {
  expect_false(is_exp_empty(maeReal[[1]]))
  expect_true(is_exp_empty(empty_mae[[1]]))
})

test_that("get_non_empty_assays works as expected", {
  expect_identical(get_non_empty_assays(maeReal), get_non_empty_assays(partially_empty_mae))
  expect_identical(get_non_empty_assays(empty_mae), character(0))
})

test_that("mrowData works as expected", {
  mr <- mrowData(maeReal)
  expect_equal(dim(mr), c(7, 7))
  checkmate::expect_data_table(mr)

  mr <- mrowData(empty_mae)
  expect_identical(mr, data.table::data.table())
})

test_that("mcolData works as expected", {
  mc <- mcolData(maeReal)
  expect_equal(dim(mc), c(6, 4))
  checkmate::expect_data_table(mc)

  mc <- mcolData(empty_mae)
  expect_identical(mc, data.table::data.table())
})

test_that("apply_bumpy_function works as expected", {
  n <- 1000
  df <- data.table::data.table(row = sample(LETTERS, n, replace = TRUE),
                               column = sample(LETTERS, n, replace = TRUE),
                               a = runif(n),
                               b = runif(n))
  bumpy <- BumpyMatrix::splitAsBumpyMatrix(df[, c("a", "b")], row = df$row, column = df$column)
  se <- SummarizedExperiment::SummarizedExperiment(assays =
                                                     list(bumpy = bumpy))

  # Assertions.
  expect_error(apply_bumpy_function(se, req_assay_name = "nonexistent", out_assay_name = "misc"),
               regex = "'nonexistent' is not on of the available assays: 'bumpy'")

  # Output is bumpy matrix.
  FUN <- function(x) {
    data.table::data.table(y = x$a + x$b, z = x$a - x$b)
  }
  bumpy_out <- apply_bumpy_function(se, FUN = FUN, req_assay_name = "bumpy", out_assay_name = "bumpy_mtx")
  expect_true(is(bumpy_out, "SummarizedExperiment"))
  expect_true("bumpy_mtx" %in% SummarizedExperiment::assayNames(bumpy_out))

  bumpy_in_df <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(se, "bumpy"))
  bumpy_in_df$y <- bumpy_in_df$a + bumpy_in_df$b
  bumpy_in_df$z <- bumpy_in_df$a - bumpy_in_df$b

  bumpy_out_df <- BumpyMatrix::unsplitAsDataFrame(SummarizedExperiment::assay(bumpy_out, "bumpy_mtx"))
  keep_cols <- c("row", "column", "y", "z")
  expect_equal(sort(bumpy_in_df[, keep_cols]), sort(bumpy_out_df[, keep_cols]))

  # a row with no results comes out as empty cells over the full SE dimensions
  empty_row <- rownames(se)[1]
  FUN_skip <- function(x) {
    if (all(x$a %in% df[row == empty_row, a])) data.table::data.table() else FUN(x)
  }
  partial <- apply_bumpy_function(se, FUN = FUN_skip, req_assay_name = "bumpy", out_assay_name = "partial")
  mx <- SummarizedExperiment::assay(partial, "partial")
  expect_identical(dimnames(mx), dimnames(se))
  out_df <- BumpyMatrix::unsplitAsDataFrame(mx)
  expect_false(empty_row %in% out_df$row)
  expect_equal(NROW(out_df), sum(df$row != empty_row))
})

test_that("loop works as expected", {
  # test regular processing mode
  n <- 10
  listRunif <- lapply(seq_len(n), runif)
  sumOfList <- loop(listRunif, sum, parallelize = FALSE, use_batch = FALSE)
  expect_true(is.list(sumOfList))
  expect_length(unlist(sumOfList), n)

  # test parallel processing mode
  sumOfListParallel <- loop(listRunif, sum, parallelize = TRUE, use_batch = FALSE)
  expect_true(is.list(sumOfListParallel))
  expect_length(unlist(sumOfListParallel), n)

  # test batch processing mode
  n_batch <- 200
  listRunifBatch <- lapply(seq_len(n_batch), runif)
  sumOfListBatch <- loop(listRunifBatch, sum, parallelize = FALSE, use_batch = TRUE, batch_size = 50)
  expect_true(is.list(sumOfListBatch))
  expect_length(unlist(sumOfListBatch), n_batch)

  # test handling of empty input
  sumOfEmptyList <- loop(list(), sum, parallelize = FALSE, use_batch = FALSE)
  expect_true(is.list(sumOfEmptyList))
  expect_length(sumOfEmptyList, 0)

  # test preservation of names in batch mode
  namedListRunif <- setNames(lapply(seq_len(n_batch), runif), paste0("element_", seq_len(n_batch)))
  sumOfNamedListBatch <- loop(namedListRunif, sum, parallelize = FALSE, use_batch = TRUE, batch_size = 20)
  expect_true(is.list(sumOfNamedListBatch))
  expect_length(unlist(sumOfNamedListBatch), n_batch)
  expect_equal(names(sumOfNamedListBatch), names(namedListRunif))
})

test_that("loop keeps the last batch when it is shorter than batch_size", {
  temp_dir <- withr::local_tempdir()
  squares <- loop(as.list(1:10), function(x) x^2, parallelize = FALSE, use_batch = TRUE,
                  batch_size = 3, temp_dir = temp_dir)
  expect_equal(unlist(squares), (1:10)^2)

  # a single batch larger than the input
  expect_equal(unlist(loop(as.list(1:4), function(x) x^2, parallelize = FALSE, use_batch = TRUE,
                           batch_size = 10, temp_dir = temp_dir)), (1:4)^2)
})

test_that(".get_parallel_workers caps the number of workers", {
  mockery::stub(.get_parallel_workers, "parallel::detectCores", 256L)

  withr::with_envvar(c(GDR_WORKERS = NA), {
    # a large node must not ask for more connections than R owns
    expect_equal(.get_parallel_workers(1000000L), MAX_PARALLEL_WORKERS)
    # and never more workers than there are elements to process
    expect_equal(.get_parallel_workers(10L), 10L)
    expect_equal(.get_parallel_workers(0L), 1L)
  })

  withr::with_envvar(c(GDR_WORKERS = "1000"), {
    expect_equal(.get_parallel_workers(1000000L), MAX_PARALLEL_WORKERS)
  })
  withr::with_envvar(c(GDR_WORKERS = "2"), {
    expect_equal(.get_parallel_workers(1000000L), 2L)
  })
})

test_that("process_batch works as expected", {
  temp_dir <- tempdir()

  n <- 50
  namedBatch <- setNames(lapply(seq_len(n), runif), paste0("element_", seq_len(n)))
  process_batch(namedBatch, start_index = 1, fun_name = "test_fun", unique_id = "test_id",
                total_iterations = n, temp_dir = temp_dir, FUN = sum)

  file_path <- file.path(temp_dir, "test_fun_test_id_1_of_50_batch.qs2")
  expect_true(file.exists(file_path))

  saved_results <- qs2::qs_read(file_path)
  expect_true(is.list(saved_results))
  expect_length(saved_results, n)
  expect_equal(names(saved_results), names(namedBatch))

  expect_true(file.remove(file_path))

  process_batch(list(), start_index = 1, fun_name = "test_fun", unique_id = "test_id",
                total_iterations = 1, temp_dir = temp_dir, FUN = sum)

  empty_file_path <- file.path(temp_dir, "test_fun_test_id_1_of_0_batch.qs2")
  expect_false(file.exists(empty_file_path))
})

test_that("get_synthetic_data works as expected", {
  expect_is(get_synthetic_data("finalMAE_small.qs2"),
            "MultiAssayExperiment")
  expect_is(get_synthetic_data("finalMAE_small"),
            "MultiAssayExperiment")
  expect_is(get_synthetic_data("finalMAE_small.RDS"),
            "MultiAssayExperiment")
  expect_error(get_synthetic_data("finalMAE_small.wrong"), "Failed to open")
})


test_that("geometric_mean works as expected", {
  expect_error(
    geometric_mean(x = "NULL"),
    "Assertion on 'x' failed: Must be of type 'numeric', not 'character'."
  )
  expect_error(
    geometric_mean(x = 1, fixed = "NULL"),
    "Assertion on 'fixed' failed: Must be of type 'logical flag', not 'character'."
  )
  expect_error(
    geometric_mean(x = 1, maxlog10Concentration = "NULL"),
    "Assertion on 'maxlog10Concentration' failed: Must be of type 'numeric', not 'character'."
  )

  expect_equal(geometric_mean(c(2, 8)), 4)
  expect_equal(geometric_mean(c(0.02, 8)), 0.4)

  expect_equal(round(geometric_mean(c(0.000000000002, 8)), digits = 5), 0.00894)
  expect_equal(round(geometric_mean(c(0.000000000002, 8), fixed = TRUE), digits = 5), 0.00894)
  expect_equal(geometric_mean(c(0.000000000002, 8), fixed = FALSE), 0.000004)

  expect_equal(geometric_mean(c(2, 800)), 10)
  expect_equal(geometric_mean(c(2, 800), fixed = TRUE), 10)
  expect_equal(geometric_mean(c(2, 800), fixed = FALSE), 40)

  expect_equal(round(
    geometric_mean(c(2, 8), fixed = TRUE, maxlog10Concentration = 1),
    digits = 5
  ), 4)
  expect_equal(round(
    geometric_mean(c(2, 8), fixed = TRUE, maxlog10Concentration = 0.1),
    digits = 5
  ), 3.54813)


  # multiple fit types and special averaging correctly
  test_data <- data.table::data.table(
    Gnumber = "G00001",
    DrugName = "TestDrug",
    normalization_type = "GR",
    source_id = c("R1", "R2", "R3", "R4"),
    fit_type = c("model1", "model2", "model1", "model4"),
    r2 = c(0.98, 0.96, 0.95, 0.88),
    p_value = c(0.01, 0.02, 0.05, 0.06),
    maxlog10Concentration = c(1, 1, 2, 2),
    N_conc = c(8, 8, 9, 9),
    ec50 = c(100, 120, 200, 220)
  )

  avg_data <- average_biological_replicates_dt(
    dt = test_data,
    var = "source_id",
    fit_type_average_fields = "fit_type"
  )

  expect_equal(NROW(avg_data), 1)
  expect_equal(avg_data$fit_type, "model1")
  expected_p_val <- 0.004300451
  expect_equal(avg_data$p_value, expected_p_val, tolerance = 1e-7)
})


test_that("average_biological_replicates_dt keeps fit_id and fit_message of the best fit", {
  long <- data.table::data.table(
    Gnumber = "G00001",
    DrugName = "TestDrug",
    normalization_type = rep(c("GR", "RV"), each = 2),
    source_id = c("R1", "R2"),
    fit_type = "DRC3pHillFitModelFixS0",
    fit_id = c("a1b2", "c3d4"),
    fit_message = c("", "step size too small"),
    r2 = c(0.95, 0.8, 0.7, 0.9),
    ec50 = c(1, 4, 2, 8)
  )

  # the best row is kept, not the last one
  avg <- average_biological_replicates_dt(long, var = "source_id")
  expect_equal(NROW(avg), 2L)
  expect_identical(avg$fit_id, c("a1b2", "c3d4"))
  expect_identical(avg$fit_message, c("", "step size too small"))
  expect_equal(avg$r2, c(0.95, 0.9))
  expect_equal(avg$ec50, c(1, 8))

  # prettified long names
  pretty_long <- data.table::copy(long)
  data.table::setnames(pretty_long, prettify_flat_metrics(names(pretty_long), human_readable = TRUE))
  src <- prettify_flat_metrics("source_id", human_readable = TRUE)
  avg_pretty <- average_biological_replicates_dt(pretty_long, var = src, prettified = TRUE)
  expect_identical(avg_pretty[["Fit Id"]], c("a1b2", "c3d4"))
  expect_identical(avg_pretty[["Fit Message"]], c("", "step size too small"))

  # wide and prettified, as the app averages them
  flat <- flatten(long, groups = "normalization_type", wide_cols = c("fit_type", "r2", "ec50"))
  expect_true(all(c("GR_fit_id", "RV_fit_id", "GR_fit_message", "RV_fit_message") %in% names(flat)))
  expect_identical(get_additional_variables(flat), "source_id")
  data.table::setnames(flat, prettify_flat_metrics(names(flat), human_readable = TRUE))
  expect_identical(get_additional_variables(flat, prettified = TRUE), src)

  # R1 has the best GR r2 and R2 the best RV r2: each r2 column keeps its own row, as with fit_type
  avg_flat <- average_biological_replicates_dt(flat, var = src, prettified = TRUE)
  expect_equal(NROW(avg_flat), 2L)
  expect_identical(avg_flat[["GR Fit Id"]], c("a1b2", "c3d4"))
  expect_identical(avg_flat[["RV Fit Message"]], c("", "step size too small"))

  # one row when the same replicate has the best r2 for GR and RV
  flat[["GR R2"]] <- c(0.8, 0.95)
  avg_flat <- average_biological_replicates_dt(flat, var = src, prettified = TRUE)
  expect_equal(NROW(avg_flat), 1L)
  expect_identical(avg_flat[["GR Fit Id"]], "c3d4")
  expect_identical(avg_flat[["RV Fit Message"]], "step size too small")
})


test_that("average_biological_replicates_dt averages replicates that share a fit_id before picking the best", {
  dt <- data.table::data.table(
    Gnumber = "G00001",
    DrugName = "TestDrug",
    normalization_type = "GR",
    source_id = c("R1", "R2", "R3"),
    fit_type = "DRC3pHillFitModelFixS0",
    fit_id = c("a1b2", "a1b2", "c3d4"),
    fit_message = c("", "", "step size too small"),
    r2 = c(0.95, 0.75, 0.9),
    ec50 = c(1, 4, 8)
  )

  # the a1b2 pair averages to r2 0.85 and loses to the single c3d4 replicate
  avg <- average_biological_replicates_dt(dt, var = "source_id", add_sd = TRUE)
  expect_equal(NROW(avg), 1L)
  expect_identical(avg$fit_id, "c3d4")
  expect_equal(avg$r2, 0.9)
  expect_equal(avg$ec50, 8)
  expect_equal(avg$count, 1L)
  expect_equal(avg$ec50_sd, 0)

  # the pair wins with r2 0.9 and keeps its averaged values
  dt$r2 <- c(0.95, 0.85, 0.8)
  avg <- average_biological_replicates_dt(dt, var = "source_id", add_sd = TRUE)
  expect_identical(avg$fit_id, "a1b2")
  expect_equal(avg$r2, 0.9)
  expect_equal(avg$ec50, 2)
  expect_equal(avg$count, 2L)
})


test_that("average_biological_replicates_dt works as expected", {
  ligand_data <- get_synthetic_data("finalMAE_wLigand")
  metrics_data <- convert_se_assay_to_dt(ligand_data[[1]], "Metrics")
  data.table::setnames(metrics_data,
                       prettify_flat_metrics(names(metrics_data),
                                             human_readable = TRUE))
  avg_metrics_data <- average_biological_replicates_dt(dt = metrics_data,
                                                       var = "Ligand",
                                                       prettified = TRUE)
  expect_equal(dim(metrics_data), c(60, 31))
  expect_equal(dim(avg_metrics_data), c(40, 30))
  expect_true(!"Ligand" %in% names(avg_metrics_data))

  avg_metrics_data2 <- average_biological_replicates_dt(dt = metrics_data,
                                                        var = "Ligand",
                                                        prettified = TRUE,
                                                        add_sd = TRUE)

  expect_equal(dim(avg_metrics_data2), c(40, 43))
  expect_equal(sum(grepl("_sd", names(avg_metrics_data2))), 12)
  expect_true("count" %in% names(avg_metrics_data2))

  # protection against regression
  # fit_type correctly recognized in wide and long format
  sdata <- get_synthetic_data("finalMAE_small")
  smetrics_data <- convert_se_assay_to_dt(sdata[[1]], "Metrics")
  tdata <- smetrics_data[1:8, ]
  tdata$Gnumber <- tdata$Gnumber[1]
  tdata$DrugName <- tdata$DrugName[1]
  tdata$source_id <- paste0("DS", rep(1:4, each = 2))
  tdata$fit_type <- letters[1:8]
  tdata$rId <- tdata$rId[[1]]

  av1b <- average_biological_replicates_dt(tdata, var = "source_id")
  av1f <- flatten(
    av1b,
    groups = c("normalization_type", "fit_source"),
    wide_cols = get_header("response_metrics")
  )

  av2f <- flatten(
    tdata,
    groups = c("normalization_type", "fit_source"),
    wide_cols = get_header("response_metrics")
  )
  av2b <- average_biological_replicates_dt(av2f, var = "source_id")
  expect_true(all(unlist(av1f) %in% unlist(av2b)))
  expect_true(NROW(av1f) == 1)
  av1i <- average_biological_replicates_dt(tdata, var = "source_id", fit_type_average_fields = "bad_value")
  expect_true(NROW(av1i) == 8)

  # two additional variables for averaging
  ligand_data <- get_synthetic_data("finalMAE_wLigand")
  lmetrics_data <- convert_se_assay_to_dt(ligand_data[[1]], "Metrics")
  lmetrics_data$source_id <- "ds_small_ligand"

  sdata <- get_synthetic_data("finalMAE_small")
  smetrics_data <- convert_se_assay_to_dt(sdata[[1]], "Metrics")
  smetrics_data$source_id <- "ds_small"

  lsmetrics_data <- data.table::rbindlist(list(lmetrics_data, smetrics_data), fill = TRUE)
  avg_vars <- get_additional_variables(lsmetrics_data)
  lsmetrics_avg <- average_biological_replicates_dt(lsmetrics_data, var = avg_vars, add_sd = TRUE)

  expect_identical(NROW(smetrics_data), NROW(lsmetrics_avg))
  expect_true(all(avg_vars %in% colnames(lsmetrics_data)))
  expect_true(all(!avg_vars %in% colnames(lsmetrics_avg)))

  # averaging combination data - single variable
  cml_data <- get_synthetic_data("finalMAE_combo_matrix")[[1]]
  cms_data <- get_synthetic_data("finalMAE_combo_matrix_small")[[1]]

  ## scores
  cml_scores_data <- convert_se_assay_to_dt(cml_data, "scores")
  cml_scores_data$source_id <- "cm"
  cms_scores_data <- convert_se_assay_to_dt(cms_data, "scores")
  cms_scores_data$source_id <- "cms"
  ls_scores_data <- data.table::rbindlist(list(cml_scores_data, cms_scores_data), fill = TRUE)
  avg_vars <- get_additional_variables(ls_scores_data)

  ### single additional var
  expect_identical(avg_vars, "source_id")
  ### no _sd cols
  expect_false(NROW(grep("_sd$", colnames(ls_scores_data))) > 0)

  ls_scores_avg <- average_biological_replicates_dt(ls_scores_data, var = avg_vars, add_sd = TRUE)
  avg_vars <- get_additional_variables(ls_scores_avg)
  ### no additional vars
  expect_identical(avg_vars, NULL)
  ### _sd cols are present
  expect_true(NROW(grep("_sd$", colnames(ls_scores_avg))) > 0)

  ## excess
  cml_excess_data <- convert_se_assay_to_dt(cml_data, "excess")
  cml_excess_data$source_id <- "cm"
  cms_excess_data <- convert_se_assay_to_dt(cms_data, "excess")
  cms_excess_data$source_id <- "cms"
  ls_excess_data <- data.table::rbindlist(list(cml_excess_data, cms_excess_data), fill = TRUE)
  avg_vars <- get_additional_variables(ls_excess_data)

  ### single additional var
  expect_identical(avg_vars, "source_id")
  ### no _sd cols
  expect_false(NROW(grep("_sd$", colnames(ls_excess_data))) > 0)

  ls_excess_avg <- average_biological_replicates_dt(ls_excess_data, var = avg_vars, add_sd = TRUE)
  avg_vars <- get_additional_variables(ls_excess_avg)
  ### no additional vars
  expect_identical(avg_vars, NULL)
  ### _sd cols are present
  expect_true(NROW(grep("_sd$", colnames(ls_excess_avg))) > 0)

  ## iso
  cml_iso_data <- convert_se_assay_to_dt(cml_data, "isobolograms")
  cml_iso_data$source_id <- "cm"
  cms_iso_data <- convert_se_assay_to_dt(cms_data, "isobolograms")
  cms_iso_data$source_id <- "cms"
  ls_iso_data <- data.table::rbindlist(list(cml_iso_data, cms_iso_data), fill = TRUE)
  avg_vars <- get_additional_variables(ls_iso_data)

  ### single additional var
  expect_identical(avg_vars, "source_id")
  ### no _sd cols
  expect_false(NROW(grep("_sd$", colnames(ls_iso_data))) > 0)

  ls_iso_avg <- average_biological_replicates_dt(ls_iso_data, var = avg_vars, add_sd = TRUE)
  avg_vars <- get_additional_variables(ls_iso_avg)
  ### no additional vars
  expect_identical(avg_vars, NULL)
  ### _sd cols are present
  expect_true(NROW(grep("_sd$", colnames(ls_iso_avg))) > 0)
})

test_that("has_single_codrug_data works as expected", {
  expect_false(has_single_codrug_data("un_col"))
  expect_true(has_single_codrug_data(get_prettified_identifiers(c(
    "concentration2", "drug_name2"
  ), simplify = FALSE)))
  expect_true(
    has_single_codrug_data(c("Concentration 2", "Drug Name 2", "anything")))
  expect_true(
    has_single_codrug_data(c("Concentration_2", "DrugName_2", "anything"),
                           prettify_identifiers = FALSE))
  expect_true(
    has_single_codrug_data(c("Concentration 3", "Drug Name 3", "tissue"),
                           codrug_identifiers = c("concentration3", "drug_name3")))
  expect_true(
    has_single_codrug_data(c("Concentration_3", "DrugName_3", "tissue"),
                           prettify_identifiers = FALSE,
                           codrug_identifiers = c("concentration3", "drug_name3")))

  expect_error(
    has_single_codrug_data(list(drug = "test")),
    "Assertion on 'cols' failed: Must be of type 'character', not 'list'."
  )
  expect_error(
    has_single_codrug_data(c("Concentration 2", "Drug Name 2"), prettify_identifiers = "str"),
    "Assertion on 'prettify_identifiers' failed: Must be of type 'logical flag', not 'character'."
  )
  expect_error(
    has_single_codrug_data(c("drug", "conc"), codrug_identifiers = c(1, 2)),
    "Assertion on 'all(codrug_identifiers %in% names(get_env_identifiers(simplify = TRUE)))'",
    fixed = TRUE
  )
})

test_that("has_valid_codrug_data works as expected", {
  dt1 <-
    data.table::data.table(
      "Drug Name" = letters[seq_len(3)],
      "Concentration" = seq_len(3),
      "Drug Name 2" = "untreated",
      "Concentration 2" = NA,
      "Drug Name 3" = "untreated",
      "Concentration 3" = NA
    )
  dt2 <-
    data.table::data.table(
      "Drug Name" = letters[seq_len(3)],
      "Concentration" = seq_len(3),
      "Drug Name 2" = letters[4:6],
      "Concentration 2" = 4:6,
      "Drug Name 3" = letters[7:9],
      "Concentration 3" = 7:9
    )

  dt3 <-
    data.table::data.table(
      "DrugName" = letters[seq_len(3)],
      "Concentration" = seq_len(3),
      "DrugName_2" = letters[4:6],
      "Concentration_2" = 4:6,
      "DrugName_3" = letters[7:9],
      "Concentration_3" = 7:9
    )

  expect_true(has_valid_codrug_data(dt2))
  expect_false(has_valid_codrug_data(dt2, prettify_identifiers = FALSE))
  expect_true(
    has_valid_codrug_data(
      dt2,
      codrug_name_identifier = "drug_name3",
      codrug_conc_identifier = "concentration3"
    )
  )

  expect_false(has_valid_codrug_data(dt3))
  expect_true(has_valid_codrug_data(dt3, prettify_identifiers = FALSE))
  expect_true(
    has_valid_codrug_data(
      dt3,
      prettify_identifiers = FALSE,
      codrug_name_identifier = "drug_name3",
      codrug_conc_identifier = "concentration3"
    )
  )

  expect_false(has_valid_codrug_data(dt2[, c("Drug Name", "Concentration")]))

  dt2[["Concentration 2"]] <- NA
  expect_false(has_valid_codrug_data(dt2))

  dt2[["Drug Name 3"]] <- "untreated"
  expect_false(
    has_valid_codrug_data(
      dt2,
      codrug_name_identifier = "drug_name3",
      codrug_conc_identifier = "concentration3"
    )
  )

  expect_error(
    has_valid_codrug_data(colnames(dt1)),
    "Assertion on 'data' failed: Must be a data.table, not character."
  )
  expect_error(
    has_valid_codrug_data(dt1, prettify_identifiers = "str"),
    "Assertion on 'prettify_identifiers' failed: Must be of type 'logical flag', not 'character'."
  )
  expect_error(
    has_valid_codrug_data(dt1, codrug_name_identifier = c("id1", "id2")),
    "Assertion on 'codrug_name_identifier' failed: Must have length 1."
  )
  expect_error(
    has_valid_codrug_data(dt1, codrug_conc_identifier = c("id1", "id2")),
    "Assertion on 'codrug_conc_identifier' failed: Must have length 1."
  )

})

test_that("remove_codrug_data works as expected", {
  dt1 <-
    data.table::data.table(
      "Drug Name" = letters[seq_len(3)],
      "Concentration" = seq_len(3),
      "Drug Name 2" = "untreated",
      "Concentration 2" = NA,
      "Drug Name 3" = "untreated",
      "Concentration 3" = NA
    )

  sdt <- remove_codrug_data(dt1)
  exp_cols <- c("Drug Name", "Concentration", "Drug Name 3", "Concentration 3")
  expect_identical(colnames(sdt), exp_cols)

  sdt <- remove_codrug_data(dt1, codrug_identifiers = c("drug_name3", "concentration3"))
  exp_cols <- c("Drug Name", "Concentration", "Drug Name 2", "Concentration 2")
  expect_identical(colnames(sdt), exp_cols)

  dt2 <-
    data.table::data.table(
      "DrugName" = letters[seq_len(3)],
      "Concentration" = seq_len(3),
      "DrugName_2" = "untreated",
      "Concentration_2" = NA,
      "DrugName_3" = "untreated",
      "Concentration_3" = NA
    )

  sdt <- remove_codrug_data(dt2, prettify_identifiers = FALSE)
  exp_cols <- c("DrugName", "Concentration", "DrugName_3", "Concentration_3")
  expect_identical(colnames(sdt), exp_cols)

  expect_error(
    remove_codrug_data(colnames(dt1)),
    "Assertion on 'data' failed: Must be a data.table, not character."
  )
  expect_error(
    remove_codrug_data(dt1, prettify_identifiers = 1),
    "Assertion on 'prettify_identifiers' failed: Must be of type 'logical flag', not 'double'."
  )
  expect_error(
    remove_codrug_data(dt1, codrug_identifiers = "str"),
    "failed: Must be TRUE."
  )
})

test_that("is_combo_data as expected", {
  rdata <- data.table::data.table(Gnumber = seq_len(10),
                                  Concentration = runif(10), Ligand = c(rep(0.5, 5), rep(0, 5)))
  se <- SummarizedExperiment::SummarizedExperiment(rowData = rdata)
  expect_false(is_combo_data(se))

  nrows <- 10
  ncols <- 6
  mx <- matrix(runif(nrows * ncols, 1, 1e4), nrows)
  se <- SummarizedExperiment::SummarizedExperiment(
    rowData = rdata,
    assays = list(excess = mx, scores = mx, isobolograms = mx))
  expect_true(is_combo_data(se))

  expect_error(is_combo_data(list()), "Must inherit from class 'SummarizedExperiment'")
})

test_that("get_additional_variables works as expected", {
  rdata1 <- data.table::data.table(Gnumber = seq_len(10),
                                   Concentration = runif(10),
                                   Ligand = c(rep(0.5, 5), rep(0, 5)))
  rdata2 <- data.table::data.table(`Drug Name` = seq_len(10),
                                   Concentration = runif(10),
                                   Ligand = c(rep(0.5, 10)),
                                   Replicate = seq_len(2))
  rdata3 <- data.table::data.table(Gnumber = seq_len(10),
                                   Concentration = runif(10))
  rdata4 <- data.table::data.table(Gnumber = seq_len(10),
                                   Concentration = runif(10),
                                   Concentration_2 = runif(10),
                                   Ligand = c(rep(0.5, 10)),
                                   Ligand = c(rep(0.1, 5), rep(0, 5)))

  add_var1 <- get_additional_variables(rdata1, prettified = TRUE)
  add_var2_nonunique <- get_additional_variables(rdata2, prettified = TRUE)
  add_var2_unique <- get_additional_variables(rdata2, unique = TRUE, prettified = TRUE)
  add_var3 <- get_additional_variables(rdata3, prettified = TRUE)
  add_var4_nonunique <- get_additional_variables(rdata4, prettified = TRUE)
  add_var4_unique <- get_additional_variables(rdata4, unique = TRUE, prettified = TRUE)

  expect_equal(add_var1, "Ligand")
  expect_equal(add_var2_nonunique, "Replicate")
  expect_equal(add_var2_unique, c("Ligand", "Replicate"))
  expect_equal(add_var3, NULL)
  expect_equal(add_var4_nonunique, "Concentration_2")
  expect_equal(add_var4_unique, c("Concentration_2", "Ligand"))

  expect_equal(get_additional_variables(FALSE), NULL)
  expect_equal(get_additional_variables(NA), NULL)
  expect_equal(get_additional_variables(c(1, 2, 3)), NULL)
  expect_equal(get_additional_variables(unlist(rdata1)), NULL)


  rdata5 <- data.table::data.table(Gnumber = seq_len(10),
                                   Concentration = runif(10),
                                   Concentration_2 = runif(10),
                                   `IC50 (GDS)` = runif(10))
  expect_equal(get_additional_variables(rdata5), NULL)
})


test_that("convert_se_assay_to_custom_dt as expected", {
  json_path <- system.file(package = "gDRutils", "test_settings_2.json")
  s <- get_settings_from_json(json_path = json_path)

  se <- get_synthetic_data("finalMAE_small")[[1]]
  dt1 <- convert_se_assay_to_custom_dt(se, assay_name = "Metrics")
  checkmate::expect_data_table(dt1, min.rows = 2, min.cols = 2)
  expect_true(all(s$METRIC_WISH_LIST %in% names(dt1)))
  dt2 <-
    convert_se_assay_to_custom_dt(se, assay_name = "Metrics", output_table = "Metrics_raw")
  checkmate::expect_data_table(dt2, min.rows = 2, min.cols = 2)
  expect_true(all(s$METRIC_WISH_LIST %in% names(dt2)))
  dt3 <-
    convert_se_assay_to_custom_dt(se, assay_name = "Metrics", output_table = "Metrics_initial")
  checkmate::expect_data_table(dt3, min.rows = 2, min.cols = 2)
  expect_false(identical(dt2, dt3))
  checkmate::expect_data_table(dt2, min.rows = 2, min.cols = 2)
  expect_true(all(c("x_mean", "x_AOC", "x_AOC_range", "xc50", "x_max", "ec50",
                    "x_inf", "x_0", "h", "r2", "x_sd_avg", "fit_type") %in% names(dt3)))
  dt4 <- convert_se_assay_to_custom_dt(se, assay_name = "Averaged")
  checkmate::expect_data_table(dt2, min.rows = 2, min.cols = 2)
  expect_true(
    all(c("GR value", "Relative Viability", "Std GR value", "Std Relative Viability") %in% names(dt4)))
  dt5 <- convert_se_assay_to_custom_dt(se, assay_name = "Averaged", output_table = "Metrics")
  expect_true(identical(dt4, dt5))

  se2 <- get_synthetic_data("finalMAE_combo_matrix")[[1]]
  dt6 <- convert_se_assay_to_custom_dt(se2, assay_name = "Metrics")
  checkmate::expect_data_table(dt6, min.rows = 2, min.cols = 2)
  expect_true(all(s$METRIC_WISH_LIST %in% names(dt6)))
  dt7 <-
    convert_se_assay_to_custom_dt(se2, assay_name = get_combo_assay_names()[1])
  checkmate::expect_data_table(dt7, min.rows = 2, min.cols = 2)
  expect_true(all(names(get_combo_excess_field_names()) %in% names(dt7)))

  expect_error(convert_se_assay_to_custom_dt(as.list(se), assay_name = "Metrics"))
  expect_error(convert_se_assay_to_custom_dt(as.list(se), output_table = "Averaged"))
  expect_error(
    convert_se_assay_to_custom_dt(as.list(se), assay_name = "Averaged", output_table = "Metrics_raw"))
  expect_error(convert_se_assay_to_custom_dt(se, "xxx"))
  expect_error(convert_se_assay_to_custom_dt(se, "Metrics", "xxx"))
})


test_that("capVals works as expected", {
  dt1 <- data.table::data.table(
    `E Max` = c(-0.1, 0, 0.5, 1.2),
    `GR Max` = c(-1.1, -1, 0.5, 1.2),
    `RV AOC within set range` = c(-0.2, -0.1, 0, 3),
    `GR AOC within set range` = c(-0.2, -0.1, 0, 3),
    `GR50` = c(0, 1e-7, 10, 34),
    `IC50` = c(0, 1e-7, 10, 34),
    `EC50` = c(0, 1e-7, 10, 34),
    check.names = FALSE
  )
  dt2 <- data.table::data.table(
    `E Max` = c(0, 0, 0.5, 1.1),
    `GR Max` = c(-1, -1, 0.5, 1.1),
    `RV AOC within set range` = c(-0.1, -0.1, 0, 3),
    `GR AOC within set range` = c(-0.1, -0.1, 0, 3),
    `GR50` = c(1e-4, 1e-4, 10, 30),
    `IC50` = c(1e-4, 1e-4, 10, 30),
    `EC50` = c(NA, 1e-4, 10, 30),
    check.names = FALSE
  )
  dt3 <- data.table::data.table(
    A = LETTERS[1:10],
    B = letters[1:10],
    C = 1:10
  )
  dt1c <- capVals(dt1)
  dt2c <- capVals(dt2)
  dt2c_2 <- capVals(dt2[, 1:4])
  dt3c <- capVals(dt3)
  # remove index attribute, created inside capVals (for comparison purposes)
  attr(dt1c, "index") <- NULL
  attr(dt2c, "index") <- NULL
  attr(dt2c_2, "index") <- NULL
  attr(dt3c, "index") <- NULL

  expect_false(identical(dt1c, dt1))
  expect_identical(dt2c, dt2)
  expect_identical(dt2c_2, dt2[, 1:4])
  expect_identical(dt3c, dt3)

  # values are capped correctly
  expect_equal(dt1c, dt2)

  expect_error(capVals(as.list(dt1)), "Must be a data.table")
})

test_that("calc_sd works as expected", {
  expect_equal(calc_sd(c(1, 2, 3, 4, 5)), sd(c(1, 2, 3, 4, 5), na.rm = TRUE))
  expect_equal(calc_sd(c(10, 20, 30)), sd(c(10, 20, 30), na.rm = TRUE))
  expect_equal(calc_sd(c(1)), 0)
  expect_true(is.na(calc_sd("2")))
  expect_true(is.na(calc_sd(TRUE)))
  expect_true(is.na(calc_sd(numeric(0))))
  expect_equal(calc_sd(c(1, 2, NA, 4, 5)), sd(c(1, 2, NA, 4, 5), na.rm = TRUE))
  expect_true(is.na(calc_sd(c(NA, NA, NA))))
})

test_that("remove_drug_batch works as expected", {
  # no suffix - nothing changes
  expect_equal(remove_drug_batch("G00060245"), "G00060245")
  # expected suffix - remove
  expect_equal(remove_drug_batch("G00060245.1-8"), "G00060245")
  expect_equal(remove_drug_batch("G00060245.18"), "G00060245")
  expect_equal(remove_drug_batch("G02948263.1-1.DMA"), "G02948263")
  # (single codrug) - remove
  expect_equal(remove_drug_batch("G03252046.1-2;G00376771"), "G03252046")
  # (two codrugs) - remove
  expect_equal(
    remove_drug_batch("G03256376.1-2;G00376771.1-19;G02557755"), "G03256376")

  # (Gnumber followed by the ",") -remove
  expect_equal(remove_drug_batch("G00018838, Cisplatin"), "G00018838")

  # suffix added by set_unique_drug_names_dt function (prevent duplication) - nothing changes
  expect_equal(remove_drug_batch("G00060245_(G00060245.1-8)"),
               "G00060245_(G00060245.1-8)")

  # test non-default values of other parameters
  expect_equal(remove_drug_batch("DRUG_01.123", drug_p = "DRUG_[0-9]+"),
               "DRUG_01")
  expect_equal(remove_drug_batch("G00001234:22-1", sep_p = ":"), "G00001234")
  expect_equal(remove_drug_batch("G00001234.28", batch_p = "[0-9]+"),
               "G00001234")

  # test drug_vec as non-character input
  expect_equal(remove_drug_batch(12345L), "12345")
  expect_equal(remove_drug_batch(9876.54), "9876.54")
  expect_equal(remove_drug_batch(c("G00060245.1", 112233)), c("G00060245", "112233"))
  expect_equal(remove_drug_batch(12345.678, drug_p = "[0-9]{5}", sep_p = "\\."), "12345")

  # error tests
  expect_error(remove_drug_batch(list(drug = "G00000001")), "Assertion on 'drug_vec' failed")
  expect_error(remove_drug_batch("G00000001", drug_p = list(1)),
               "Assertion on 'drug_p' failed")
  expect_error(remove_drug_batch("G00000001", sep_p = list(1)),
               "Assertion on 'sep_p' failed")
  expect_error(remove_drug_batch("G00000001", batch_p = list(1)),
               "Assertion on 'batch_p' failed")

})

test_that("cap_assay_infinities works as expected", {
  # single-agent data - data expected tests
  sdata <- get_synthetic_data("finalMAE_medium")
  smetrics_data <- convert_se_assay_to_dt(sdata[[get_supported_experiments("sa")]],
                                          "Metrics")

  saveraged_data <- convert_se_assay_to_dt(sdata[[get_supported_experiments("sa")]],
                                           "Averaged")
  ## add some Infs/-Infs
  smetrics_data$xc50[1:30] <- -Inf
  smetrics_data$xc50[100:103] <- Inf
  smetrics_data2 <- cap_assay_infinities(saveraged_data,
                                         smetrics_data,
                                         experiment_name = get_supported_experiments("sa")) # default
  smetrics_data3 <- cap_assay_infinities(saveraged_data,
                                         smetrics_data,
                                         experiment_name = get_supported_experiments("sa"),
                                         capping_fold = 1)

  ## data with inf/-inf values
  inf_idx <- which(is.infinite(smetrics_data$xc50))
  expect_true(NROW(inf_idx) > 0)
  # no Inf/-Inf after running the function
  inf_idx2 <- which(is.infinite(smetrics_data2$xc50))
  expect_true(NROW(inf_idx2) == 0)
  inf_idx3 <- which(is.infinite(smetrics_data3$xc50))
  expect_true(NROW(inf_idx2) == 0)
  # dim
  expect_equal(dim(smetrics_data), dim(smetrics_data2))
  expect_equal(dim(smetrics_data), dim(smetrics_data3))
  ##  Inf values
  inf_idx_lower <- which(smetrics_data[order(x_mean)]$xc50 == -Inf)
  inf_idx_upper <- which(smetrics_data[order(x_mean)]$xc50 == Inf)
  expect_identical(unique(smetrics_data3[order(x_mean)][inf_idx_lower, ]$xc50 /
                            smetrics_data2[order(x_mean)][inf_idx_lower, ]$xc50), 5)
  expect_identical(unique(smetrics_data2[order(x_mean)][inf_idx_upper, ]$xc50 /
                            smetrics_data3[order(x_mean)][inf_idx_upper, ]$xc50), 5)
  expect_true(all(names(smetrics_data2) == names(smetrics_data)))
  expect_true(all(names(smetrics_data3) == names(smetrics_data)))

  ## data without infinities
  smetrics_data4 <- cap_assay_infinities(saveraged_data,
                                         smetrics_data2,
                                         experiment_name = get_supported_experiments("sa"))
  expect_identical(smetrics_data2, smetrics_data4)
  expect_true(all(names(smetrics_data4) == names(smetrics_data)))

  ## non-default column to be changed
  smetrics_data5 <- smetrics_data
  smetrics_data5$custom_col <- smetrics_data5$xc50
  smetrics_data6 <- cap_assay_infinities(saveraged_data,
                                         smetrics_data5,
                                         experiment_name = "single-agent",
                                         col = "custom_col")
  expect_identical(smetrics_data2$xc50, smetrics_data6$custom_col)
  expect_true(any(smetrics_data6$xc50 != smetrics_data2$xc50))
  expect_true(all(names(smetrics_data6) == names(smetrics_data5)))

  # combination data - data expected tests
  cdata <- get_synthetic_data("finalMAE_combo_matrix")
  scaveraged_data <- convert_se_assay_to_dt(cdata[[get_supported_experiments("combo")]],
                                            "Averaged")
  scmetrics_data <- convert_se_assay_to_dt(cdata[[get_supported_experiments("combo")]],
                                           "Metrics")
  scmetrics_data2 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data,
                                          experiment_name = get_supported_experiments("combo"))
  scmetrics_data3 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data,
                                          experiment_name = get_supported_experiments("combo"),
                                          capping_fold = 1)
  ## data with inf/-inf values
  inf_idx <- which(is.infinite(scmetrics_data$xc50))
  expect_true(NROW(inf_idx) > 0)
  ## no Inf/-Inf after running the function
  inf_idx2 <- which(is.infinite(scmetrics_data2$xc50))
  expect_true(NROW(inf_idx2) == 0)
  inf_idx3 <- which(is.infinite(scmetrics_data3$xc50))
  expect_true(NROW(inf_idx3) == 0)
  # dim
  expect_equal(dim(scmetrics_data), dim(scmetrics_data2))
  expect_equal(dim(scmetrics_data), dim(scmetrics_data3))
  ##  Inf values
  inf_idx_lower <- which(scmetrics_data[order(x_mean)]$xc50 == -Inf)
  inf_idx_upper <- which(scmetrics_data[order(x_mean)]$xc50 == Inf)

  expect_true(all(names(scmetrics_data2) == names(scmetrics_data)))
  expect_true(all(names(scmetrics_data3) == names(scmetrics_data)))

  expect_equal(unique(
    scmetrics_data3[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data2[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data2[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data3[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data3[order(x_mean)][inf_idx_lower, ][dilution_drug == "codilution", ]$xc50 /
      scmetrics_data2[order(x_mean)][inf_idx_lower, ][dilution_drug == "codilution", ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data2[order(x_mean)][inf_idx_upper, ][dilution_drug == "codilution", ]$xc50 /
      scmetrics_data3[order(x_mean)][inf_idx_upper, ][dilution_drug == "codilution", ]$xc50), 5)

  ## data without infinities
  scmetrics_data4 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data2,
                                          experiment_name = get_supported_experiments("combo"))
  expect_identical(scmetrics_data2, scmetrics_data4)

  ## lack of dilution_drug - codilution
  scmetrics_data_lack_1 <- data.table::copy(scmetrics_data)[dilution_drug != "codilution"]

  scmetrics_data2 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data_lack_1,
                                          experiment_name = get_supported_experiments("combo"))
  scmetrics_data3 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data_lack_1,
                                          experiment_name = get_supported_experiments("combo"),
                                          capping_fold = 1)
  ## data with inf/-inf values
  inf_idx <- which(is.infinite(scmetrics_data_lack_1$xc50))
  expect_true(NROW(inf_idx) > 0)
  ## no Inf/-Inf after running the function
  inf_idx2 <- which(is.infinite(scmetrics_data2$xc50))
  expect_true(NROW(inf_idx2) == 0)
  inf_idx3 <- which(is.infinite(scmetrics_data3$xc50))
  expect_true(NROW(inf_idx3) == 0)
  # dim
  expect_equal(dim(scmetrics_data_lack_1), dim(scmetrics_data2))
  expect_equal(dim(scmetrics_data_lack_1), dim(scmetrics_data3))
  ##  Inf values
  inf_idx_lower <- which(scmetrics_data_lack_1[order(x_mean)]$xc50 == -Inf)
  inf_idx_upper <- which(scmetrics_data_lack_1[order(x_mean)]$xc50 == Inf)

  expect_true(all(names(scmetrics_data2) == names(scmetrics_data_lack_1)))
  expect_true(all(names(scmetrics_data3) == names(scmetrics_data_lack_1)))

  expect_equal(unique(
    scmetrics_data3[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data2[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data2[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data3[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)

  ## lack of dilution_drug - drug_1
  scmetrics_data_lack_2 <- data.table::copy(scmetrics_data)[dilution_drug != "drug_1"]

  scmetrics_data2 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data_lack_2,
                                          experiment_name = get_supported_experiments("combo"))
  scmetrics_data3 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data_lack_2,
                                          experiment_name = get_supported_experiments("combo"),
                                          capping_fold = 1)
  ## data with inf/-inf values
  inf_idx <- which(is.infinite(scmetrics_data_lack_2$xc50))
  expect_true(NROW(inf_idx) > 0)
  ## no Inf/-Inf after running the function
  inf_idx2 <- which(is.infinite(scmetrics_data2$xc50))
  expect_true(NROW(inf_idx2) == 0)
  inf_idx3 <- which(is.infinite(scmetrics_data3$xc50))
  expect_true(NROW(inf_idx3) == 0)
  # dim
  expect_equal(dim(scmetrics_data_lack_2), dim(scmetrics_data2))
  expect_equal(dim(scmetrics_data_lack_2), dim(scmetrics_data3))
  ##  Inf values
  inf_idx_lower <- which(scmetrics_data_lack_2[order(x_mean)]$xc50 == -Inf)
  inf_idx_upper <- which(scmetrics_data_lack_2[order(x_mean)]$xc50 == Inf)

  expect_true(all(names(scmetrics_data2) == names(scmetrics_data_lack_2)))
  expect_true(all(names(scmetrics_data3) == names(scmetrics_data_lack_2)))

  expect_equal(unique(
    scmetrics_data3[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data2[order(x_mean)][inf_idx_lower, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data2[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50 /
      scmetrics_data3[order(x_mean)][inf_idx_upper, ][dilution_drug %in% c("drug_1", "drug_2"), ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data3[order(x_mean)][inf_idx_lower, ][dilution_drug == "codilution", ]$xc50 /
      scmetrics_data2[order(x_mean)][inf_idx_lower, ][dilution_drug == "codilution", ]$xc50), 5)
  expect_equal(unique(
    scmetrics_data2[order(x_mean)][inf_idx_upper, ][dilution_drug == "codilution", ]$xc50 /
      scmetrics_data3[order(x_mean)][inf_idx_upper, ][dilution_drug == "codilution", ]$xc50), 5)

  ## NA in dilution_drug
  scmetrics_data_NA <- data.table::copy(scmetrics_data)[, dilution_drug := NA]

  scmetrics_data2 <- cap_assay_infinities(scaveraged_data,
                                          scmetrics_data_NA,
                                          experiment_name = get_supported_experiments("combo"))
  ## data with inf/-inf values
  inf_idx <- which(is.infinite(scmetrics_data_NA$xc50))
  expect_true(NROW(inf_idx) > 0)
  ## no Inf/-Inf after running the function
  inf_idx2 <- which(is.infinite(scmetrics_data2$xc50))
  expect_true(NROW(inf_idx2) == NROW(inf_idx))
  # dim
  expect_equal(dim(scmetrics_data_NA), dim(scmetrics_data2))
  ##  Inf values
  inf_idx_lower <- which(scmetrics_data_NA[order(x_mean)]$xc50 == -Inf)
  inf_idx_upper <- which(scmetrics_data_NA[order(x_mean)]$xc50 == Inf)

  expect_equal(scmetrics_data_NA[inf_idx_lower, ]$xc50, scmetrics_data2[inf_idx_lower, ]$xc50)
  expect_equal(scmetrics_data_NA[inf_idx_upper, ]$xc50, scmetrics_data2[inf_idx_upper, ]$xc50)

  expect_true(all(names(scmetrics_data2) == names(scmetrics_data_NA)))

  ## list with combined standardized conc and conc2 are longer than in dilution_drug data
  cmetrics_d <- data.table::data.table(
    DrugName = rep("drug_001", 14),
    DrugName_2 = rep("drug_021", 14),
    CellLineName = rep("celllinename_AZ", 14),
    xc50 = withr::with_seed(42, rnorm(n = 14, mean = 0.11, sd = 0.13)),
    dilution_drug = rep("codilution", 14),
    normalization_type = rep(c("RV", "GR"), 7),
    ratio = rep(c(0.006, 0.050, 0.200, 0.500, 2.000, 10.000, 40.000), each = 2)
  )
  cmetrics_d$xc50[c(1, 5, 8, 12)] <- Inf

  ls_conc <- c(0.000000000, 0.001524158, 0.004572471, 0.013717406, 0.041152289,
               0.123456795, 0.370370169, 1.111112414, 3.333335288, 10.000000000)
  ls_conc_2 <- c(0.000000000, 0.000762079, 0.002286236, 0.006858719, # 0.020576144,
                 0.061728397, 0.185185083, 0.555556202, 1.666667628, 4.999999950)
  ls_norm <- c("RV", "GR")
  caveraged_d <- expand.grid(Concentration = ls_conc,
                             Concentration_2 = ls_conc_2,
                             normalization_type = ls_norm,
                             stringsAsFactors = FALSE)
  caveraged_d <- cbind(
    data.table::data.table(
      DrugName = rep("drug_001", NROW(caveraged_d)),
      DrugName_2 = rep("drug_021", NROW(caveraged_d)),
      CellLineName = rep("celllinename_AZ", NROW(caveraged_d)),
      x = withr::with_seed(42, rnorm(n = NROW(caveraged_d), mean = 0.11, sd = 0.13))
    ),
    caveraged_d)

  expect_warning({
    cmetrics_d_capped <- cap_assay_infinities(caveraged_d,
                                              cmetrics_d,
                                              experiment_name = get_supported_experiments("combo"))
  })
  expect_equal(NROW(cmetrics_d_capped), NROW(cmetrics_d))

  expect_true(all(names(cmetrics_d_capped) == names(cmetrics_d)))

  # test non-default values of other parameters
  expect_error(cap_assay_infinities(list(a = 2)), "Must be a data.table")
  expect_error(cap_assay_infinities(saveraged_data, list(a = 2)),
               "Must be a data.table")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = "test"),
               "Must be element of set ")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = get_supported_experiments("cd")),
               "unsupported experiment:'co-dilution'")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = get_supported_experiments("sa"),
                                    col = 2),
               "Must be of type 'string'")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = get_supported_experiments("sa"),
                                    col = "no_col"),
               "Must be of type 'numeric', not 'NULL'")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = get_supported_experiments("sa"),
                                    col = "fit_type"),
               "Must be of type 'numeric', not 'character'")
  expect_error(cap_assay_infinities(saveraged_data,
                                    smetrics_data,
                                    experiment_name = get_supported_experiments("sa"),
                                    capping_fold = "x"),
               "Must be of type 'number'")
})

test_that("map_conc_to_standardized_conc works as expected", {
  ratio <- 0.5
  conc1 <- c(0, 10 ^ (seq(-3, 1, ratio)))

  shorter_range <- conc1[-1]
  noise <- runif(length(shorter_range), 1e-12, 1e-11)
  conc2 <- shorter_range + noise

  obs <- map_conc_to_standardized_conc(conc1, conc2)
  expect_true(methods::is(obs, "data.table"))
})

test_that(".standardize_conc works as expected", {
  concs <- 10 ^ (seq(-1, 1, 0.9))
  obs <- .standardize_conc(concs)
  expect_equal(obs, c(0.1, 0.794, 6.31))

  # a series of more than four concentrations covers the whole range, also with a top
  # concentration above 1
  concs <- 10 ^ (seq(-3, 1, 0.5))
  expect_equal(.standardize_conc(concs), round_concentration(concs, 3))
  expect_equal(.standardize_conc(concs / 1000), round_concentration(concs / 1000, 3))
})

test_that(".calculate_dilution_ratio works as expected", {
  ratio <- 0.5
  concs <- 10 ^ (seq(-3, 1, ratio))
  obs <- .calculate_dilution_ratio(concs)
  expect_equal(obs, ratio)

  obs <- .calculate_dilution_ratio(concs[1:2])
  expect_equal(obs, ratio)

  ratio_2 <- 0.3
  concs_2 <- 10 ^ (seq(-3, 1, ratio_2))
  obs <- .calculate_dilution_ratio(c(concs, concs_2))
  expect_equal(obs, c(ratio, ratio_2)[which.max(c(NROW(concs), NROW(concs_2)))])

  expect_error(.calculate_dilution_ratio(concs[1]),
               "Assertion on 'concs' failed: Must have length >= 2")
  expect_error(.calculate_dilution_ratio(letters[1:5]),
               "Assertion on 'concs' failed: Must be of type 'numeric'")
})


test_that("split_big_table_for_xlsx works as expected", {

  # split_big_table_for_xlsx
  dt_list <- list(
    DT_row = data.table::data.table(
      column_1 = seq_len(1000500),
      column_2 = seq_len(1000500)
    ),
    DT_ok = data.table::data.table(
      column_1 = seq_len(4),
      column_2 = seq_len(4),
      column_3 = seq_len(4),
      column_4 = seq_len(4)
    ),
    DT_col = data.table::data.table(
      matrix(seq_len(33000), ncol = 16500)
    )
  )

  out <- split_big_table_for_xlsx(dt_list)
  expect_equal(length(out), length(dt_list) + 2)
  expect_true("DT_ok" %in% names(out))
  expect_false(all(c("DT_row", "DT_col") %in% names(out)))
  expect_true(all(unlist(lapply(out, function(x) inherits(x, "data.table")))))

  dt_list_2 <- list(DT = dt_list$DT_ok)
  expect_error(split_big_table_for_xlsx(dt_list_2, max_row = 2, max_col = 2))
  out_2 <- split_big_table_for_xlsx(dt_list_2, max_row = 2, max_col = NULL)
  out_2 <- split_big_table_for_xlsx(out_2, max_row = NULL, max_col = 2)
  expect_equal(length(out_2), 4)

  # tables >2x the limit must produce >2 sheets
  dt_big <- list(big = data.table::data.table(x = seq_len(25), y = seq_len(25)))
  out_3 <- split_big_table_for_xlsx(dt_big, max_row = 10)
  expect_equal(length(out_3), 3L)
  expect_equal(names(out_3), c("big_1", "big_2", "big_3"))
  expect_equal(NROW(out_3[[1]]), 10L)
  expect_equal(NROW(out_3[[2]]), 10L)
  expect_equal(NROW(out_3[[3]]), 5L)
})

test_that("get_gDR_session_info behaves correctly under various conditions", {
  exp_dt_empty <- data.table::data.table(Package = character(0),
                                         Version = character(0))
  expect_equal(get_gDR_session_info(pattern = "xyzxyz"), exp_dt_empty)

  checkmate::expect_data_table(get_gDR_session_info())

  ip_correct_versions <- matrix(c(
    "gDRdummyPackage", "0.1", .Library,
    "gDRdummyPackage", "0.2", .Library,
    "gDRdummyPackage2", "0.99", .Library,
    "gDRdummyPackage2", "0.99", .Library
  ), nrow = 4, byrow = TRUE)
  colnames(ip_correct_versions) <- c("Package", "Version", "LibPath")

  exp_dt_correct_versions <- data.table::data.table(
    Package = c("gDRdummyPackage", "gDRdummyPackage2"),
    Version = c("0.1", "0.99")
  )

  mockery::stub(where = get_gDR_session_info,
                what = "utils::installed.packages",
                how = ip_correct_versions)

  expect_equal(get_gDR_session_info(), exp_dt_correct_versions)

  # Version comparison must be numeric, not lexicographic (GDR-3499): # nolint: ticket_ref_linter.
  # 0.2.100 is newer than 0.2.99 and must NOT be flagged as outdated.
  ip_semver <- matrix(c(
    "gDRdummyPackage3", "0.2.100", .Library,
    "gDRdummyPackage3", "0.2.99", .Library
  ), nrow = 2, byrow = TRUE)
  colnames(ip_semver) <- c("Package", "Version", "LibPath")

  mockery::stub(where = get_gDR_session_info,
                what = "utils::installed.packages",
                how = ip_semver)

  expect_no_warning(res_semver <- get_gDR_session_info(pattern = "gDRdummyPackage3"))
  expect_equal(res_semver$Version, "0.2.100")
})
