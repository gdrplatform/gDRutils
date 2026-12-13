.round_params <- function(df) {
  df[] <- lapply(df, round, 4)
  df
}


# The single fitting path, called the way fit_curves() used to call its copy: once per
# normalization type, with that type's x_0. The test data names its column
# normalization_types.
.fit_per_type <- function(df_, e_0 = 1, GR_0 = 1, normalization_type = c("RV", "GR"), ...) {
  out <- lapply(normalization_type, function(nt) {
    sub <- data.table::as.data.table(df_)[normalization_types == nt]
    sub$normalization_type <- nt
    res <- fit_drug_response_metrics(sub, x_0 = if (nt == "RV") e_0 else GR_0, ...)
    data.table::as.data.table(c(res, fit_source = "gDR"))
  })
  out <- data.table::rbindlist(out, fill = TRUE)
  rownames(out) <- paste0(out$normalization_type, "_gDR")
  out
}


test_that("fit_curves() and logisticFit() are deprecated wrappers over the single fit", {
  df_ <- data.table::copy(df_resp)
  df_$normalization_type <- df_$normalization_types
  expect_warning(got <- fit_curves(df_, series_identifiers = "Concentration", e_0 = 1,
                                   GR_0 = 1),
                 "deprecated")
  expect_equal(got, .fit_per_type(df_resp), ignore_attr = TRUE)
  expect_identical(rownames(got), c("RV_gDR", "GR_gDR"))

  rv <- df_[normalization_type == "RV"]
  expect_warning(one <- logisticFit(rv$Concentration, rv$x, rv$x_std), "deprecated")
  expect_equal(one, data.table::as.data.table(fit_drug_response_metrics(rv)),
               ignore_attr = TRUE)
  # the old GR priors (x_inf allowed below zero) select the GR profile
  gr <- df_[normalization_type == "GR"]
  expect_warning(one_gr <- logisticFit(gr$Concentration, gr$x, gr$x_std,
                                       lower = c(0.1, -1, -1, 1e-4)), "deprecated")
  expect_identical(one_gr$normalization_type, "GR")
})


# Two replicates per concentration, a balanced RV design with a constant x_std.
.dup_concs <- 10 ^ seq(-3, 1, length.out = 6)
.dup_x1 <- c(1.25, 0.93, 0.71, 0.42, 0.21, 0.12)
.dup_x2 <- c(0.97, 0.91, 0.66, 0.47, 0.18, 0.09)
# responses are capped at x_0 + cap before averaging
.dup_x_avg <- (pmin(.dup_x1, 1.1) + pmin(.dup_x2, 1.1)) / 2

# An unbalanced GR design with a varying x_std, fitted with x_0 = NA and cap = 0.2
# (limit 1 + cap = 1.2), and the same data averaged by hand.
.unbal <- data.table::data.table(
  Concentration = rep(10 ^ seq(-3, 1, length.out = 6), c(3, 1, 2, 1, 3, 2)),
  x = c(1.35, 1.05, 1.15, 0.98, 0.72, 0.64, 0.31, -0.05, 0.02, -0.12, -0.31, -0.25),
  x_std = c(0.04, 0.06, 0.05, 0.08, 0.03, 0.07, 0.09, 0.05, 0.02, 0.04, 0.1, 0.06),
  normalization_type = "GR"
)
.unbal_hand <- data.table::data.table(
  Concentration = 10 ^ seq(-3, 1, length.out = 6),
  x = c(mean(c(1.2, 1.05, 1.15)), 0.98, mean(c(0.72, 0.64)), 0.31,
        mean(c(-0.05, 0.02, -0.12)), mean(c(-0.31, -0.25))),
  x_std = c(mean(c(0.04, 0.06, 0.05)), 0.08, mean(c(0.03, 0.07)), 0.09,
            mean(c(0.05, 0.02, 0.04)), mean(c(0.1, 0.06))),
  normalization_type = "GR"
)

test_that("logisticFit() averages duplicated concentrations, as the old logisticFit() did", {
  concs <- .dup_concs
  warns <- capture_warnings(
    dup <- logisticFit(rep(concs, 2), c(.dup_x1, .dup_x2), rep(0.05, 12))
  )
  expect_true(any(grepl("deprecated", warns)))
  expect_true("duplicates were found, averaging values" %in% warns)
  pre <- suppressWarnings(logisticFit(concs, .dup_x_avg, rep(0.05, 6)))
  expect_equal(dup, pre)
  # min of the two highest-concentration averages: (0.21 + 0.18) / 2, (0.12 + 0.09) / 2
  expect_equal(dup$x_max, 0.105)

  # no x_std column when std_norm_values is NULL
  dup_null <- suppressWarnings(logisticFit(rep(concs, 2), c(.dup_x1, .dup_x2), NULL))
  expect_equal(dup_null, suppressWarnings(logisticFit(concs, .dup_x_avg, NULL)))

  # NA concentrations are not duplicates
  warns <- capture_warnings(
    logisticFit(c(concs, NA, NA), c(.dup_x1, 0.5, 0.5), rep(0.05, 8))
  )
  expect_false("duplicates were found, averaging values" %in% warns)

  # GR, x_0 = NA, unbalanced replicates, varying x_std
  gr_lower <- c(0.1, -1, -1, 1e-4)
  warns <- capture_warnings(
    got <- logisticFit(.unbal$Concentration, .unbal$x, .unbal$x_std, x_0 = NA,
                       lower = gr_lower, cap = 0.2)
  )
  expect_true("duplicates were found, averaging values" %in% warns)
  pre <- suppressWarnings(
    logisticFit(.unbal_hand$Concentration, .unbal_hand$x, .unbal_hand$x_std, x_0 = NA,
                lower = gr_lower, cap = 0.2)
  )
  expect_equal(got, pre)
  expect_identical(got$normalization_type, "GR")
  expect_equal(got$x_max, -0.28)
  expect_equal(got$x_sd_avg, mean(.unbal_hand$x_std))
})


test_that("fit_curves() averages duplicated concentrations instead of stopping", {
  df_ <- data.table::data.table(Concentration = rep(.dup_concs, 2),
                                x = c(.dup_x1, .dup_x2), normalization_type = "RV")
  warns <- capture_warnings(
    got <- fit_curves(df_, series_identifiers = "Concentration", normalization_type = "RV")
  )
  expect_true("duplicates were found, averaging values" %in% warns)
  pre_df <- data.table::data.table(Concentration = .dup_concs, x = .dup_x_avg,
                                   normalization_type = "RV")
  pre <- suppressWarnings(fit_curves(pre_df, series_identifiers = "Concentration",
                                     normalization_type = "RV"))
  expect_equal(got, pre)
  expect_equal(got$x_max, 0.105)

  # GR with GR_0 = NA; e_0 = 0.8 would give another cap limit if it were used for GR
  warns <- capture_warnings(
    got <- fit_curves(.unbal, series_identifiers = "Concentration", e_0 = 0.8,
                      GR_0 = NA, cap = 0.2, normalization_type = "GR")
  )
  expect_true("duplicates were found, averaging values" %in% warns)
  pre <- suppressWarnings(fit_curves(.unbal_hand, series_identifiers = "Concentration",
                                     e_0 = 0.8, GR_0 = NA, cap = 0.2,
                                     normalization_type = "GR"))
  expect_equal(got, pre)
  expect_identical(rownames(got), "GR_gDR")
  expect_equal(got$x_max, -0.28)
  expect_equal(got$x_sd_avg, mean(.unbal_hand$x_std))
})


test_that("the fit rejects logged concentrations", {
  df_resp2 <- data.table::copy(df_resp)[normalization_types == "RV"]
  df_resp2$normalization_type <- "RV"
  df_resp2$Concentration <- log10(df_resp2$Concentration)
  expect_error(fit_drug_response_metrics(df_resp2), "negative concentrations")
})


test_that("NA values are handled correctly", {
  df_resp_NA <- data.table::copy(df_resp)
  df_resp_NA[, "x"] <- NA
  df_result_NA <- .fit_per_type(df_resp_NA)
  expect_true(all(df_result_NA$fit_type == "DRCTooFewPointsToFit"))
  expect_true(all(is.na(df_result_NA$xc50)))
})


test_that("appropriate fit type is assigned for various use cases", {
  set.seed(1112020) # For reproducibility.

  # Test a 3P fit.
  ## Note that this should correspond to a cytotoxic response.
  df_result <- .fit_per_type(df_resp)
  expect_equal(round(df_result[, names(params), with = FALSE], 4), expected, tolerance = 1e-5)

  obs_fit <- unname(unlist(unique(df_result[, "fit_type"])))
  expect_equal(obs_fit, "DRC3pHillFitModelFixS0")
  expect_equal(dim(df_result), expected_dims)

  # Test a 4P fit (without the x_0 value).
  df_result <- .fit_per_type(df_resp, e_0 = NA, GR_0 = NA)
  expect_equal(round(df_result[, names(params), with = FALSE], 4), expected, tolerance = 1e-5)
  obs_fit <- unname(unlist(unique(df_result[, "fit_type"])))
  expect_equal(obs_fit, "DRC4pHillFitModel")
  expect_equal(dim(df_result), expected_dims)

  # Test for constant fit: the curve is flat at the mean, x_0 included.
  df_resp4 <- data.table::copy(df_resp)
  df_resp4[, "x"] <- 0.5
  df_result <- .fit_per_type(df_resp4)
  obs_fit <- unname(unlist(unique(df_result[, "fit_type"])))
  expect_equal(obs_fit, "DRCConstantFitResult")
  expect_equal(unname(unlist(df_result[1, c("x_0", "x_inf", "x_mean")])), rep(0.5, 3))
  expect_equal(unname(unlist(df_result[1, c("x_AOC", "x_AOC_range")])), rep(0.5, 2))
  expect_equal(dim(df_result), expected_dims)

  ## Test for all values below 0.5.
  df_resp5 <- data.table::copy(df_resp)

  # Scale all readouts.
  max_rv <- max(df_resp[df_resp$normalization_types == "RV", "x"])
  min_rv <- min(df_resp[df_resp$normalization_types == "RV", "x"])

  max_gr <- max(df_resp[df_resp$normalization_types == "GR", "x"])
  min_gr <- min(df_resp[df_resp$normalization_types == "GR", "x"])

  df_resp5[df_resp5$normalization_types == "RV", "x"] <-
    (df_resp[df_resp$normalization_types == "RV", "x"] / (max_rv - min_rv)) *
    ((max_rv - min_rv) / 2)
  df_resp5[df_resp5$normalization_types == "GR", "x"] <-
    (df_resp[df_resp$normalization_types == "GR", "x"] / (max_gr - min_gr)) *
    ((max_gr - min_gr) / 2)
  df_result5 <- .fit_per_type(df_resp5)
  expect_equal(unname(unlist(df_result5[, c("x_inf")])), c(0, -1))
  obs_fit <- unname(unlist(unique(df_result5[, "fit_type"])))
  expect_equal(obs_fit, "DRC3pHillFitModelFixS0")

  # Test for all values above 0.5.
  ## Note that this corresponds to partial growth inhibition.
  df_result6 <- .fit_per_type(df_resp_above)
  expect_equal(unname(unlist(df_result6[, c("x_inf")])), c(0.5, 0.5), tolerance = 1e-5)
  expect_true(all(df_result6[, c("xc50")] > 500))
  obs_fit <- unname(unlist(unique(df_result6[, "fit_type"])))
  expect_equal(obs_fit, "DRC3pHillFitModelFixS0")

  # Test for a pushed constant fit by adding noise.
  df_resp7 <- data.table::copy(df_resp_above)
  noise <- sample(seq(-1, 1, 0.1), NROW(df_resp7) / 2)
  emax <- 0.8
  df_resp7[df_resp7$normalization_types == "RV", "x"] <-
    pmin(unname(unlist(df_resp7[df_resp7$normalization_types == "RV", "x"])) + noise, emax)
  df_resp7[df_resp7$normalization_types == "GR", "x"] <-
    pmin(unname(unlist(df_resp7[df_resp7$normalization_types == "GR", "x"])) + noise, emax)

  df_result7 <- .fit_per_type(df_resp7, force_fit = FALSE)
  expect_equal(unname(unlist(unique(df_result7[, "fit_type"]))), "DRCConstantFitResult")
  expect_equal(unique(unname(unlist(df_result7[, c("x_mean", "x_inf", "x_0")]))),
    0.70781, tolerance = 1e-5)

  # Test that force argument overrides as expected.
  df_result8 <- .fit_per_type(df_resp7, force_fit = TRUE)
  expect_equal(unname(unlist(unique(df_result8[, "fit_type"]))), "DRC3pHillFitModelFixS0")

  # Test that pcutoff argument works as expected.
  df_result9 <- .fit_per_type(df_resp7, force_fit = FALSE, pcutoff = 1)
  expect_equal(unname(unlist(df_result9[, "fit_type"])), c("DRC3pHillFitModelFixS0", "DRCConstantFitResult"))
  df_result10 <- .fit_per_type(df_resp7, force_fit = FALSE, pcutoff = 1.01) # Essentially 'force = TRUE'.
  expect_equal(unname(unlist(unique(df_result10[, "fit_type"]))), "DRC3pHillFitModelFixS0")

  # Test for GR values from 0-1.
  ## Note that this correspond to a fully cytostatic response (no growth).
  df_resp11 <- data.table::copy(df_resp)
  df_resp11[df_resp11$normalization_types == "GR", "x"] <-
    df_resp11[df_resp11$normalization_types == "RV", "x"]

  df_result11 <- .fit_per_type(df_resp11)
  expect_equal(unname(unlist(unique(df_result11[, "x_inf"]))), c(0.1, 0.1), tolerance = 1e-5)

  # Test for too few points.
  df_result <- .fit_per_type(df_resp[c(3:5, 12:14), ], n_point_cutoff = 4)
  obs_fit <- unique(unlist(df_result[, "fit_type"]))
  expect_equal(obs_fit, "DRCTooFewPointsToFit")
  expect_equal(dim(df_result), expected_dims)
})


test_that("one normalization type can be fitted alone", {
  GR_df_result <- .fit_per_type(df_resp, normalization_type = "GR")
  expect_equal(rownames(GR_df_result), "GR_gDR")
  expect_equal(round(GR_df_result[, names(params), with = FALSE], 4), expected[2, ], tolerance = 1e-5)

  RV_df_result <- .fit_per_type(df_resp, normalization_type = "RV")
  expect_equal(rownames(RV_df_result), "RV_gDR")
  expect_equal(round(RV_df_result[, names(params), with = FALSE], 4), expected[1, ], tolerance = 1e-5)
})


test_that("predict_efficacy_from_conc works as expected", {
  c <- 1
  Vinf <- 0.1
  V0 <- 1
  h <- 2
  EC50 <- 0.5

  # Non - numeric values cause an error.
  expect_error(
    predict_efficacy_from_conc(
      c = "non-numeric_entry",
      x_inf = Vinf,
      x_0 = V0,
      ec50 = EC50,
      h = h
    )
  )

  # Normal fit.
  v <- predict_efficacy_from_conc(
    c = c,
    x_inf = Vinf,
    x_0 = V0,
    ec50 = EC50,
    h = h
  )
  expect_equal(v, 0.28)

  # Flat fit.
  EC50 <- 0
  v <- predict_efficacy_from_conc(
    c = c,
    x_inf = Vinf,
    x_0 = V0,
    ec50 = EC50,
    h = h
  )
  expect_equal(v, Vinf)

  # Multiple concentrations.
  conc <- c(1, 1.5)
  obs <- predict_conc_from_efficacy(conc, Vinf, V0, EC50, h)
  expect_equal(length(obs), length(conc))

})


test_that("predict_conc_from_efficacy works as expected", {
  c <- 1
  Vinf <- 0.1
  V0 <- 1
  h <- 2
  EC50 <- 0.5

  efficacy <- predict_efficacy_from_conc(c, Vinf, V0, EC50, h)

  # Normal in-range.
  expect_equal(predict_conc_from_efficacy(efficacy, Vinf, V0, EC50, h), c)

  # Edge case: efficacy > x_0.
  V0 <- 0.8
  efficacy <- 0.9
  expect_equal(predict_conc_from_efficacy(efficacy, Vinf, V0, EC50, h), 0)

  # Edge case: efficacy < x_inf.
  V0 <- 1
  efficacy <- 0.05
  expect_equal(predict_conc_from_efficacy(efficacy, Vinf, V0, EC50, h), Inf)

  # Multiple efficacies.
  efficacy <- c(0.05, 0.15)
  obs <- predict_conc_from_efficacy(efficacy, Vinf, V0, EC50, h)
  expect_equal(length(obs), length(efficacy))
  expect_equal(obs[1], Inf)
})


###################
# Helper functions
###################

test_that(".setup_metric_output works as expected", {
  obs <- .setup_metric_output()
  expect_true(is.list(obs))
  expect_equal(length(obs), 16)
})


test_that(".estimate_xc50 works as expected", {
  expect_equal(.estimate_xc50(c(NA, NA, NA, NA)), NA)
  expect_equal(.estimate_xc50(c(0.6, 0.7, 0.8, 0.9)), Inf)
  expect_equal(.estimate_xc50(c(0.1, 0.2, 0.3, 0.4)), -Inf)
  expect_equal(.estimate_xc50(c(0.1, 0.2, 0.6, 0.7)), NA)
})


test_that(".set_mean_params works as expected", {
  out <- list()

  # Above 0.5.
  v <- 0.6
  above <- .set_mean_params(out, mean_norm_value = v)
  expect_true(all(c(above$x_0, above$x_inf, above$x_mean) == v))
  expect_true(all(c(above$x_AOC, above$x_AOC_range) == (1 - v)))
  expect_equal(above$xc50, Inf)

  # Below 0.5.
  v <- 0.4
  below <- .set_mean_params(out, mean_norm_value = v)
  expect_true(all(c(below$x_0, below$x_inf, below$x_mean) == v))
  expect_equal(below$xc50, -Inf)

  v <- seq(3)
  expect_error(.set_mean_params(out, mean_norm_value = v))
})


test_that("set_constant_fit_params works as expected", {
  x_0 <- NA
  na <- list(x_0 = x_0)
  na <- set_constant_fit_params(na, mean_norm_value = 0.6)

  expect_equal(na$ec50, 0)
  expect_equal(na$r2, 0)
  expect_equal(na$h, 0.0001)
  expect_equal(na$fit_type, "DRCConstantFitResult")
  expect_true(all(c(na$x_0, na$x_inf, na$x_mean) == 0.6))
  expect_true(all(c(na$x_AOC, na$x_AOC_range) == (1 - 0.6)))
  expect_equal(na$xc50, Inf)

  x_0 <- 1
  out <- list(x_0 = x_0)
  one <- set_constant_fit_params(out, mean_norm_value = 0.6)

  expect_equal(one$ec50, 0)
  expect_equal(na$r2, 0)
  expect_equal(one$h, 0.0001)
  expect_equal(one$fit_type, "DRCConstantFitResult")
  expect_true(all(c(one$x_0, one$x_inf, one$x_mean) == 0.6))
  expect_true(all(c(one$x_AOC, one$x_AOC_range) == (1 - 0.6)))
  expect_equal(one$xc50, Inf)
})

test_that(".set_invalid_fit_params works as expected", {
  out <- list()

  # All NA.
  obs_na <- .set_invalid_fit_params(out, norm_values = rep(NA, 6))
  expect_equal(obs_na$xc50, NA)

  # > 0.5.
  obs_high <- .set_invalid_fit_params(out, norm_values = rep(0.7, 6))
  expect_equal(obs_high$xc50, Inf)

  # < 0.5.
  obs_low <- .set_invalid_fit_params(out, norm_values = rep(0.3, 6))
  expect_equal(obs_low$xc50, -Inf)

  # Mixed.
  obs_mixed <- .set_invalid_fit_params(out, norm_values = rep(c(0.3, 0.7), 3))
  expect_equal(obs_mixed$xc50, NA)
  expect_equal(obs_mixed$r2, NA)
})

###############
# Calculations
###############

test_that("cap_xc50 works as expected", {
  expect_error(cap_xc50(xc50 = c(1, 2), max_conc = c(10, 10), capping_fold = 5))

  expect_equal(cap_xc50(xc50 = 26, max_conc = 5, capping_fold = 5), Inf)
  expect_equal(cap_xc50(xc50 = 1e-6, max_conc = 5, capping_fold = 5), -Inf)
  expect_equal(cap_xc50(xc50 = 1, max_conc = 5, capping_fold = 5), 1)
})

test_that("predict_efficacy_from_conc works as expected", {
  # params
  h <- 2
  x_inf <- 0.1
  x_0 <- 1
  ec50 <- 0.5
  conc <- c(0, 10 ^ (seq(-3, 1, 0.5)))

  out <- predict_efficacy_from_conc(conc, x_inf, x_0, ec50, h)

  res <- c(x_0,
           vapply(conc[2:NROW(conc)],
                  function(c) x_inf + (x_0 - x_inf) / (1 + (c / ec50) ^ h), numeric(1)))

  expect_equal(out, res)
})


test_that("predict_smooth_from_combo works as expected", {
  metrics <- data.table::data.table(
    dilution_drug = c("drug_1", "drug_1", "drug_2", "drug_2", "codilution"),
    cotrt_value = c(0, 10, 0, 1, NA),
    ratio = c(NA, NA, NA, NA, 10),
    ec50 = c(1, 1.5, 5, 6, 10),
    h = c(2, 2, 2, 2, 2),
    x_inf = c(0.1, 0.2, 0.1, 0.3, 0.15),
    x_0 = c(1, 1, 1, 1, 1)
  )

  on_grid_pred <- predict_smooth_from_combo(conc_1 = 1, conc_2 = 10, metrics_merged = metrics)

  c1_ongrid <- 0.2 + (1 - 0.2) / (1 + (1 / 1.5)^2)
  c2_ongrid <- 0.3 + (1 - 0.3) / (1 + (10 / 6)^2)
  c3_ongrid <- 0.15 + (1 - 0.15) / (1 + ((1 + 10) / 10)^2)
  expected_val_ongrid <- mean(c(c1_ongrid, c2_ongrid, c3_ongrid))
  expect_equal(on_grid_pred, expected_val_ongrid, tolerance = 1e-4)

  expect_message(
    snapped_pred <- predict_smooth_from_combo(conc_1 = 1.1, conc_2 = 9.8, metrics_merged = metrics),
    "Using models for nearest concentrations"
  )

  c1_snapped <- 0.2 + (1 - 0.2) / (1 + (1.1 / 1.5)^2) # Use model for cotrt=10, predict at conc=1.1
  c2_snapped <- 0.3 + (1 - 0.3) / (1 + (9.8 / 6)^2)   # Use model for cotrt=1, predict at conc=9.8
  c3_snapped <- 0.15 + (1 - 0.15) / (1 + ((1.1 + 9.8) / 10)^2) # Use codilution model, predict at sum=10.9
  expected_val_snapped <- mean(c(c1_snapped, c2_snapped, c3_snapped))
  expect_equal(snapped_pred, expected_val_snapped, tolerance = 1e-4)

  # several co-dilution fits: only the one with the ratio of the snapped point is used
  diagonals <- data.table::data.table(
    dilution_drug = "codilution", cotrt_value = NA, ratio = c(0.1, 1, 10),
    ec50 = c(0.5, 2, 10), h = 2, x_inf = c(0.05, 0.25, 0.15), x_0 = 1
  )
  several <- rbind(metrics[dilution_drug != "codilution"], diagonals)
  expect_equal(predict_smooth_from_combo(conc_1 = 1, conc_2 = 10, metrics_merged = several),
               expected_val_ongrid, tolerance = 1e-4)
  # no fit for that ratio: the mean of the two single-drug curves
  no_match <- rbind(metrics[dilution_drug != "codilution"], diagonals[ratio != 10])
  expect_equal(predict_smooth_from_combo(conc_1 = 1, conc_2 = 10, metrics_merged = no_match),
               mean(c(c1_ongrid, c2_ongrid)), tolerance = 1e-4)

  bad_metrics <- metrics[, -c("ec50")]
  expect_error(
    predict_smooth_from_combo(conc_1 = 1, conc_2 = 10, metrics_merged = bad_metrics),
    "Names must include the element"
  )
})

test_that(".snap_conc_to_model works as expected", {
  available <- c(0.1, 0.3, 1, 3, 10)

  # Snaps to the closest value on a log scale.
  expect_equal(.snap_conc_to_model(user_conc = 1.1, available_concs = available), 1)
  expect_equal(.snap_conc_to_model(user_conc = 0.2, available_concs = available), 0.3)
  expect_equal(.snap_conc_to_model(user_conc = 0.1, available_concs = available), 0.1)

  # Snaps to min/max when outside the range.
  expect_equal(.snap_conc_to_model(user_conc = 0.01, available_concs = available), 0.1)
  expect_equal(.snap_conc_to_model(user_conc = 100, available_concs = available), 10)

  # Handles empty input.
  expect_true(is.na(.snap_conc_to_model(user_conc = 1, available_concs = numeric(0))))

  expect_error(
    .snap_conc_to_model(user_conc = c(1, 2), available_concs = available),
    "Assertion on 'user_conc' failed: Must have length 1."
  )
  expect_error(
    .snap_conc_to_model(user_conc = "a", available_concs = available),
    "Assertion on 'user_conc' failed: Must be of type 'number'"
  )
  expect_error(
    .snap_conc_to_model(user_conc = 1, available_concs = c("a", "b")),
    "Assertion on 'available_concs' failed: Must be of type 'numeric'"
  )
})

test_that("fitting does not change the global na.action option", {
  # drc >= 4.0-0 records its na.action argument in the global option exactly as
  # written and never restores it. Passing stats::na.omit therefore left the option
  # set to "stats::na.omit", and every later stats::lm() in the session died in
  # model.frame() on could not find function "stats::na.omit" - which is how the
  # time-course growth-rate code broke while the fits themselves looked fine.
  #
  # A deliberately non-default value: it catches both the qualified name and any
  # clobbering of a caller's own setting. Note this can only fail where drc is
  # 4.0-0 or newer; on drc 3.0.1 nothing touches the option either way.
  withr::local_options(na.action = "na.exclude")

  .fit_per_type(df_resp, normalization_type = "RV")

  expect_identical(getOption("na.action"), "na.exclude")
  lm_fit <- stats::lm(y ~ x, data = data.frame(x = seq_len(5), y = c(1.1, 2, 3.2, 3.9, 5.1)))
  expect_length(stats::coef(lm_fit), 2L)
})
