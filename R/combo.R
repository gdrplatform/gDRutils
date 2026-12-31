#' convert combo assays from SummarizedExperiments to the list of data.tables
#'
#' @param se \code{SummarizedExperiment} object with dose-response data
#' @param c_assays charvec of combo assays to be used
#' @param normalization_type charvec of normalization_types expected in the data
#' @param prettify boolean flag indicating whether or not to prettify the colnames of the returned data
#' @keywords combination_data
#'
#' @author Arkadiusz Gładki \email{arkadiusz.gladki@@contractors.roche.com}
#'
#' @return list of data.table(s) with combo data
#'
#' @examples
#' mae <- get_synthetic_data("finalMAE_combo_matrix_small.qs2")
#' convert_combo_data_to_dt(mae[[1]])
#'
#' @export
convert_combo_data_to_dt <-
  function(se,
           c_assays = get_combo_assay_names(),
           normalization_type = get_experiment_normalizations("combination"),
           prettify = TRUE) {

    checkmate::assert_class(se, "SummarizedExperiment")
    checkmate::assert_character(normalization_type)
    assert_choices(c_assays, get_combo_assay_names())
    checkmate::assert_flag(prettify)

    ntype_name <- prettify_flat_metrics("normalization_type", human_readable = FALSE)

    my_l <-
      lapply(names(c_assays), function(x) {
        dt <- convert_se_assay_to_dt(se, c_assays[[x]])
        # TODO: let's discuss how to handle names in isobologram assay (pos_x, iso_level)
        if (prettify) {
          colnames(dt) <-
            prettify_flat_metrics(colnames(dt), human_readable = TRUE)
        }
        dt
      })

    # TODO: discuss what should be returned: assay_name or maybe assay_type?
    names(my_l) <- as.character(c_assays)
    my_l
  }


DATA_COMBO_INFO_TBL <- data.table::data.table(
  name = c("hsa_score", "bliss_score", "CIScore_50", "CIScore_80",
           "smooth", "hsa_excess", "bliss_excess"),
  pname = c("HSA Score", "Bliss Score", "log2(CI) @ GR/IC50", "log2(CI) @ GR/IC80",
            "MX full", "HSA excess", "Bliss excess"),
  type = c("scores", "scores", "scores", "scores",
           "excess", "excess", "excess")
)

#' get names of combo score fields
#'
#' @keywords combination_data
#' @return  charvec
#'
#' @export
#'
#' @examples
#' get_combo_score_assay_names()
#'
get_combo_score_field_names <- function() {
  dt <- DATA_COMBO_INFO_TBL[type == "scores", c("name", "pname"), with = FALSE]
  stats::setNames(dt$pname, dt$name)
}

#' get names of combo excess fields
#'
#' @keywords combination_data
#' @return charvec
#'
#' @export
#'
#' @examples
#' get_combo_excess_field_names()
#'
get_combo_excess_field_names <- function() {
  dt <- DATA_COMBO_INFO_TBL[type == "excess", c("name", "pname"), with = FALSE]
  stats::setNames(dt$pname, dt$name)
}


#' get combo assay names based on the field name
#'
#'
#' @param field String containing name of the field for which the assay name should be returned
#' @keywords combination_data
#' @return charvec
#'
#' @export
#'
#' @examples
#' convert_combo_field_to_assay("hsa_score")
#'
convert_combo_field_to_assay <- function(field) {
  checkmate::assert_string(field)
  DATA_COMBO_INFO_TBL[name == field, ][["type"]]
}


#' Define matrix grid positions
#'
#' @param conc1 drug_1 concentration
#' @param conc2 drug_2 concentration
#'
#' @details
#' \code{drug_1} is diluted along the rows as the y-axis and
#' \code{drug_2} is diluted along the columns and will be the x-axis.
#'
#' @keywords combination_data
#' @return list with axis grid positions
#'
#' @examples
#' cl_name <- "cellline_BC"
#' drug1_name <- "drug_001"
#' drug2_name <- "drug_026"
#'
#' se <- get_synthetic_data("combo_matrix_small")[["combination"]]
#' dt_average <- convert_se_assay_to_dt(se, "Averaged")[normalization_type == "GR"]
#'
#' ls_axes <- define_matrix_grid_positions(
#'    dt_average[["Concentration"]], dt_average[["Concentration_2"]])
#'
#' @export
define_matrix_grid_positions <- function(conc1, conc2) {
  checkmate::assert_numeric(conc1)
  checkmate::assert_numeric(conc2)

  .generate_gap_for_single_agent <- function(x) {
    if (NROW(x) == 1) {
      x
    } else if (NROW(x) > 2) {
    2 * x[2] - x[3] - log10(1.5)
    } else {
      x[2] - 0.5 # diff(log10(c(0, 10^(seq(-3, 1, 0.5))))) # nolint
    }
  }

  conc_1 <- sort(unique(round_concentration(conc1)))
  pos_y <- log10conc_1 <- log10(conc_1)
  pos_y[1] <- .generate_gap_for_single_agent(log10conc_1)
  axis_1 <- data.table::data.table(conc_1 = conc_1,
                                   log10conc_1 = log10conc_1,
                                   pos_y = pos_y,
                                   marks_y = sprintf("%.2g", conc_1)
  )

  conc_2 <- sort(unique(round_concentration(conc2)))
  pos_x <- log10conc_2 <- log10(conc_2)
  pos_x[1] <- .generate_gap_for_single_agent(log10conc_2)
  axis_2 <- data.table::data.table(conc_2 = conc_2,
                                   log10conc_2 = log10conc_2,
                                   pos_x = pos_x,
                                   marks_x = sprintf("%.2g", conc_2)
  )

  list(axis_1 = axis_1, axis_2 = axis_2)
}

#' Round concentration to ndigit significant digits
#'
#' @param x value to be rounded.
#' @param ndigit number of significant digits (default = 4).
#'
#' @examples
#' round_concentration(x = c(0.00175,0.00324,0.0091), ndigit = 1)
#'
#' @return rounded x
#' @keywords combination_data
#' @export
round_concentration <- function(x, ndigit = 3) {
  checkmate::assert_numeric(x)
  checkmate::assert_integerish(ndigit)

  round(10 ^ (round(log10(x), ndigit)), ndigit - 1 - floor(log10(x)))
}

#' Get the layout of the drug pairs of combination data
#'
#' Labels each drug pair and cell line by the concentrations of the wells that have both drugs:
#' \itemize{
#'   \item \code{"codilution"}: the wells lie on at most \code{max_ratios} dose ratios;
#'   \item \code{"cotreatment"}: one drug has at most \code{max_fixed} concentrations
#'     while the other is diluted;
#'   \item \code{"matrix"}: both drugs have more than \code{max_fixed} concentrations.
#' }
#' The co-dilution rule is checked first. A pair where both drugs have at most \code{max_fixed}
#' concentrations, such as a 3 x 3 grid, is a co-treatment; its fixed drug is drug 2 unless
#' drug 1 has fewer concentrations.
#'
#' Pairs are told apart by the drug and cell line names and, where the table has them, by their
#' identifiers, so two drugs with the same name are not pooled. Dose ratios are rounded as in the
#' co-dilution fits (\code{round_concentration(ratio, ndigit = 1)}), so near-equal ratios of one
#' design count as one.
#'
#' @param dt data.table with the concentrations of both drugs, for example the \code{Averaged}
#'   assay of a combination experiment converted with \code{\link{convert_se_assay_to_dt}}
#' @param max_ratios integer, the largest number of dose ratios of a co-dilution
#' @param max_fixed integer, the largest number of concentrations of the fixed drug of a
#'   co-treatment; the default of 3 is one less than the 4 concentrations needed to fit a curve,
#'   so a drug with 3 or fewer concentrations has no curve of its own
#' @param additional_group_cols character vector with other columns that define a series,
#'   for example the duration
#'
#' @return data.table with one row per drug pair and cell line (and \code{additional_group_cols})
#'   and the columns:
#' \itemize{
#'   \item \code{combo_layout}: \code{"matrix"}, \code{"cotreatment"} or \code{"codilution"};
#'   \item \code{fixed_drug}: \code{"drug_1"} or \code{"drug_2"}, the drug at fixed
#'     concentrations of a co-treatment, \code{NA} otherwise;
#'   \item \code{n_conc_1}, \code{n_conc_2}: number of concentrations of each drug in the
#'     wells with both drugs;
#'   \item \code{n_ratios}: number of dose ratios;
#'   \item \code{grid_fill}: share of the \code{n_conc_1} x \code{n_conc_2} grid that has a well.
#' }
#' Drug pairs without a well with both drugs are not returned.
#'
#' @examples
#' se <- get_synthetic_data("combo_matrix_small")[["combination"]]
#' get_combo_layout(convert_se_assay_to_dt(se, "Averaged"))
#'
#' @keywords combination_data
#' @export
get_combo_layout <- function(dt,
                             max_ratios = 2L,
                             max_fixed = 3L,
                             additional_group_cols = NULL) {
  checkmate::assert_data_table(dt)
  checkmate::assert_int(max_ratios, lower = 1)
  checkmate::assert_int(max_fixed, lower = 1)
  checkmate::assert_character(additional_group_cols, any.missing = FALSE, null.ok = TRUE)

  conc <- get_env_identifiers("concentration")
  conc_2 <- get_env_identifiers("concentration2")
  name_cols <- as.character(get_env_identifiers(c("drug_name", "drug_name2", "cellline_name"), simplify = FALSE))
  id_cols <- as.character(get_env_identifiers(c("drug", "drug2", "cellline"), simplify = FALSE))
  checkmate::assert_names(names(dt), must.include = c(name_cols, additional_group_cols, conc, conc_2))
  group_cols <- c(name_cols, intersect(id_cols, names(dt)), additional_group_cols)

  # the wells with both drugs, one row per pair of concentrations
  keep <- dt[[conc]] > 0 & dt[[conc_2]] > 0
  both <- dt[keep, c(group_cols, conc, conc_2), with = FALSE]
  data.table::set(both, j = "conc_1_r", value = round_concentration(both[[conc]]))
  data.table::set(both, j = "conc_2_r", value = round_concentration(both[[conc_2]]))
  both <- unique(both[, c(group_cols, "conc_1_r", "conc_2_r"), with = FALSE])

  out <- both[, list(n_conc_1 = data.table::uniqueN(conc_1_r),
                     n_conc_2 = data.table::uniqueN(conc_2_r),
                     n_ratios = data.table::uniqueN(round_concentration(conc_2_r / conc_1_r, ndigit = 1)),
                     n_wells = .N),
              by = group_cols]
  out[, grid_fill := n_wells / (n_conc_1 * n_conc_2)]
  out[, combo_layout := data.table::fifelse(
    n_ratios <= max_ratios,
    "codilution",
    data.table::fifelse(pmin(n_conc_1, n_conc_2) <= max_fixed, "cotreatment", "matrix"))]
  out[, fixed_drug := data.table::fifelse(
    combo_layout == "cotreatment",
    data.table::fifelse(n_conc_2 <= n_conc_1, "drug_2", "drug_1"),
    NA_character_)]
  out[, n_wells := NULL]
  data.table::setcolorder(out, c(group_cols, "combo_layout", "fixed_drug", "n_conc_1", "n_conc_2",
                                 "n_ratios", "grid_fill"))
  out[]
}
