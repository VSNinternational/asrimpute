#' Imputation summaries of SNP matrices
#'
#' This function produces result imputation summaries of SNP matrices by
#' comparing the original input matrix against the matrix containing
#' NA values and the final matrix with imputed values.
#' It provides several summary statistics, including number and frequency
#' of NA values, number of imputation errors, a Jaccard-like similarity
#' measure, correlations, mean absolute error and a confusion
#' matrix for imputed values.
#'
#' All input \emph{M} matrices are of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names need to be assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (integers or decimal numbers).
#'
#' @param M.ref A matrix containing the complete reference data
#' (default = \code{NULL}).
#' @param M.miss A matrix containing the data with \code{NA} values that were
#' later imputed (default = \code{NULL}).
#' @param M.imp A matrix containing the data with imputed values by one of
#' the selected methods (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A list containing the following information and summary statistics:
#' \itemize{
#'   \item{\code{missingness}}: Summary of frequencies and proportions of \code{NA} values in
#'    each matrix.
#'   \item{\code{summary_imputed}}: Summary of allele frequencies between the reference and
#'    imputed matrices.
#'   \item{\code{jaccard}}: Jaccard-like similarity index between reference and imputed values
#'   (values closer to 1 indicate higher similarity).
#'   \item{\code{correlation}}: Pearson correlation between reference and imputed values.
#'   \item{\code{mae}}: Mean absolute error between reference and imputed values.
#'   \item{\code{confusion}}: Confusion matrix comparing reference against imputed matrices.
#'   \item{\code{p.confusion}}: Proportional confusion matrix, expressed as a proportion of
#'   the total for each column.
#' }
#'
#' @export impute.summary
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M.ref <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M.miss <- delete.random(M = M.ref, p.miss = 0.1)
#' M.imp <- impute.naive(M.miss, method = "mean") # or M.imp <- impute.beagle(M.miss)
#' mat <- impute.summary(M.ref = M.ref, M.miss = M.miss, M.imp = M.imp)
#' mat
#' # data.table:::print.data.table(mat$confusion)
impute.summary <- function(
    M.ref = NULL,
    M.miss = NULL,
    M.imp = NULL,
    message = TRUE) {
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to summarize imputation",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(.data = M.ref, .class = c("matrix", "array"))
  .argument_class(.data = M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(.data = M.imp, .class = c("matrix", "array", "imputed"))
  dimnames_match(M.ref, M.miss)
  dimnames_match(M.ref, M.imp)
  equality_matrix <- M.ref == M.imp
  len_of_m <- length(M.ref)
  ref_na_mask <- is.na(M.ref)
  imp_na_mask <- is.na(M.imp)
  n_na_ref <- sum(ref_na_mask)
  n_na_imputed <- sum(imp_na_mask)
  n_na_mask <- sum(is.na(M.miss))
  n_na_on_both <- sum(ref_na_mask | imp_na_mask)
  rm(ref_na_mask, imp_na_mask)
  n_hits <- sum(equality_matrix, na.rm = TRUE)
  f_na_ref <- n_na_ref / len_of_m
  f_na_mask <- n_na_mask / len_of_m
  f_na_imputed <- n_na_imputed / len_of_m
  n_misses <- len_of_m - n_hits
  n_misses_no_na <- n_misses - n_na_on_both
  f_misses <- n_misses_no_na / len_of_m
  if (message) {
    message("Matrix dimensions: ", nrow(M.ref), " x ", ncol(M.ref), " (", len_of_m, " elements)")
    message(
      "Missing in the reference matrix: ", n_na_ref,
      " (~", round(f_na_ref * 100, 3), "%)"
    )
    message(
      "Missing in the matrix with missings: ", n_na_mask, " (~",
      round(f_na_mask * 100, 3), "%)"
    )
    message(
      "Missing in the imputed matrix: ", n_na_imputed, " (~",
      round(f_na_imputed * 100, 3), "%)"
    )
    message(
      "Imputation misses (ignoring missings in reference): ", n_misses_no_na, " (~",
      round(f_misses * 100, 3), "%)\n"
    )
  }
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Estimating imputation metrics",
      category = "inProgress",
      verbose = verbose()
    )
  }
  matrix_summary_na <- matrix(
    c(
      len_of_m, len_of_m, len_of_m,
      n_na_ref, n_na_mask, n_na_imputed,
      f_na_ref, f_na_mask, f_na_imputed
    ),
    nrow = 3, byrow = FALSE
  )
  array_summary_na <- array(
    matrix_summary_na,
    dim = dim(matrix_summary_na),
    dimnames = list(
      matrix = c("M.ref", "M.miss", "M.imp"),
      metric = c("length", "n.miss", "p.miss")
    )
  )
  df_imputed <- impute.hits(M.ref, M.miss, M.imp)
  intersection <- sum(df_imputed$hit, na.rm = TRUE)
  union <- 2 * nrow(df_imputed) - intersection
  jaccard <- round(intersection / union, 4)
  mae <- with(
    df_imputed,
    abs(imputed_value - original_value) |> mean(na.rm = TRUE) |> round(4)
  )
  correlation <- with(
    df_imputed,
    cor(original_value, imputed_value, use = "complete.obs") |> round(4)
  )
  confusion_matrix <- df_imputed[, .N, by = .(original_value, imputed_value)]
  setnames(confusion_matrix, c("original_value", "imputed_value", "N"), c("reference", "imputed", "value"))
  setorder(confusion_matrix, reference, imputed)
  fconfusion_matrix <-
    confusion_matrix[, .(reference, value = value / sum(value)), by = imputed]
  setcolorder(fconfusion_matrix, c("reference", "imputed", "value"))
  setorder(fconfusion_matrix, reference, imputed)
  confusion_matrix <- structure(
    .Data = confusion_matrix,
    class = c("confusion", class(confusion_matrix))
  )
  fconfusion_matrix <- structure(
    .Data = fconfusion_matrix,
    class = c("confusion", class(fconfusion_matrix))
  )
  ori_table <- df_imputed[, .N / nrow(df_imputed), by = original_value]
  setorder(ori_table, original_value)
  imp_table <- df_imputed[, .N / nrow(df_imputed), by = imputed_value][
    CJ(imputed_value = c(unique(df_imputed$original_value), NA), unique = TRUE),
    on = "imputed_value",
  ]
  setorder(imp_table, imputed_value)
  array_summary_imputed <- array(c(ori_table$V1, imp_table$V1),
    dim = c(nrow(ori_table), 2),
    dimnames = list(state = ori_table$original_value, matrix = c("reference", "imputed"))
  ) |>
    round(4)
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  return(
    list(
      missingness = array_summary_na,
      summary_imputed = array_summary_imputed,
      jaccard = jaccard,
      correlation = correlation,
      mae = mae,
      confusion = confusion_matrix,
      p.confusion = fconfusion_matrix
    )
  )
}
