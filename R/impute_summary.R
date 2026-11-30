#' Imputation summaries of SNP matrices
#'
#' This function produces result imputation summaries of SNP matrices by
#' comparing the original input matrix against the matrix containing
#' NA values and the final matrix with imputed values.
#' It provides several summary statistics, including number and frequency
#' of NA values, concordance (overall and by genotype class), a Jaccard-like
#' similarity measure, correlations, per-marker \eqn{r^2} (overall and by
#' minor allele frequency), mean absolute error and a confusion matrix for
#' imputed values.
#'
#' All metrics are computed on the evaluable masked values: positions that
#' are \code{NA} in \code{M.miss} but known in \code{M.ref}. Positions
#' already missing in \code{M.ref} have no truth to compare against and are
#' excluded. Masked values left unimputed (\code{NA} in \code{M.imp}) count
#' as misses.
#'
#' All input \emph{M} matrices are of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names need to be assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (stored as integer or double values).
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
#'   \item{\code{summary_imputed}}: Frequencies of each genotype class among the
#'    evaluable masked values, in the reference and imputed matrices.
#'   \item{\code{concordance}}: Proportion of evaluable masked values imputed
#'   correctly (the main accuracy measure).
#'   \item{\code{concordance.class}}: Concordance by reference genotype class
#'   (\emph{e.g.}, how often a true heterozygote was imputed correctly).
#'   \item{\code{jaccard}}: Jaccard-like similarity index between reference and imputed values,
#'   \eqn{hits / (2N - hits)} (values closer to 1 indicate higher similarity).
#'   \item{\code{correlation}}: Pearson correlation between reference and imputed values,
#'   pooled over all evaluable values (inflated by allele frequency differences
#'   between markers; prefer \code{r2}).
#'   \item{\code{r2}}: Mean per-marker squared correlation between reference and
#'   imputed values. A marker imputed with a constant value (\emph{e.g.}, mean or
#'   mode imputation) gets \eqn{r^2 = 0}; markers with a constant reference over
#'   their masked values, or fewer than two masked values, are excluded.
#'   \item{\code{r2.maf}}: A data frame with, for each minor allele frequency bin
#'   (computed from \code{M.ref}), the number of markers with a defined
#'   \eqn{r^2}, their mean \eqn{r^2}, and the concordance.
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
  status_update(5L, "Preparing to summarize imputation")
  .argument_class(.data = M.ref, .class = c("matrix", "array"))
  .argument_class(.data = M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(.data = M.imp, .class = c("matrix", "array", "imputed"))
  check_flag(message, "message")
  dimnames_match(M.ref, M.miss)
  dimnames_match(M.ref, M.imp)
  summary_from_hits(impute.hits(M.ref, M.miss, M.imp), M.ref, M.miss, M.imp, message)
}
## Support functions.
#' Imputation summaries from \code{impute.hits} output
#'
#' @param hits A \code{data.table} returned by \code{impute.hits} (with
#' \code{names = FALSE}).
#' @param M.ref,M.miss,M.imp,message As in \code{\link{impute.summary}}.
#'
#' @return The list returned by \code{\link{impute.summary}}.
#' @keywords internal
summary_from_hits <- function(hits, M.ref, M.miss, M.imp, message) {
  len_of_m <- length(M.ref)
  n_na_ref <- sum(is.na(M.ref))
  n_na_imputed <- sum(is.na(M.imp))
  n_na_mask <- sum(is.na(M.miss))
  f_na_ref <- n_na_ref / len_of_m
  f_na_mask <- n_na_mask / len_of_m
  f_na_imputed <- n_na_imputed / len_of_m
  df_imputed <- hits[!is.na(original_value)]
  n_evaluated <- nrow(df_imputed)
  intersection <- sum(df_imputed$hit)
  n_misses <- n_evaluated - intersection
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
      "Imputation misses among ", n_evaluated, " evaluable masked values: ",
      n_misses, " (~", round(n_misses / n_evaluated * 100, 3), "%)\n"
    )
  }
  status_update(15L, "Estimating imputation metrics")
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
  concordance <- round(intersection / n_evaluated, 4)
  union <- 2 * n_evaluated - intersection
  jaccard <- round(intersection / union, 4)
  class_table <- df_imputed[, .(concordance = mean(hit)), keyby = original_value]
  concordance_class <- setNames(
    round(class_table$concordance, 4),
    class_table$original_value
  )
  mae <- with(
    df_imputed,
    abs(imputed_value - original_value) |> mean(na.rm = TRUE) |> round(4)
  )
  correlation <- with(
    df_imputed,
    cor(original_value, imputed_value, use = "complete.obs") |> round(4)
  )
  by_marker <- df_imputed[, .(
    r2 = marker_r2(original_value, imputed_value),
    hits = sum(hit),
    n = .N
  ), by = col]
  allele_freq <- colMeans(M.ref, na.rm = TRUE) / 2
  minor_freq <- pmin(allele_freq, 1 - allele_freq)
  by_marker[, maf.bin := cut(
    minor_freq[col],
    breaks = c(0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5),
    include.lowest = TRUE
  )]
  r2 <- round(mean(by_marker$r2, na.rm = TRUE), 4)
  r2_maf <- by_marker[, .(
    n.markers = sum(!is.na(r2)),
    r2 = round(mean(r2, na.rm = TRUE), 4),
    concordance = round(sum(hits) / sum(n), 4)
  ), keyby = maf.bin] |>
    as.data.frame()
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
  states <- sort(
    unique(c(df_imputed$original_value, df_imputed$imputed_value)),
    na.last = TRUE
  )
  ref_freq <- tabulate(match(df_imputed$original_value, states), length(states))
  imp_freq <- tabulate(match(df_imputed$imputed_value, states), length(states))
  array_summary_imputed <- array(
    c(ref_freq, imp_freq) / n_evaluated,
    dim = c(length(states), 2),
    dimnames = list(state = states, matrix = c("reference", "imputed"))
  ) |>
    round(4)
  status_update(95L, "Saving results")
  return(
    list(
      missingness = array_summary_na,
      summary_imputed = array_summary_imputed,
      concordance = concordance,
      concordance.class = concordance_class,
      jaccard = jaccard,
      correlation = correlation,
      r2 = r2,
      r2.maf = r2_maf,
      mae = mae,
      confusion = confusion_matrix,
      p.confusion = fconfusion_matrix
    )
  )
}
#' Squared correlation between reference and imputed values of one marker
#'
#' @param reference,imputed Numeric vectors of the masked values of a marker.
#'
#' @return \eqn{r^2}; \code{0} when the imputed values are constant but the
#' reference values vary; \code{NA} when the reference values are constant or
#' fewer than two pairs are available.
#' @keywords internal
marker_r2 <- function(reference, imputed) {
  keep <- !is.na(reference) & !is.na(imputed)
  reference <- reference[keep]
  imputed <- imputed[keep]
  if (length(reference) < 2 || stats::var(reference) == 0) {
    return(NA_real_)
  }
  if (stats::var(imputed) == 0) {
    return(0)
  }
  stats::cor(reference, imputed)^2
}
