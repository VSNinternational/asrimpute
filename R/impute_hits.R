#' Compare imputed matrix against reference matrix
#'
#' This function compares the values imputed in a matrix against its reference
#' values in the original matrix. It returns the positions of missing values
#' (\code{NA}), their original values and imputed values and checks
#' if the imputation was correct.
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
#' @param names If \code{TRUE}, the \code{row} and \code{col} columns are
#' replaced by the corresponding \code{rownames(M.ref)} and
#' \code{colnames(M.ref)} (default = \code{FALSE}).
#'
#' @return A \code{data.table} with one row per missing position, containing
#' the columns \code{row}, \code{col}, \code{original_value} (from \code{M.ref}),
#' \code{imputed_value} (from \code{M.imp}) and \code{hit} (1 when the
#' imputation matches the reference, 0 otherwise, including values left
#' unimputed; \code{NA} when the reference value itself is missing, as there
#' is no truth to compare against).
#'
#' @keywords internal
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M.ref <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M.miss <- delete.random(M = M.ref, p.miss = 0.1)
#' M.imp <- impute.naive(M.miss, method = "mean")
#' ASRimpute:::impute.hits(M.ref, M.miss, M.imp, names = TRUE)
impute.hits <- function(
    M.ref = NULL,
    M.miss = NULL,
    M.imp = NULL,
    names = FALSE) {
  status_update(5L, "Preparing to assess imputation matches")
  .argument_class(M.ref, .class = c("matrix", "array"))
  .argument_class(M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(M.imp, .class = c("matrix", "array", "imputed"))
  check_flag(names, "names")
  if (!identical(dimnames(M.ref), dimnames(M.miss)) ||
    !identical(dimnames(M.ref), dimnames(M.imp))) {
    stop("The row/colnames of the provided matrices must be identical.")
  }
  status_update(15L, "Assessing imputation matches")
  masked <- which(is.na(M.miss))
  output <- data.table(
    row = as.integer((masked - 1L) %% nrow(M.miss) + 1L),
    col = as.integer((masked - 1L) %/% nrow(M.miss) + 1L),
    original_value = M.ref[masked],
    imputed_value = M.imp[masked]
  )
  rm(masked)
  output[, hit := fifelse(
    is.na(original_value),
    NA_integer_,
    as.integer(!is.na(imputed_value) & original_value == imputed_value)
  )]
  if (names) {
    output[, row := rownames(M.ref)[row]]
    output[, col := colnames(M.ref)[col]]
  }
  status_update(95L, "Saving results")
  return(output)
}
