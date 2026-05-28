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
#' 0, 1, 2, and \code{NA} (integers or decimal numbers).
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
#' imputation matches the reference, 0 otherwise).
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
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to assess imputation matches",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(M.ref, .class = c("matrix", "array"))
  .argument_class(M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(M.imp, .class = c("matrix", "array", "imputed"))
  .argument_class(.data = names, .class = "logical")
  if (!identical(dimnames(M.ref), dimnames(M.miss)) ||
    !identical(dimnames(M.ref), dimnames(M.imp))) {
    stop("The row/colnames of the provided matrices must be identical.")
  }
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Assessing imputation matches",
      category = "inProgress",
      verbose = verbose()
    )
  }
  missing_map <- which(is.na(M.miss) == TRUE, arr.ind = TRUE, useNames = FALSE)
  colnames(missing_map) <- c("row", "col")
  output <- data.table(NULL)
  output[, original_value := M.ref[missing_map]]
  output[, imputed_value := M.imp[missing_map]]
  output[, hit := ifelse(original_value == imputed_value, 1L, 0L)]
  output <- cbind(missing_map, output)
  rm(missing_map)
  if (names) {
    output[, row := rownames(M.ref)[row]]
    output[, col := colnames(M.ref)[col]]
  }
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  return(copy(output))
}
