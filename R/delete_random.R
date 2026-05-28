#' Creates missing values at random into a SNP matrix
#'
#' @description This function introduces missing (\code{NA}) values at random
#' into a given SNP matrix. The proportion of missing values can be specified.
#'
#' This function accepts SNP matrices with missing values, and the proportion
#' of missing is considered as part of the level desired. For example, if there
#' are already 3.5% missing values and the target is 10%, then only an
#' additional 6.5% are introduced.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (integers or decimal numbers) (default = \code{NULL}).
#' @param p.miss A numeric value specifying the proportion of missing values to
#' introduce. Must be between 0 and 1 (default = \code{0.1}).
#' @param seed  An integer to be used as seed for reproducibility
#' (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A matrix with the same dimensions as `M` but with approximately
#' \code{p.miss} of the entries replaced by \code{NA}.
#'
#' @seealso \code{\link{impute.naive}}, \code{\link{impute.beagle}},
#' \code{\link{test.impute}}
#'
#' @export
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M_NA <- delete.random(M = M_reference, p.miss = 0.2)
delete.random <- function(
    M = NULL,
    p.miss = 0.1,
    seed = NULL,
    message = TRUE) {
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to replace values with NA",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(M, c("matrix", "array"))
  .argument_class(p.miss, c("numeric"))
  if (length(p.miss) != 1 || p.miss <= 0 || p.miss >= 1) {
    stop("The argument 'p.miss' must be numeric and between 0 and 1.")
  }
  .argument_class(seed, c("numeric", "NULL"))
  .argument_class(message, c("logical"))
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Adding random NA to matrix",
      category = "inProgress",
      verbose = verbose()
    )
  }
  if (inspect()) cat("Memory address of M:", tracemem(M), "\n")
  missing_mask <- is.na(M)
  number_of_values <- length(M)
  number_of_rows <- nrow(M)
  number_of_cols <- ncol(M)
  missing_on_original <- sum(missing_mask)
  na_f_init <- missing_on_original / number_of_values
  new_f_NA <- p.miss - na_f_init
  if (new_f_NA <= 0) {
    stop("The proportion of missing values to be introduced is less than or equal to the
         proportion of missing values currently found on the original matrix.")
  }
  number_of_new_missing <- round(number_of_values * new_f_NA)
  array_indices <- which(!missing_mask, arr.ind = TRUE, useNames = FALSE)
  if (!is.null(seed)) set.seed(seed)
  array_indices <-
    array_indices[sample(seq_len(nrow(array_indices)), number_of_new_missing, replace = FALSE), , drop = FALSE]
  M <- local({
    M[array_indices] <- NA
    M
  })
  if (message) {
    missing_on_new <- sum(is.na(M))
    message(
      "Matrix dimensions: ", number_of_rows, " x ",
      number_of_cols, " (", number_of_values, " elements)"
    )
    message(
      "Missing in the input matrix: ", missing_on_original,
      " values (~ ", round(na_f_init * 100, 3), "%)"
    )
    message(
      "Missing that were added: ", sum(missing_on_new) - missing_on_original,
      " values (~ ", round(new_f_NA * 100, 3), "%)"
    )
    message(
      "Missing in the output matrix: ", sum(missing_on_new),
      " values (~ ", round(p.miss * 100, 3), "%)"
    )
  }
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  structure(
    .Data = M,
    class = c("delete.random", class(M))
  )
}
