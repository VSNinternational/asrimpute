#' Imputation of SNP marker data with mean or mode
#'
#' @description
#' Performs genotype imputation using simple (naive) methods. The user can
#' choose between imputing by the column mean or by the column mode.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (stored as integer or double values) (default = \code{NULL}).
#' @param method A character string specifying the imputation method.
#' Options are \code{"mean"} for mean imputation, or \code{"mode"} for mode
#' imputation (default = \code{"mean"}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A matrix with the same dimensions and encoding as `M`, with
#' missing values filled in. With \code{method = "mean"} the imputed values
#' are the column means rounded to the nearest integer; with
#' \code{method = "mode"} they are the most frequent value of each column.
#' Both keep the \code{0}/\code{1}/\code{2} encoding. Markers with no observed
#' values are left as \code{NA} (with a warning).
#'
#' @export
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M_NA <- delete.random(M = M_reference, p.miss = 0.1)
#' impute.naive(M_NA, method = "mean") |> head(c(10, 5))
#' impute.naive(M_NA, method = "mode") |> head(c(10, 5))
impute.naive <- function(
    M = NULL,
    method = c("mean", "mode"),
    message = TRUE) {
  status_update(5L, "Preparing for naive imputation")
  .argument_class(.data = M, .class = c("matrix", "array"))
  check_flag(message, "message")
  method <- match.arg(method)
  if (message) {
    n_na <- sum(is.na(M))
    message(
      "Imputation by ", method, " initiating: ", n_na,
      " missing values to impute."
    )
  }
  if (inspect()) cat("Memory address:", tracemem(M), "\n")
  status_update(15L, "Executing imputation")
  column_values <- switch(method,
    mean = column_means(M),
    mode = column_modes(M)
  )
  n_all_na <- sum(is.na(column_values))
  na_indices <- which(is.na(M))
  M[na_indices] <- column_values[(na_indices - 1L) %/% nrow(M) + 1L]
  if (inspect()) untracemem(M)
  ## TODO: write a small Rcpp implementation of this to check efficiency. Memory usage seems to be more relevant as speed is quite ok.
  if (n_all_na > 0) {
    warning(n_all_na, " marker(s) have no observed values and were left as NA.")
  }
  status_update(95L, "Saving results")
  structure(
    M,
    class = c("imputed", class(unclass(M)))
  )
}
## Support functions.
column_means <- function(M) {
  means <- colMeans(M, na.rm = TRUE) |> round()
  means[is.nan(means)] <- NA
  means
}
column_modes <- function(M) {
  counts <- cbind(
    colSums(M == 0, na.rm = TRUE),
    colSums(M == 1, na.rm = TRUE),
    colSums(M == 2, na.rm = TRUE)
  )
  if (any(rowSums(counts) != colSums(!is.na(M)))) {
    return(apply(M, 2, function(x) {
      if (all(is.na(x))) return(NA_real_)
      as.numeric(names(which.max(table(x, useNA = "no"))))
    }))
  }
  modes <- max.col(counts, ties.method = "first") - 1
  modes[rowSums(counts) == 0] <- NA
  modes
}
