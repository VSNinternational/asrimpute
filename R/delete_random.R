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
#' Two masking schemes are available with \code{by}:
#' \itemize{
#'   \item \code{"cell"}: individual values are masked completely at random
#'   across the whole matrix.
#'   \item \code{"panel"}: mimics genotyping some individuals with a
#'   lower-density panel. A random proportion \code{p.ind} of individuals is
#'   selected, and the same random set of markers is masked for all of them,
#'   so that about \code{p.miss} of the matrix is masked. Pre-existing missing
#'   values are not discounted in this scheme.
#' }
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (stored as integer or double values) (default = \code{NULL}).
#' @param p.miss A numeric value specifying the proportion of missing values to
#' introduce. Must be between 0 and 1 (default = \code{0.1}).
#' @param seed  An integer to be used as seed for reproducibility
#' (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#' @param by A character string with the masking scheme: \code{"cell"} or
#' \code{"panel"}, see Details (default = \code{"cell"}).
#' @param p.ind For \code{by = "panel"}, the proportion of individuals
#' genotyped with the lower-density panel; must be larger than \code{p.miss}
#' (default = \code{0.5}).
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
#' M_panel <- delete.random(M = M_reference, p.miss = 0.2, by = "panel", p.ind = 0.4)
delete.random <- function(
    M = NULL,
    p.miss = 0.1,
    seed = NULL,
    message = TRUE,
    by = c("cell", "panel"),
    p.ind = 0.5) {
  status_update(5L, "Preparing to replace values with NA")
  .argument_class(M, c("matrix", "array"))
  check_proportion(p.miss, "p.miss")
  .argument_class(seed, c("numeric", "integer", "NULL"))
  if (!is.null(seed)) check_whole(seed, "seed")
  check_flag(message, "message")
  by <- match.arg(by)
  if (by == "panel") {
    .argument_class(p.ind, c("numeric"))
    if (length(p.ind) != 1 || is.na(p.ind) || p.ind <= 0 || p.ind > 1) {
      stop("The argument 'p.ind' must be numeric and between 0 and 1.")
    }
    if (p.miss >= p.ind) {
      stop("For by = 'panel', 'p.miss' must be smaller than 'p.ind'.")
    }
  }
  status_update(15L, "Adding random NA to matrix")
  if (inspect()) cat("Memory address of M:", tracemem(M), "\n")
  number_of_values <- length(M)
  number_of_rows <- nrow(M)
  number_of_cols <- ncol(M)
  missing_on_original <- if (anyNA(M)) sum(is.na(M)) else 0
  na_f_init <- missing_on_original / number_of_values
  if (by == "cell") {
    new_f_NA <- p.miss - na_f_init
    if (new_f_NA <= 0) {
      stop("The proportion of missing values to be introduced is less than or equal to the
         proportion of missing values currently found on the original matrix.")
    }
    number_of_new_missing <- round(number_of_values * new_f_NA)
    if (missing_on_original == 0) {
      array_indices <- with_seed(seed, sample.int(number_of_values, number_of_new_missing))
    } else {
      available <- which(!is.na(M))
      array_indices <- with_seed(
        seed,
        available[sample.int(length(available), number_of_new_missing)]
      )
      rm(available)
    }
  } else {
    n_panel_ind <- max(1, round(p.ind * number_of_rows))
    n_panel_markers <- round(p.miss / p.ind * number_of_cols)
    if (n_panel_markers < 1) {
      stop("With these 'p.miss' and 'p.ind' no marker would be masked; increase 'p.miss'.")
    }
    array_indices <- with_seed(seed, as.matrix(expand.grid(
      row = sample(number_of_rows, n_panel_ind),
      col = sample(number_of_cols, n_panel_markers)
    )))
  }
  M <- local({
    M[array_indices] <- NA
    M
  })
  missing_on_new <- sum(is.na(M))
  if (by == "panel") {
    new_f_NA <- (missing_on_new - missing_on_original) / number_of_values
    p.miss <- missing_on_new / number_of_values
  }
  if (message) {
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
  status_update(95L, "Saving results")
  structure(
    .Data = M,
    class = c("delete.random", class(M))
  )
}
