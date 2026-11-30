#' Evaluate imputation misses/failures
#'
#' This function evaluates the imputation misses in a SNP matrix by comparing
#' their imputed values against reference values. It provides summaries for the
#' imputation misses by markers and by individuals, separately.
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
#'
#' @return A list of two \code{data.table}s, each filtered to rows where at
#' least one miss occurred and sorted by \code{f_miss} in descending order:
#' \itemize{
#'   \item{\code{markers}}: per-marker summary with columns \code{marker},
#' \code{n_individuals}, \code{n_added_na} (positions \code{NA} in
#' \code{M.miss} with a known value in \code{M.ref}, \emph{i.e.}, masked by
#' \code{delete.random()}), \code{na_on_ref} (positions already \code{NA}
#' in \code{M.ref}, excluded from the miss count), \code{n_misses}
#' (masked positions where \code{M.imp} disagrees with \code{M.ref} or was
#' left unimputed) and \code{f_miss} = \code{n_misses / n_added_na}, the
#' per-marker failure rate.
#'   \item{\code{individuals}}: same numeric columns, with \code{individual}
#' replacing \code{marker} and \code{n_markers} replacing \code{n_individuals}.
#' }
#'
#' @export
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M.ref <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M.miss <- delete.random(M = M.ref, p.miss = 0.1)
#' M.imp <- impute.naive(M.miss, method = "mean")
#' impute.misses(M.ref, M.miss, M.imp)$markers
#' impute.misses(M.ref, M.miss, M.imp)$individuals
impute.misses <- function(
    M.ref = NULL,
    M.miss = NULL,
    M.imp = NULL) {
  status_update(5L, "Preparing to estimate imputation misses")
  .argument_class(.data = M.ref, .class = "matrix")
  .argument_class(.data = M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(.data = M.imp, .class = c("matrix", "array", "imputed"))
  if (!identical(dimnames(M.ref), dimnames(M.miss)) ||
    !identical(dimnames(M.ref), dimnames(M.imp))) {
    stop("The row/colnames of the provided matrices must be identical.")
  }
  status_update(15L, "Estimating imputation misses")
  output <- misses_from_hits(impute.hits(M.ref, M.miss, M.imp), M.ref)
  status_update(95L, "Saving results")
  return(output)
}
## Support functions.
#' Per-marker and per-individual misses from \code{impute.hits} output
#'
#' @param hits A \code{data.table} returned by \code{impute.hits} (with
#' \code{names = FALSE}).
#' @param M.ref The reference matrix (used for dimensions and names).
#'
#' @return The list returned by \code{\link{impute.misses}}.
#' @keywords internal
misses_from_hits <- function(hits, M.ref) {
  evaluable <- !is.na(hits$original_value)
  missed <- evaluable & hits$hit == 0L
  n_na_added_col <- tabulate(hits$col[evaluable], ncol(M.ref))
  n_na_added_row <- tabulate(hits$row[evaluable], nrow(M.ref))
  n_misses_col <- tabulate(hits$col[missed], ncol(M.ref))
  n_misses_row <- tabulate(hits$row[missed], nrow(M.ref))
  df_misses_by_markers <- data.table(
    marker = colnames(M.ref),
    n_individuals = nrow(M.ref),
    n_added_na = as.integer(n_na_added_col),
    na_on_ref = tabulate(hits$col[!evaluable], ncol(M.ref)),
    n_misses = as.integer(n_misses_col),
    f_miss = ifelse(
      n_na_added_col > 0,
      round(n_misses_col / n_na_added_col, 4),
      NA_real_
    )
  )[n_misses > 0]
  setorder(df_misses_by_markers, -f_miss)
  df_misses_by_individuals <- data.table(
    individual = rownames(M.ref),
    n_markers = ncol(M.ref),
    n_added_na = as.integer(n_na_added_row),
    na_on_ref = tabulate(hits$row[!evaluable], nrow(M.ref)),
    n_misses = as.integer(n_misses_row),
    f_miss = ifelse(
      n_na_added_row > 0,
      round(n_misses_row / n_na_added_row, 4),
      NA_real_
    )
  )[n_misses > 0]
  setorder(df_misses_by_individuals, -f_miss)
  list(
    markers = df_misses_by_markers,
    individuals = df_misses_by_individuals
  )
}
