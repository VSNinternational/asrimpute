#' Evaluate imputation misses/failures
#'
#' This function evaluates the imputation misses in a SNP matrix by comparing
#' their imputed values against reference values. It provides summaries for the
#' imputation misses by markers and by individuals, separately.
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
#'
#' @return A list of two \code{data.table}s, each filtered to rows where at
#' least one miss occurred and sorted by \code{f_miss} in descending order:
#' \itemize{
#'   \item{\code{markers}}: per-marker summary with columns \code{marker},
#' \code{n_individuals}, \code{n_added_na} (positions masked by
#' \code{delete.random()}), \code{na_on_ref} (positions already \code{NA}
#' in \code{M.ref}, excluded from the miss count), \code{n_misses}
#' (masked positions where \code{M.imp} disagrees with \code{M.ref}) and
#' \code{f_miss} = \code{n_misses / n_added_na}, the per-marker failure rate.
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
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to estimate imputation misses",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(.data = M.ref, .class = "matrix")
  .argument_class(.data = M.miss, .class = c("matrix", "array", "delete.random"))
  .argument_class(.data = M.imp, .class = c("matrix", "array", "imputed"))
  if (!identical(dimnames(M.ref), dimnames(M.miss)) ||
    !identical(dimnames(M.ref), dimnames(M.imp))) {
    stop("The row/colnames of the provided matrices must be identical.")
  }
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Estimating imputation misses",
      category = "inProgress",
      verbose = verbose()
    )
  }
  miss_mask <- M.ref != M.imp
  m_na_mask <- is.na(M.miss)
  miss_na_mask <- is.na(miss_mask)
  n_na_added_col <- colSums(m_na_mask)
  n_na_added_row <- rowSums(m_na_mask)
  n_misses_col <- colSums(miss_mask, na.rm = TRUE)
  n_misses_row <- rowSums(miss_mask, na.rm = TRUE)
  df_misses_by_markers <- data.table(
    marker = colnames(M.ref),
    n_individuals = nrow(M.miss),
    n_added_na = as.integer(n_na_added_col),
    na_on_ref = colSums(miss_na_mask),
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
    n_markers = ncol(M.miss),
    n_added_na = as.integer(n_na_added_row),
    na_on_ref = rowSums(miss_na_mask),
    n_misses = as.integer(n_misses_row),
    f_miss = ifelse(
      n_na_added_row > 0,
      round(n_misses_row / n_na_added_row, 4),
      NA_real_
    )
  )[n_misses > 0]
  setorder(df_misses_by_individuals, -f_miss)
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
      markers = df_misses_by_markers,
      individuals = df_misses_by_individuals
    )
  )
}
