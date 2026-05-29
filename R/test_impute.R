#' Testing imputation with different proportions of missing
#'
#' This function tests imputation methods over a range of missingness
#' proportions, calling \code{\link{delete.random}} to mask the reference
#' matrix and then running each requested imputation method on the masked
#' data. It aggregates the per-run diagnostics from
#' \code{\link{impute.summary}} into tidy summary data frames with metrics
#' such as Jaccard similarity, mean absolute error and Pearson correlation.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (integers or decimal numbers) (default = \code{NULL}).
#' @param map (Optional) A data frame with the map information with \eqn{p}
#' rows. The column names are: "marker", "chrom" and "pos". Without input on
#' map the function will generate a dummy map with a sequence of SNP names
#' and an unique chromosome in correlative positions (default = \code{NULL}).
#' @param allele (Optional) A data frame with the reference and alternative
#' allele. The column names are: "ref" and "alt", with number of rows equal
#' to \eqn{p} (default = \code{NULL}).
#' @param phase If \code{TRUE} the VCF file will be phased using the '|'
#' format, otherwise it will be unphased using '/' (default = \code{FALSE}).
#' @param threads An integer with the number of threads to be used in parallel
#' processing (default = \code{parallel::detectCores() - 1}; \emph{i.e.},
#' total number of threads available minus one).
#' @param seed  An integer to be used as seed for reproducibility that is
#' passed to Beagle (default = \code{-99999}, \emph{i.e.}, no seed).
#' @param p.miss A numeric vector specifying the proportion of missing values to
#' introduce. Must be between 0 and 1 (default = \code{0.1}).
#' @param methods A character vector with the imputation methods to be tested.
#' Options are \code{"mean"} for mean imputation, \code{"mode"} for mode
#' imputation, \code{"beagle"} for Beagle imputation without map, and
#' \code{"beagle_map"} for Beagle imputation with map
#' (default = \code{c("mean", "mode", "beagle", "beagle_map")}).
#' @param stdout If \code{TRUE}, the function will print Beagle log in the
#' console (default = \code{FALSE}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{\code{summary}}{A list of three tidy data frames, one per metric:
#'     \itemize{
#'       \item{\code{jaccard}}: Jaccard similarity indexes.
#'       \item{\code{mae}}: Mean absolute error (MAE) values.
#'       \item{\code{correlation}}: Pearson correlations between reference and imputed values.
#'     }
#'     Each data frame is in long format with columns \code{p.miss},
#'     \code{metric}, \code{method} and \code{value}.}
#'   \item{\code{results}}{A nested list with the full diagnostics for every
#'     combination of \code{p.miss} (outer level) and \code{method} (inner
#'     level), including the per-run \code{metrics} block and the matrices
#'     produced by \code{\link{impute.summary}} and \code{\link{impute.misses}}.}
#'   \item{\code{error_log}}{Same nested structure as \code{results}, but with
#'     only the \code{p.miss} \eqn{\times} \code{method} combinations that
#'     failed to run.}
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' data(geno.sealice)
#' data(map.sealice)
#'
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
#'
#' test_imputation <-
#'   test.impute(M = M_reference, map = map_reference, methods = "beagle", p.miss = 0.1)
#' test_imputation <-
#'   test.impute(M = M_reference, map = map_reference, seed = 123, p.miss = c(0.1, 0.2, 0.3))
#' test_imputation <-
#'   test.impute(M = M_reference, map = map_reference, methods = "beagle", p.miss = c(0.1, 0.7))
#' test_imputation <-
#'   test.impute(M = M_reference, map = map_reference, methods = c("beagle", "mean"), p.miss = c(0.4))
#' }
test.impute <- function(
    M = NULL,
    map = NULL,
    allele = NULL,
    phase = FALSE,
    threads = parallel::detectCores() - 1,
    seed = NULL,
    p.miss = NULL,
    methods = c("mean", "mode", "beagle", "beagle_map"),
    stdout = FALSE,
    message = TRUE) {
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to test multiple missingness proportions",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(.data = p.miss, .class = c("numeric", "integer"))
  .argument_class(.data = message, .class = "logical")
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Imputing with multiple missingness proportions",
      category = "inProgress",
      verbose = verbose()
    )
  }
  results <- vector(mode = "list", length = length(p.miss))
  results_failed <- vector(mode = "list", length = length(p.miss))
  names(results) <- names(results_failed) <- as.character(p.miss)
  if (message) message("")
  for (curfNA in p.miss) {
    if (message) {
      message("Testing imputations for ", curfNA * 100, "% of missing data\n")
    }
    tmp_result <- test.method(
      M = M,
      map = map,
      allele = allele,
      phase = phase,
      threads = threads,
      seed = seed,
      p.miss = curfNA,
      methods = methods,
      stdout = stdout,
      message = message
    )
    success_methods <- methods[!lapply(tmp_result, is.character) |> unlist()]
    failed_methods <- setdiff(methods, success_methods)
    results_failed[[as.character(curfNA)]] <- tmp_result[failed_methods]
    results[[as.character(curfNA)]] <- tmp_result[success_methods]
  }
  suppressWarnings(rm(tmp_result))
  if (length(results) != 0) {
    output <- rbind(
      lapply(results, function(x) sapply(x, function(y) y[["metrics"]][["jaccard"]])) |>
        do.call(what = rbind) |>
        as.data.table() |>
        _[, p.miss := p.miss] |>
        _[, metric := "jaccard"] |>
        melt(id.vars = c("p.miss", "metric"), variable.name = "method", value.name = "value"),
      lapply(results, function(x) sapply(x, function(y) y[["metrics"]][["mae"]])) |>
        do.call(what = rbind) |>
        as.data.table() |>
        _[, p.miss := p.miss] |>
        _[, metric := "mae"] |>
        melt(id.vars = c("p.miss", "metric"), variable.name = "method", value.name = "value"),
      lapply(results, function(x) sapply(x, function(y) y[["metrics"]][["correlation"]])) |>
        do.call(what = rbind) |>
        as.data.table() |>
        _[, p.miss := p.miss] |>
        _[, metric := "correlation"] |>
        melt(id.vars = c("p.miss", "metric"), variable.name = "method", value.name = "value")
    ) |>
      as.data.frame()
    output <- split(output, f = output$metric)
    output <- lapply(output, function(x) {
      rownames(x) <- NULL
      x
    })
  } else {
    output <- NULL
  }
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  return(list(summary = output, results = results, error_log = results_failed))
}
