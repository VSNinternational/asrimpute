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
#' 0, 1, 2, and \code{NA} (stored as integer or double values) (default = \code{NULL}).
#' @param map (Optional) A data frame with the map information with \eqn{p}
#' rows. The column names are: "marker", "chrom" and "pos". Without input on
#' map, Beagle uses a dummy map with markers evenly spaced 100 kb apart
#' (see \code{\link{impute.beagle}}) (default = \code{NULL}).
#' @param allele (Optional) A data frame with the reference and alternative
#' allele. The column names are: "ref" and "alt", with number of rows equal
#' to \eqn{p} (default = \code{NULL}).
#' @param phase If \code{TRUE} the VCF file will be phased using the '|'
#' format, otherwise it will be unphased using '/' (default = \code{FALSE}).
#' @param seed  An integer used as seed for the random masking and passed to
#' Beagle, for reproducibility (default = \code{NULL}, \emph{i.e.}, no seed).
#' @param p.miss A numeric vector with one or more distinct proportions of
#' missing values to introduce, each between 0 and 1 (default = \code{0.1}).
#' @param methods A character vector with the imputation methods to be tested.
#' Options are \code{"mean"} for mean imputation, \code{"mode"} for mode
#' imputation, \code{"beagle"} for Beagle imputation without map, and
#' \code{"beagle_map"} for Beagle imputation with map
#' (default = \code{c("mean", "mode", "beagle", "beagle_map")}).
#' @param stdout If \code{TRUE}, the function will print Beagle log in the
#' console (default = \code{FALSE}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#' @param reps An integer with the number of replicates (independent random
#' masks) for each \code{p.miss}. With a \code{seed}, replicate \eqn{r} uses
#' \code{seed + r - 1} (default = \code{1}).
#' @param by,p.ind Masking scheme and proportion of panel individuals passed
#' to \code{\link{delete.random}} (default = \code{"cell"} and \code{0.5}).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{\code{summary}}{A list of five tidy data frames, one per metric
#'   (see \code{\link{impute.summary}}):
#'     \itemize{
#'       \item{\code{concordance}}: Proportion of masked values imputed correctly.
#'       \item{\code{correlation}}: Pooled Pearson correlations between reference and imputed values.
#'       \item{\code{jaccard}}: Jaccard similarity indexes.
#'       \item{\code{mae}}: Mean absolute error (MAE) values.
#'       \item{\code{r2}}: Mean per-marker \eqn{r^2}.
#'     }
#'     Each data frame is in long format with columns \code{p.miss},
#'     \code{metric}, \code{method}, \code{value} (mean over replicates),
#'     \code{sd} (standard deviation over replicates; \code{NA} with a single
#'     replicate) and \code{n.reps} (number of successful replicates).}
#'   \item{\code{results}}{A nested list with the full diagnostics for every
#'     combination of \code{p.miss} (outer level) and \code{method} (inner
#'     level), including the per-run \code{metrics} block and the matrices
#'     produced by \code{\link{impute.summary}} and \code{\link{impute.misses}}.
#'     With \code{reps > 1}, a level \code{rep1}, \code{rep2}, ... is added
#'     between \code{p.miss} and \code{method}.}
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
    seed = NULL,
    p.miss = 0.1,
    methods = c("mean", "mode", "beagle", "beagle_map"),
    stdout = FALSE,
    message = TRUE,
    reps = 1,
    by = c("cell", "panel"),
    p.ind = 0.5) {
  status_update(5L, "Preparing to test multiple missingness proportions")
  check_proportion(p.miss, "p.miss", several = TRUE)
  if (anyDuplicated(p.miss)) {
    stop("The values in 'p.miss' must be distinct.")
  }
  check_flag(message, "message")
  check_whole(reps, "reps", min = 1)
  by <- match.arg(by)
  status_update(15L, "Imputing with multiple missingness proportions")
  results <- vector(mode = "list", length = length(p.miss))
  results_failed <- vector(mode = "list", length = length(p.miss))
  names(results) <- names(results_failed) <- as.character(p.miss)
  metric_names <- c("concordance", "jaccard", "mae", "correlation", "r2")
  metric_rows <- list()
  if (message) message("")
  for (curfNA in p.miss) {
    pm <- as.character(curfNA)
    if (reps > 1) {
      results[[pm]] <- list()
      results_failed[[pm]] <- list()
    }
    for (rep_id in seq_len(reps)) {
      if (message) {
        message(
          "Testing imputations for ", curfNA * 100, "% of missing data",
          if (reps > 1) paste0(" (replicate ", rep_id, " of ", reps, ")"), "\n"
        )
      }
      tmp_result <- test.method(
        M = M,
        map = map,
        allele = allele,
        phase = phase,
        seed = if (is.null(seed)) NULL else seed + rep_id - 1,
        p.miss = curfNA,
        methods = methods,
        stdout = stdout,
        message = message,
        by = by,
        p.ind = p.ind
      )
      failed <- vapply(tmp_result, is.character, logical(1))
      if (reps > 1) {
        results_failed[[pm]][[paste0("rep", rep_id)]] <- tmp_result[failed]
        results[[pm]][[paste0("rep", rep_id)]] <- tmp_result[!failed]
      } else {
        results_failed[[pm]] <- tmp_result[failed]
        results[[pm]] <- tmp_result[!failed]
      }
      for (method_name in names(tmp_result)[!failed]) {
        metrics <- tmp_result[[method_name]][["metrics"]]
        metric_rows[[length(metric_rows) + 1]] <- data.table(
          p.miss = curfNA,
          metric = metric_names,
          method = method_name,
          value = unlist(metrics[metric_names], use.names = FALSE)
        )
      }
    }
  }
  suppressWarnings(rm(tmp_result))
  output <- rbindlist(metric_rows)
  if (nrow(output) != 0) {
    output <- output[, .(
      value = round(mean(value), 4),
      sd = if (.N > 1) round(stats::sd(value), 4) else NA_real_,
      n.reps = .N
    ), by = .(p.miss, metric, method)]
    output <- as.data.frame(output)
    output <- split(output, f = output$metric)
    output <- lapply(output, function(x) {
      rownames(x) <- NULL
      x
    })
  } else {
    output <- NULL
  }
  status_update(95L, "Saving results")
  return(list(summary = output, results = results, error_log = results_failed))
}
