#' Testing imputation with different methods
#'
#' This function tests multiple imputation methods on a given dataset,
#' including mean, mode, and Beagle imputations. The first step filters
#' the reference data from a SNP matrix to use as a baseline for the
#' success/failure of the imputation. In the second step, a user-defined
#' percentage of missing values is introduced in the matrix and these
#' missing values are imputed by different selected methods.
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
#' @param phase If \code{TRUE} the VCF file will be phased using the '/'
#' format, otherwise it will unphased using '|' (default = \code{FALSE}).
#' @param threads An integer with the number of thread to be used in parallel
#' processing (default = \code{parallel::detectCores() - 1}; \emph{i.e.},
#' total number of threads available minus one).
#' @param seed  An integer to be used as seed for reproducibility that is
#' passed to Beagle (default = \code{-99999}, \emph{i.e.}, no seed).
#' @param p.miss A numeric value specifying the proportion of missing values to
#' introduce. Must be between 0 and 1 (default = \code{0.1}).
#' @param methods A character vector with the imputation methods to be tested.
#' Options are \code{"mean"} for mean imputation, \code{"mode"} for mode
#' imputation, \code{"beagle"} for Beagle imputation without map, and
#' \code{"beagle_map"} for Beagle imputation with map
#' (default = \code{c("mean", "mode", "beagle", "beagle_map")}).
#' @param stdout If \code{TRUE}, the function will print Beagle log in the
#' console (default = \code{FALSE}).
#' @param message If \code{TRUE}), diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A list containing the summaries of hits and misses for each
#' imputation method requested.
#'
#' @keywords internal
#'
#' @examples
#' \dontrun{
#' data(geno.sealice)
#' data(map.sealice)
#' set.seed(123)
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
#'
#' comp_imp <- test.method(M = M_reference, map = map_reference, p.miss = 0.1)
#' comp_imp
#' }
test.method <- function(
    M = NULL,
    map = NULL,
    allele = NULL,
    phase = FALSE,
    threads = parallel::detectCores() - 1,
    seed = NULL,
    p.miss = 0.1,
    methods = c("mean", "mode", "beagle", "beagle_map"),
    stdout = FALSE,
    message = TRUE) {
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing to test multiple imputation methods",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(.data = M, .class = c("matrix", "array"))
  .argument_class(.data = map, .class = c("data.frame", "NULL"))
  .argument_class(.data = allele, .class = c("data.frame", "NULL"))
  .argument_class(.data = phase, .class = "logical")
  .argument_class(.data = threads, .class = c("numeric", "integer"))
  .argument_class(.data = seed, .class = c("numeric", "integer", "NULL"))
  .argument_class(.data = p.miss, .class = c("numeric", "integer"))
  .argument_class(.data = methods, .class = "character")
  .argument_class(.data = message, .class = "logical")
  methods <- match.arg(methods, several.ok = TRUE)
  if (is.null(map) && "beagle_map" %in% methods) {
    message("`beagle_map` method will be ignored since `map` is NULL.\n")
    methods <- setdiff(methods, "beagle_map")
  }
  if (!is.null(p.miss) && (p.miss <= 0 || p.miss > 1)) {
    stop("The argument 'p.miss' must be numeric and between 0 and 1.")
  }
  if (production()) {
    .async_update_status(
      progress = 15L,
      context = "Imputing with multiple methods",
      category = "inProgress",
      verbose = verbose()
    )
  }
  if (message) message("Adding random missing values to M.")
  m_na <- delete.random(M, p.miss = p.miss, seed = seed, message = message)
  if (message) {
    message(
      "\nSelected imputation methods: ",
      paste(methods, collapse = ", "), ".\n"
    )
  }
  results <- vector("list", length(methods))
  results <- setNames(results, methods)
  if ("mean" %in% methods) {
    results$mean <- tryCatch(
      impute.naive(
        M = m_na,
        method = "mean",
        threads = threads,
        message = message
      ),
      error = function(e) conditionMessage(e)
    )
    if (message) message("")
  }
  if ("mode" %in% methods) {
    results$mode <- tryCatch(
      impute.naive(
        M = m_na,
        method = "mode",
        threads = threads,
        message = message
      ),
      error = function(e) conditionMessage(e)
    )
    if (message) message("")
  }
  if ("beagle" %in% methods) {
    results$beagle <- impute.beagle(
      M = m_na,
      map = NULL,
      allele = allele,
      phase = phase,
      threads = threads,
      seed = ifelse(test = is.null(seed), yes = -99999, no = seed),
      message = message,
      stdout = stdout
    )
    if (message) message("")
  }
  if ("beagle_map" %in% methods) {
    results$beagle_map <- impute.beagle(
      M = m_na,
      map = map,
      allele = allele,
      phase = phase,
      threads = threads,
      seed = ifelse(test = is.null(seed), yes = -99999, no = seed),
      message = message,
      stdout = stdout
    )
    if (message) message("")
  }
  apply_imputation_methods <- function(cur_data, method_name) {
    tmp_output <- vector(mode = "list", length = 3)
    names(tmp_output) <- c("metrics", "hits", "misses")
    if (message) {
      message("===== Method: ", method_name, " =====")
    }
    tmp_output$metrics <- impute.summary(
      M.ref = M,
      M.miss = m_na,
      M.imp = cur_data,
      message = message
    )
    tmp_output$hits <- impute.hits(
      M.ref = M,
      M.miss = m_na,
      M.imp = cur_data
    )
    tmp_output$misses <- impute.misses(
      M.ref = M,
      M.miss = m_na,
      M.imp = cur_data
    )
    tmp_output
  }
  success_methods <- methods[lapply(results, is.matrix) |> unlist()]
  failed_methods <- setdiff(methods, success_methods)
  results_list <- Map(
    apply_imputation_methods,
    results[success_methods],
    success_methods
  )
  results_list <- c(results_list, lapply(results[failed_methods], function(x) x))
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  return(results_list)
}
