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
#' @param p.miss A numeric value specifying the proportion of missing values to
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
#' @param by,p.ind Masking scheme and proportion of panel individuals passed
#' to \code{\link{delete.random}} (default = \code{"cell"} and \code{0.5}).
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
#' comp_imp <- ASRimpute:::test.method(M = M_reference, map = map_reference, p.miss = 0.1)
#' comp_imp
#' }
test.method <- function(
    M = NULL,
    map = NULL,
    allele = NULL,
    phase = FALSE,
    seed = NULL,
    p.miss = 0.1,
    methods = c("mean", "mode", "beagle", "beagle_map"),
    stdout = FALSE,
    message = TRUE,
    by = c("cell", "panel"),
    p.ind = 0.5) {
  status_update(5L, "Preparing to test multiple imputation methods")
  .argument_class(.data = M, .class = c("matrix", "array"))
  .argument_class(.data = map, .class = c("data.frame", "NULL"))
  .argument_class(.data = allele, .class = c("data.frame", "NULL"))
  check_flag(phase, "phase")
  .argument_class(.data = seed, .class = c("numeric", "integer", "NULL"))
  if (!is.null(seed)) check_whole(seed, "seed")
  check_proportion(p.miss, "p.miss")
  .argument_class(.data = methods, .class = "character")
  check_flag(stdout, "stdout")
  check_flag(message, "message")
  methods <- match.arg(methods, several.ok = TRUE)
  if (is.null(map) && "beagle_map" %in% methods) {
    message("`beagle_map` method will be ignored since `map` is NULL.\n")
    methods <- setdiff(methods, "beagle_map")
  }
  status_update(15L, "Imputing with multiple methods")
  if (message) message("Adding random missing values to M.")
  m_na <- delete.random(
    M, p.miss = p.miss, seed = seed, message = message, by = by, p.ind = p.ind
  )
  if (message) {
    message(
      "\nSelected imputation methods: ",
      paste(methods, collapse = ", "), ".\n"
    )
  }
  run_method <- function(method_name) {
    tryCatch(
      switch(method_name,
        mean = impute.naive(M = m_na, method = "mean", message = message),
        mode = impute.naive(M = m_na, method = "mode", message = message),
        beagle = , beagle_map = impute.beagle(
          M = m_na,
          map = if (method_name == "beagle_map") map else NULL,
          allele = allele,
          phase = phase,
          seed = ifelse(test = is.null(seed), yes = -99999, no = seed),
          message = message,
          stdout = stdout
        )
      ),
      error = function(e) conditionMessage(e)
    )
  }
  results_list <- setNames(vector("list", length(methods)), methods)
  for (method_name in methods) {
    imputed <- run_method(method_name)
    if (message) message("")
    if (!is.matrix(imputed)) {
      results_list[[method_name]] <- imputed
      next
    }
    if (message) {
      message("===== Method: ", method_name, " =====")
    }
    hits <- impute.hits(M.ref = M, M.miss = m_na, M.imp = imputed)
    results_list[[method_name]] <- list(
      metrics = summary_from_hits(hits, M, m_na, imputed, message),
      hits = hits,
      misses = misses_from_hits(hits, M)
    )
    rm(imputed, hits)
  }
  failed <- vapply(results_list, is.character, logical(1))
  results_list <- c(results_list[!failed], results_list[failed])
  status_update(95L, "Saving results")
  return(results_list)
}
