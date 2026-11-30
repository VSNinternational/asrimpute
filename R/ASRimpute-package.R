#' @keywords internal
"_PACKAGE"
#' @aliases ASRimpute
#'
## usethis namespace: start
#' @import data.table
#' @importFrom ASRtools .argument_class .async_update_status
## R.utils is needed by data.table::fread() to read Beagle's .vcf.gz output.
#' @importFrom R.utils gunzip
#' @importFrom stats setNames
## usethis namespace: end
NULL
utils::globalVariables(
  c(
    "n_misses",
    ".", "colour", "f_miss",
    "hit", "imputed", "imputed_value", "original_value", "reference",
    "value", "col", "hits", "maf.bin", "n", "r2", "metric", "method"
  )
)
.onAttach <- function(libname, pkgname) {
  packageStartupMessage("Attaching ", pkgname, ".")
  if (is.na(beagle_path())) {
    packageStartupMessage(
      "Beagle not found; run `install.beagle()` to use `impute.beagle()`."
    )
  }
}
