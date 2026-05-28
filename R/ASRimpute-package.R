#' @keywords internal
"_PACKAGE"
#' @aliases ASRimpute
#'
## usethis namespace: start
#' @import parallel
#' @import data.table
#' @import ASRtools
#' @import R.utils
#' @importFrom stats setNames
## usethis namespace: end
NULL
utils::globalVariables(
  c(
    "n_misses",
    ".", "colour", "element_blank", "f_miss", "geom_scattermost", "ggplot",
    "hit", "imputed", "imputed_value", "original_value", "reference",
    "scale_x_continuous", "scale_y_continuous", "theme", "theme_light",
    "value", "method", "metric"
  )
)
.onAttach <- function(libname, pkgname) {
  packageStartupMessage("Attaching ", pkgname, ".")
  lib_check("warning")
}
