#' Print method for `confusion` class
#'
#' @description
#' Print method for objects of class `confusion` produced by
#' \code{\link{impute.summary}} (slots `confusion` and `p.confusion`).
#' The underlying long-format \code{data.table} is cast to a wide reference-by-
#' imputed matrix, rounded to four decimal places, and printed.
#'
#' @param x An object of class `confusion` to be printed (no default).
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns the printed wide-format array.
#'
#' @method print confusion
#' @export
print.confusion <- function(x, ...) {
  class(x) <- class(x)[-1]
  cast_frame <-
    x[, dcast(.SD, reference ~ imputed, value.var = "value", fill = NA_integer_)] |>
    as.matrix()
  rownames(cast_frame) <- cast_frame[, 1]
  cast_frame <- cast_frame[, -1]
  array(
    cast_frame,
    dim = c(nrow(cast_frame), ncol(cast_frame)),
    dimnames = list(reference = rownames(cast_frame), imputed = colnames(cast_frame))
  ) |>
    round(4) |>
    print()
}
#' Print method for `imputed` class
#'
#' @description
#' Print method for `imputed` class obtained with `impute.beagle`
#' or `impute.naive`. It can print the log information if available.
#'
#' @param x An object of class `imputed` to be printed (no default).
#' @param log If \code{TRUE} the log information is printed
#' (default = \code{FALSE}).
#' @param ... Further arguments passed to or from other methods.
#'
#' @return Invisibly returns \code{x}.
#'
#' @method print imputed
#' @export
print.imputed <- function(x, log = FALSE, ...) {
  check_flag(log, "log")
  if (!log) {
    plain <- x
    attributes(plain) <- attributes(x)[c("dim", "dimnames")]
    print(plain, ...)
  } else if (is.null(attributes(x)$log)) {
    message("No log information available.")
  } else {
    writeLines(attributes(x)$log)
  }
  invisible(x)
}
