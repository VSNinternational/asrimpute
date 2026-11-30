#' @title Filters and/or samples a marker dataset
#'
#' @description
#' This function performs some manipulations of the marker matrix and,
#' if provided, also the map information. It can filter according to a
#' desired call rate. In addition, after filtering, it can randomly
#' sample markers for further testing.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (stored as integer or double values) (default = \code{NULL}).
#' @param map (Optional) A data frame with the map information with \eqn{p}
#' rows. The column names are: "marker", "chrom" and "pos", optionally
#' followed by "cM" (default = \code{NULL}).
#' @param call.rate A numerical value between 0 and 1. Markers (columns) with
#' a call rate (proportion of non-missing values) greater than or equal to
#' this value are kept (default = 0, \emph{i.e.} no removing).
#' @param sample.size An integer specifying the number of markers (columns)
#' to be randomly sampled after filtering (default = \code{NULL}, \emph{i.e.}
#' no sampling).
#' @param seed  An integer to be used as seed for reproducibility
#' (default = \code{NULL}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A list with the following elements:
#' \itemize{
#' \item \code{M}: A matrix with the resulting marker data.
#' \item \code{map}: A data frame with the resulting map data.
#' }
#' @export
#'
#' @examples
#' data(geno.sealice)
#' data(map.sealice)
#' get_complete <- filter.markers(
#'   M = geno.sealice,
#'   map = map.sealice,
#'   call.rate = 0.98,
#'   sample.size = 1000,
#'   seed = 123
#' )
#' M <- get_complete$M
#' map <- get_complete$map
filter.markers <- function(
    M = NULL,
    map = NULL,
    call.rate = 0,
    sample.size = NULL,
    seed = NULL,
    message = TRUE) {
  .argument_class(M, c("matrix", "array"))
  .argument_class(map, c("data.frame", "NULL"))
  .argument_class(call.rate, c("numeric", "NULL"))
  .argument_class(sample.size, c("numeric", "integer", "NULL"))
  .argument_class(seed, c("numeric", "integer", "NULL"))
  if (!is.null(seed)) check_whole(seed, "seed")
  check_flag(message, "message")
  if (is.null(dimnames(M))) {
    stop(
      "Individual and marker names not assigned to rows and columns",
      " of matrix M, respectively."
    )
  }
  if (!is.null(map)) {
    map_name_hit <- identical(c("marker", "chrom", "pos"), names(map)) ||
      identical(c("marker", "chrom", "pos", "cM"), names(map))
    if (!map_name_hit) {
      stop("Variable names in `map` must be `marker`, `chrom`, and `pos` ",
        "(optionally followed by `cM`).")
    }
    if (!identical(as.character(map[["marker"]]), colnames(M))) {
      stop("map[['marker']] and colnames(M) must be identical.")
    }
  }
  if (!is.null(call.rate)) {
    if (length(call.rate) != 1 || is.na(call.rate) || call.rate < 0 || call.rate > 1) {
      stop("`call.rate` must be a single value between 0 and 1.")
    }
  }
  if (!is.null(sample.size)) {
    check_whole(sample.size, "sample.size", min = 1)
  }
  n_row_M <- nrow(M)
  n_col_M <- ncol(M)
  if (!is.null(call.rate)) {
    col_rate <- 1 - colSums(is.na(M)) / nrow(M)
    filtered_data <- which(col_rate >= call.rate)
    if (length(filtered_data) == 0) {
      stop("Unable to filter on chosen `call.rate`: no markers have a call rate ",
        "greater than or equal to ", call.rate, ".")
    }
    M <- M[, filtered_data, drop = FALSE]
  }
  if (!is.null(sample.size)) {
    if (sample.size > ncol(M)) {
      stop("The sample size is greater than the number of available markers in the data.")
    }
    M <- local({
      subsample <- with_seed(seed, sample(
        x = seq_len(ncol(M)),
        size = sample.size,
        replace = FALSE
      )) |> sort()
      return(M[, subsample, drop = FALSE])
    })
  }
  if (!is.null(map)) {
    map <- map[map$marker %in% colnames(M), ]
  } else {
    map <- NULL
  }
  if (message) {
    message(
      "Dimensions of the input matrix: ", n_row_M, " individuals x ",
      n_col_M, " markers."
    )
    if (!is.null(call.rate)) {
      message(
        "Number of markers with call rate greater than or equal to ",
        call.rate, ": ", length(filtered_data), "."
      )
    }
    if (!is.null(sample.size)) {
      message("Number of markers to be sampled: ", sample.size, ".")
    }
    message(
      "Dimensions of the output matrix: ", nrow(M),
      " individuals x ", ncol(M), " markers."
    )
    message(
      "Proportion of missing values in sampled matrix: ",
      (sum(is.na(M)) / length(M) * 100) |> round(4), "%."
    )
  }
  return(list(M = M, map = map))
}
