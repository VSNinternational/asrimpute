#' Imputation of SNP marker data with mean or mode
#'
#' @description
#' Performs genotype imputation using simple (naive) methods. The user can
#' choose between imputing by the column mean or by the column mode.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively. SNP data is coded as
#' 0, 1, 2, and \code{NA} (integers or decimal numbers) (default = \code{NULL}).
#' @param method A character string specifying the imputation method.
#' Options are \code{"mean"} for mean imputation, or \code{"mode"} for mode
#' imputation (default = \code{"mean"}).
#' @param threads An integer with the number of threads to be used in parallel
#' processing (default = \code{1}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#'
#' @return A matrix with the same dimensions and encoding as `M`, with
#' missing values filled in. With \code{method = "mean"} the imputed values
#' are the column means (non-integer, preserves allele frequency); with
#' \code{method = "mode"} the imputed values keep the \code{0}/\code{1}/\code{2}
#' integer encoding.
#'
#' @export
#'
#' @examples
#' data(geno.sealice)
#' set.seed(123)
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' M_NA <- delete.random(M = M_reference, p.miss = 0.1)
#' impute.naive(M_NA, method = "mean") |> head(c(10, 5))
#' impute.naive(M_NA, method = "mode") |> head(c(10, 5))
impute.naive <- function(
    M = NULL,
    method = c("mean", "mode"),
    threads = 1,
    message = TRUE) {
  if (production()) {
    .async_update_status(
      progress = 5L,
      context = "Preparing for naive imputation",
      category = "inProgress",
      verbose = verbose()
    )
  }
  .argument_class(.data = M, .class = c("matrix", "array"))
  .argument_class(.data = threads, .class = c("integer", "numeric"))
  .argument_class(.data = message, .class = "logical")
  method <- match.arg(method)
  if (detectCores() < threads || threads <= 0) {
    if (message) {
      message(
        "Number of threads incorrectly set. ",
        "Truncating to ", detectCores(), "."
      )
    }
    threads <- detectCores()
  }
  if (message) {
    n_na <- sum(is.na(M))
    message(
      "Imputation by ", method, " initiating: ", n_na,
      " missing values to impute."
    )
  }
  if (inspect()) cat("Memory address:", tracemem(M), "\n")
  if (threads == 1) {
    if (production()) {
      .async_update_status(
        progress = 15L,
        context = "Executing imputation",
        category = "inProgress",
        verbose = verbose()
      )
    }
    switch(method,
      mean = {
        M <- by_col_mean_impute(M)
      },
      mode = {
        M <- by_col_mode_impute(M)
      },
      stop(
        "Something went wrong with the imputation. Refer to the ",
        "documentation for help."
      )
    )
  }
  if (threads > 1) {
    if (production()) {
      .async_update_status(
        progress = 15L,
        context = "Executing batched imputation",
        category = "inProgress",
        verbose = verbose()
      )
    }
    batch_size <- 1000
    markers <- ncol(M)
    batches <- split(1:markers, ceiling(1:markers / batch_size))
    M_listed <- lapply(batches, function(x) M[, x])
    switch(method,
      mean = {
        by_col_impute <- by_col_mean_impute
      },
      mode = {
        by_col_impute <- by_col_mode_impute
      },
      stop("Failed selecting imputation function.")
    )
    if (message) {
      message(
        paste0(
          "A total of ", markers, " markers will be split into ",
          length(batches), " batches of ~", batch_size,
          " for processing."
        )
      )
    }
    if (Sys.info()["sysname"] == "Windows") {
      cl <- makeCluster(threads)
      M <- parLapply(cl = cl, X = M_listed, fun = by_col_impute)
      stopCluster(cl)
    }
    if (Sys.info()["sysname"] != "Windows") {
      M <- mclapply(X = M_listed, FUN = by_col_impute, mc.cores = threads)
    }
    M <- do.call(cbind, M)
  }
  if (inspect()) untracemem(M)
  ## TODO: write a small Rcpp implementation of this to check efficiency. Memory usage seems to be more relevant as speed is quite ok.
  if (production()) {
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  }
  structure(
    M,
    class = c("imputed", class(M))
  )
}
## Support functions.
by_col_mean_impute <- function(M) {
  column_means <- colMeans(M, na.rm = TRUE) |> round()
  na_indices <- which(is.na(M), arr.ind = TRUE, useNames = FALSE)
  M[na_indices] <- column_means[na_indices[, 2]]
  return(M)
}
by_col_mode_impute <- function(M) {
  colModes <-
    function(x) {
      table(x, useNA = "no") |>
        which.max() |>
        names() |>
        as.integer()
    }
  column_modes <- apply(M, 2, colModes)
  na_indices <- which(is.na(M), arr.ind = TRUE, useNames = FALSE)
  M[na_indices] <- column_modes[na_indices[, 2]]
  return(M)
}
