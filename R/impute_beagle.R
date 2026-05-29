#' Imputation of SNP marker data with Beagle software
#'
#' @description
#' Performs genotype imputation using the software Beagle, which allows
#' for phasing genotypes and imputing ungenotyped markers.
#' This function has been implemented with Beagle 5.5 ("beagle.17Dec24.224.jar").
#'
#' This function takes a matrix of SNP marker data (and optionally map and allele
#' information) to generate a complete dataset with imputed values, facilitating
#' downstream genetic analysis.
#' The function allows for phased or unphased VCF output and supports
#' multi-threading for faster processing.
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
#' @param workingdir A character string with the directory where the temporary
#' files will be stored (default = \code{tempdir()}).
#' @param keep.files If \code{TRUE}, the temporary files will be kept for
#' optional auditing (default = \code{FALSE}).
#' @param stdout If \code{TRUE}, the function will print Beagle log in the
#' console (default = \code{FALSE}).
#' @param message If \code{TRUE}, diagnostic messages are printed on screen
#' (default = \code{TRUE}).
#' @param ... Further parameters that are passed to Beagle, see below for details.
#'
#' @return A matrix with the same dimensions and encoding as `M`, but with
#' missing values imputed according to input.
#'
#' @details
#' Additional available parameters (as defined by Beagle) are:
#'
#' Phasing parameters:
#' - `burnin` = <max burnin iterations> (default = 3)
#' - `iterations` = <phasing iterations> (default = 12)
#' - `phase_states` = <model states for phasing> (default = 280)
#'
#' Imputation parameters:
#' - `imp_states` = <model states for imputation> (default = 1600)
#' - `cluster` = <max cM in a marker cluster> (default = 0.005)
#' - `ap` = <print posterior allele probabilities> (default = false)
#' - `gp` = <print posterior genotype probabilities> (default = false)
#'
#' General parameters:
#' - `ne` = <effective population size> (default = 100000)
#' - `err` = <allele mismatch probability> (default: data dependent)
#' - `em` = <estimate ne and err parameters (true/false)> (default = true)
#' - `window` = <window length in cM> (default = 40.0)
#' - `overlap` = <window overlap in cM> (default = 2.0)
#'
#' Note that logical parameters can be passed as `TRUE` or `FALSE`, or `true`,
#' `false`; and numeric parameters can be passed as numeric, integer, or character.
#'
#' @references
#'
#' Browning, B.L., Tian, X., Zhou, Y., and Browning, S.R. (2021) Fast two-stage
#' phasing of large-scale sequence data. Am J Hum Genet 108(10):1880-1890.
#' doi:10.1016/j.ajhg.2021.08.005
#'
#' Browning, B.L., Zhou, Y., and Browning, S.R. (2018) A one-penny imputed
#' genome from next-generation reference panels. Am J Hum Genet 103(3):338-348.
#' doi:10.1016/j.ajhg.2018.07.015
#'
#' @export
#'
#' @examples
#' data(geno.sealice)
#' data(map.sealice)
#' set.seed(123)
#' M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
#' map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
#' allele_f <- data.frame(
#'   ref = rep("G", ncol(M_reference)),
#'   alt = rep("C", ncol(M_reference)))
#' M_NA <- delete.random(M = M_reference, p.miss = 0.1)
#' impute.beagle(M = M_NA, message = FALSE) |> head(c(10, 5))
#' impute.beagle(
#'   M = M_NA,
#'   map = map_reference,
#'   allele = allele_f,
#'   em = FALSE,
#'   iterations = 10) |> head(c(10, 5))
impute.beagle <- function(
  M = NULL,
  map = NULL,
  allele = NULL,
  phase = FALSE,
  threads = parallel::detectCores() - 1,
  seed = -99999,
  workingdir = tempdir(),
  keep.files = FALSE,
  stdout = FALSE,
  message = TRUE,
  ...) {
  if (production())
    .async_update_status(
      progress = 5L,
      context = "Preparing for imputation with Beagle",
      category = "inProgress",
      verbose = verbose()
    )
  lib_check(action = "stop", silent = TRUE)
  .argument_class(.data = M, .class = c("matrix", "array"))
  if (is.null(rownames(M)))
  stop("Individual names not assigned to rows of `geno.data`.")
  if (is.null(colnames(M)))
  stop("Marker names not assigned to columns of `geno.data`.")
  if (!is.null(map)) {
    .argument_class(.data = map, .class = "data.frame")
    if (!identical(names(map), c("marker", "chrom", "pos")))
      stop("Column names on `map` must be: 'marker', 'chrom', and 'pos'.")
    if (!identical(map[["marker"]], colnames(M)))
      stop("The 'marker' column in `map` must be identical to the column names in `M`.")
    if (!all(table(map[["chrom"]])>1))
      stop("The 'chrom' column in `map` must have more than one unique value.")
  }
  if (!is.null(allele)) {
    .argument_class(.data = allele, .class = "data.frame")
    if (!identical(names(allele), c("ref", "alt")))
    stop("Column names on `allele` must be: 'ref' and 'alt'.")
  }
  .argument_class(.data = threads, .class = c("numeric", "integer"))
  if (detectCores() < threads || threads <= 0) {
    if (message)
    message("Number of threads incorrectly set. ",
      "Truncating to ", detectCores(), ".")
    threads <- detectCores()
  }
  .argument_class(.data = seed, .class = c("numeric", "integer"))
  .argument_class(.data = workingdir, .class = c("character"))
  if (!dir.exists(workingdir)) {
    if (!dir.create(workingdir, recursive = TRUE)) {
      stop("Could not create working directory: ", workingdir)
    }
  }
  if (file.access(workingdir, mode = 2) != 0) {
    stop("Working directory is not writable: ", workingdir)
  }
  workingdir <- windows_short_path(workingdir)
  .argument_class(.data = phase, .class = "logical")
  .argument_class(.data = keep.files, .class = "logical")
  .argument_class(.data = message, .class = "logical")
  .argument_class(.data = stdout, .class = "logical")
  if (inspect()) cat("Memory address:", tracemem(M), "\n")
  if (message) {
    n_na <- sum(is.na(M))
    method <- switch(
      as.character(is.null(map)),
      "TRUE" = "Beagle without map",
      "FALSE" = "Beagle with map")
    message(
      "Initiating imputation by ", method, ": ", n_na,
      " missing values to impute."
    )
  }
  if (is.null(map)) {
    if (message)
    message("The `map` argument was not provided, creating dummy map.")
    map <- .dummy_map(marker_id = colnames(M), message = FALSE)
    setDT(map)
  }
  if (is.null(allele)) {
    if (message)
    message("The `allele` argument was not provided, creating dummy values.")
    allele <- data.table(ref = rep("G", ncol(M)), alt = rep("C", ncol(M)))
  }
  dir_id <- paste0("beagle_", round(as.numeric(Sys.time())))
  tmp_dir <- file.path(workingdir, dir_id)
  dir.create(tmp_dir)
  input_file <- file.path(tmp_dir, "beagle_input.vcf")
  output_file <- file.path(tmp_dir, "beagle_output")
  if (production())
    .async_update_status(
      progress = 5L,
      context = "Generating input files",
      category = "inProgress",
      verbose = verbose()
    )
  individuals <- rownames(M)
  if (phase == TRUE)
    sepsig <- "|"
  else
    sepsig <- "/"
  class(M) <- "character"
  M <- as.data.table(M)
  M <- transpose(M)
  s00 <- paste("0", "0", sep = sepsig)
  s01 <- paste("0", "1", sep = sepsig)
  s11 <- paste("1", "1", sep = sepsig)
  s10 <- paste("1", "0", sep = sepsig)
  replacements <- c("0", "1",  "1", "2")
  names(replacements) <- c(s00, s01, s10, s11)
  repl_fun <- function(x, replacements) names(replacements)[chmatch(x, replacements)]
  M[, (names(M)) := lapply(.SD, repl_fun, replacements), .SDcols = names(M)]
  M <- cbind(
    data.table(
      CHROM = paste("chr", map$chrom, sep = ""),
      POS = formatC(map$pos, format = "f", digits = 0),
      ID = map$marker,
      REF = allele$ref,
      ALT = allele$alt,
      QUAL = ".",
      FILTER = "PASS",
      INFO = ".",
      FORMAT = "GT",
      stringsAsFactors = FALSE),
    M)
  vcf_header <- c(
    "##fileformat=VCFv4.1",
    paste("##filedate=", Sys.Date(), sep = ""),
    '##source="writeVCF of function xxx"',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste0("#", paste(colnames(M), collapse = "\t"))
  )
  writeLines(vcf_header, con = input_file)
  if (message) {
    message("Creating temporary VCF file in: ", input_file)
  }
  fwrite(x = M, file = input_file, quote = FALSE, append = TRUE,
    sep = "\t", na = paste(".", ".", sep = sepsig), row.names = FALSE,
    col.names = FALSE)
  untracemem(M)
  rm(M)
  if (production())
    .async_update_status(
      progress = 15L,
      context = "Executing Beagle",
      category = "inProgress",
      verbose = verbose()
    )
  cellipsis <- function(...) {
    ellipsis <- list(...) |> lapply(as.character) |> lapply(tolower)
    if (length(ellipsis) == 0)
    return(NULL)
    else
    paste0(names(ellipsis), "=", ellipsis, collapse = " ")
  }
  ellipsis <- cellipsis(...)
  beagle_call <- paste0(
    "java -jar ",
    beagle_path(),
    " gt=", input_file,
    " nthreads=", threads,
    " seed=", seed,
    " out=", output_file,
    " ",
    ellipsis
  )
  if (message) {
    message("Running Beagle...")
    if (!stdout) message("Note: to print Beagle log, set `stdout = TRUE`.")
  }
  output <- system(beagle_call,
    ignore.stdout = !stdout,
    ignore.stderr = TRUE) == 0
  log <- readLines(file.path(tmp_dir, "beagle_output.log"))
  if (!output) {
    warning("Beagle failed to execute. ",
      "Check retuned object for additional information.")
    if (keep.files) {
      warning("Temporary files kept for auditing in: ", tmp_dir)
    } else {
      warning("Temporary files were removed. To allow auditing set use",
        " `keep.files = TRUE`.")
      unlink(tmp_dir, recursive = TRUE)
    }
    return(log)
  }
  if (production())
    .async_update_status(
      progress = 85L,
      context = "Preparing output",
      category = "inProgress",
      verbose = verbose()
    )
  beagle_result <- fread(
    paste0(output_file, ".vcf.gz"),
    stringsAsFactors = FALSE)
  markers <- beagle_result$ID
  beagle_result[, 1:9 := NULL]
  replacements <- c("0" = "0|0", "1" = "0|1", "1" = "1|0", "2" = "1|1")
  beagle_result[,
  (names(beagle_result)) := lapply(.SD, repl_fun, replacements),
  .SDcols = names(beagle_result)]
  beagle_result <- t(beagle_result)
  class(beagle_result) <- "integer"
  if (!keep.files)
    unlink(tmp_dir, recursive = TRUE)
  else
    message("Temporary files kept for auditing in: ", tmp_dir)
  if (production())
    .async_update_status(
      progress = 95L,
      context = "Saving results",
      category = "inProgress",
      verbose = verbose()
    )
  structure(
    beagle_result,
    class = c("imputed", class(beagle_result)),
    dimnames = list(individuals, markers),
    log = log
  )
}
