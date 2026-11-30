#' Imputation of SNP marker data with Beagle software
#'
#' @description
#' Performs genotype imputation using the software Beagle, which allows
#' for phasing genotypes and imputing ungenotyped markers.
#' This function has been implemented with Beagle 5.5; see
#' \code{\link{install.beagle}} to obtain it.
#'
#' This function takes a matrix of SNP marker data (and optionally map and allele
#' information) to generate a complete dataset with imputed values, facilitating
#' downstream genetic analysis.
#' The function allows for phased or unphased VCF output.
#'
#' @param M A matrix with SNP data of form \eqn{n \times p}, with \eqn{n}
#' individuals and \eqn{p} markers. Individual and marker names are assigned to
#' \code{rownames} and \code{colnames}, respectively, must be unique and must
#' not contain whitespace (marker names also not \code{;}). SNP data is coded as
#' 0, 1, 2, and \code{NA} (stored as integer or double); any other value
#' gives an error (default = \code{NULL}).
#' @param map (Optional) A data frame with the map information with \eqn{p}
#' rows, in the same order as the columns of \code{M}. The column names are:
#' "marker", "chrom" and "pos" (physical position in bp, a positive whole
#' number), plus an optional "cM" column with the genetic position. Rows do not
#' need to be sorted. Each chromosome needs at least two markers. Without a
#' "cM" column Beagle assumes 1 cM = 1 Mb; with it, a genetic map file is
#' passed to Beagle. Without input on map the function generates a dummy map
#' with markers evenly spaced \code{dummy.spacing} bp apart, in their column
#' order (default = \code{NULL}).
#' @param allele (Optional) A data frame with the reference and alternative
#' allele. The column names are: "ref" and "alt", with number of rows equal
#' to \eqn{p} (default = \code{NULL}).
#' @param phase If \code{TRUE} the VCF file will be phased using the '|'
#' format, otherwise it will be unphased using '/' (default = \code{FALSE}).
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
#' @param dummy.spacing Distance in bp between consecutive markers in the
#' dummy map used when \code{map = NULL}. With Beagle's 1 cM = 1 Mb default,
#' 100000 bp corresponds to 0.1 cM between markers (default = \code{1e5}).
#' @param java.mem (Optional) Maximum memory for Java, as a character string
#' such as \code{"8g"} or \code{"4000m"}, passed as \code{-Xmx}
#' (default = \code{NULL}, \emph{i.e.}, Java's default).
#' @param ... Further parameters that are passed to Beagle, see below for details.
#'
#' @return A matrix with the same dimensions, names and encoding as `M`, but
#' with missing values imputed according to input. If Beagle fails, an error
#' is raised that includes the Java error and the last lines of the Beagle log.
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
#' The parameters `gt`, `out`, `seed` and `map` are set by this
#' function and cannot be passed in `...` (use the "cM" column of `map` to
#' provide a genetic map).
#'
#' Beagle decides itself how many CPU cores to use (by default, all that are
#' available). To limit it, pass Beagle's `nthreads` parameter in `...`,
#' e.g. `nthreads = 1`.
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
#' @examplesIf !is.na(ASRimpute:::beagle_path())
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
  seed = -99999,
  workingdir = tempdir(),
  keep.files = FALSE,
  stdout = FALSE,
  message = TRUE,
  dummy.spacing = 1e5,
  java.mem = NULL,
  ...) {
  status_update(5L, "Preparing for imputation with Beagle")
  .argument_class(.data = M, .class = c("matrix", "array"))
  if (is.null(rownames(M)))
  stop("Individual names not assigned to rows of `M`.")
  if (is.null(colnames(M)))
  stop("Marker names not assigned to columns of `M`.")
  check_ids(rownames(M), "Individual names (rownames of `M`)", bad = "[[:space:]]")
  check_ids(colnames(M), "Marker names (colnames of `M`)", bad = "[[:space:];]")
  if (!all(M[!is.na(M)] %in% c(0, 1, 2)))
    stop("SNP data in `M` must be coded as 0, 1, 2 or NA; other values were found.")
  if (!is.null(map)) {
    .argument_class(.data = map, .class = "data.frame")
    map <- as.data.frame(map)
    if (!identical(names(map), c("marker", "chrom", "pos")) &&
      !identical(names(map), c("marker", "chrom", "pos", "cM")))
      stop("Column names on `map` must be: 'marker', 'chrom', and 'pos' ",
        "(optionally followed by 'cM').")
    if (!identical(as.character(map[["marker"]]), colnames(M)))
      stop("The 'marker' column in `map` must be identical to the column names in `M`.")
  }
  if (!is.null(allele)) {
    .argument_class(.data = allele, .class = "data.frame")
    allele <- as.data.frame(allele)
    if (!identical(names(allele), c("ref", "alt")))
    stop("Column names on `allele` must be: 'ref' and 'alt'.")
    if (nrow(allele) != ncol(M))
      stop("`allele` must have one row per marker (", ncol(M), " rows).")
    alleles <- c(as.character(allele$ref), as.character(allele$alt))
    if (anyNA(alleles) || any(alleles == "") || any(grepl("[[:space:],]", alleles)))
      stop("Alleles in `allele` must be non-empty and must not contain whitespace or commas.")
    if (any(as.character(allele$ref) == as.character(allele$alt)))
      stop("The 'ref' and 'alt' alleles must differ for every marker.")
  }
  check_whole(seed, "seed")
  check_whole(dummy.spacing, "dummy.spacing", min = 1, max = 1e9)
  if (!is.null(java.mem) &&
    !(is.character(java.mem) && length(java.mem) == 1 &&
      grepl("^[0-9]+[kKmMgG]$", java.mem)))
    stop("`java.mem` must be a single string such as \"8g\" or \"4000m\".")
  ellipsis <- beagle_args(...)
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
  check_flag(phase, "phase")
  check_flag(keep.files, "keep.files")
  check_flag(message, "message")
  check_flag(stdout, "stdout")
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
    map <- dummy_map(colnames(M), dummy.spacing)
  }
  check_map(map)
  lib_check(action = "stop", silent = TRUE)
  if (is.null(allele)) {
    if (message)
    message("The `allele` argument was not provided, creating dummy values.")
    allele <- data.frame(ref = rep("G", ncol(M)), alt = rep("C", ncol(M)))
  }
  marker_names <- colnames(M)
  marker_order <- order(map$chrom, map$pos)
  if (is.unsorted(marker_order)) {
    if (message)
    message("Sorting markers by chromosome and position for Beagle.")
    map <- map[marker_order, , drop = FALSE]
    allele <- allele[marker_order, , drop = FALSE]
  }
  tmp_dir <- tempfile("beagle_", tmpdir = workingdir)
  if (!dir.create(tmp_dir))
    stop("Could not create temporary directory: ", tmp_dir)
  if (!keep.files)
    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  input_file <- file.path(tmp_dir, "beagle_input.vcf")
  output_file <- file.path(tmp_dir, "beagle_output")
  status_update(5L, "Generating input files")
  individuals <- rownames(M)
  if (message) {
    message("Creating temporary VCF file in: ", input_file)
  }
  write_vcf(M, marker_order, map, allele, phase, input_file)
  rm(M)
  map_args <- NULL
  if ("cM" %in% names(map)) {
    map_file <- file.path(tmp_dir, "beagle_input.map")
    fwrite(
      data.table(
        paste0("chr", map$chrom), map$marker, map$cM,
        formatC(map$pos, format = "f", digits = 0)
      ),
      file = map_file, sep = "\t", quote = FALSE, col.names = FALSE
    )
    map_args <- shQuote(paste0("map=", map_file))
  }
  status_update(15L, "Executing Beagle")
  stderr_file <- file.path(tmp_dir, "beagle_stderr.txt")
  beagle_call <- c(
    if (!is.null(java.mem)) paste0("-Xmx", java.mem),
    "-jar", shQuote(beagle_path()),
    shQuote(paste0("gt=", input_file)),
    paste0("seed=", format(seed, scientific = FALSE)),
    shQuote(paste0("out=", output_file)),
    map_args,
    ellipsis
  )
  if (message) {
    message("Running Beagle...")
    if (!stdout) message("Note: to print Beagle log, set `stdout = TRUE`.")
  }
  status <- system2("java", beagle_call,
    stdout = if (stdout) "" else FALSE,
    stderr = stderr_file)
  log_file <- file.path(tmp_dir, "beagle_output.log")
  log <- if (file.exists(log_file)) readLines(log_file) else character(0)
  if (status != 0) {
    java_error <- if (file.exists(stderr_file)) readLines(stderr_file) else character(0)
    files_note <- if (keep.files) {
      paste0("Temporary files kept for auditing in: ", tmp_dir)
    } else {
      "To keep temporary files for auditing set `keep.files = TRUE`."
    }
    stop("Beagle failed to execute. ", files_note,
      "\nJava error:\n", paste(utils::head(java_error, 5), collapse = "\n"),
      "\nLast lines of the Beagle log:\n",
      paste(utils::tail(log, 15), collapse = "\n"),
      call. = FALSE)
  }
  status_update(85L, "Preparing output")
  vcf_out <- fread(
    paste0(output_file, ".vcf.gz"),
    skip = "#CHROM", colClasses = "character", sep = "\t")
  markers <- vcf_out[[3]]
  sample_columns <- names(vcf_out)[-(1:9)]
  phased_codes <- c("0|0", "0|1", "1|0", "1|1")
  phased_dosage <- c(0L, 1L, 1L, 2L)
  beagle_result <- matrix(NA_integer_, nrow = length(markers), ncol = length(sample_columns))
  for (j in seq_along(sample_columns)) {
    beagle_result[, j] <-
      phased_dosage[chmatch(substr(vcf_out[[sample_columns[j]]], 1L, 3L), phased_codes)]
    set(vcf_out, j = sample_columns[j], value = NULL)
  }
  rm(vcf_out)
  beagle_result <- t(beagle_result[match(marker_names, markers), , drop = FALSE])
  if (message) {
    estimates <- beagle_estimates(log)
    if (!is.null(estimates)) message(estimates)
  }
  if (keep.files)
    message("Temporary files kept for auditing in: ", tmp_dir)
  status_update(95L, "Saving results")
  structure(
    beagle_result,
    class = c("imputed", class(beagle_result)),
    dimnames = list(individuals, marker_names),
    log = log
  )
}
## Support functions.
#' Summarises Beagle's estimated ne and err from its log
#'
#' Beagle reports an estimated effective population size (ne) and allele
#' mismatch probability (err) for each window when \code{em = true} (its
#' default).
#'
#' @param log Character vector with the Beagle log.
#'
#' @return A one-line character summary, or \code{NULL} when the log has no
#' estimates (e.g. with \code{em = FALSE}).
#' @keywords internal
beagle_estimates <- function(log) {
  extract <- function(label) {
    lines <- grep(paste0("^Estimated ", label, ":"), log, value = TRUE)
    as.numeric(sub(paste0("^Estimated ", label, ":\\s*"), "", lines))
  }
  ne <- extract("ne")
  err <- extract("err")
  if (length(ne) == 0 || length(err) == 0) {
    return(NULL)
  }
  show <- function(x) {
    x <- signif(range(x), 3)
    if (x[1] == x[2]) format(x[1]) else paste(format(x[1]), "to", format(x[2]))
  }
  paste0(
    "Beagle estimated ne = ", show(ne), " and err = ", show(err),
    if (length(ne) > 1) paste0(" (over ", length(ne), " windows)"), "."
  )
}
#' Writes a SNP matrix as a VCF file for Beagle
#'
#' Markers are written in blocks of about \code{block_cells} genotypes, so the
#' character version of the data never exists for the whole matrix at once.
#'
#' @param M A SNP matrix (individuals in rows, markers in columns) coded as
#' 0, 1, 2 and \code{NA}.
#' @param marker_order Column indices of \code{M} in the order to be written.
#' @param map,allele Data frames already in \code{marker_order}.
#' @param phase If \code{TRUE} genotypes are written with '|', otherwise '/'.
#' @param file Path of the VCF file to create.
#' @param block_cells Approximate number of genotypes written per block.
#'
#' @return Invisible \code{NULL}.
#' @keywords internal
write_vcf <- function(M, marker_order, map, allele, phase, file, block_cells = 2e7) {
  sepsig <- if (phase) "|" else "/"
  genotype_codes <- c(
    paste("0", "0", sep = sepsig),
    paste("0", "1", sep = sepsig),
    paste("1", "1", sep = sepsig)
  )
  missing_code <- paste(".", ".", sep = sepsig)
  writeLines(c(
    "##fileformat=VCFv4.1",
    paste("##filedate=", Sys.Date(), sep = ""),
    '##source="ASRimpute::impute.beagle"',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    paste(
      c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", rownames(M)),
      collapse = "\t"
    )
  ), con = file)
  block_size <- max(1L, floor(block_cells / nrow(M)))
  for (block_start in seq(1L, ncol(M), by = block_size)) {
    block <- block_start:min(block_start + block_size - 1L, ncol(M))
    genotypes <- genotype_codes[t(M[, marker_order[block], drop = FALSE]) + 1L]
    genotypes[is.na(genotypes)] <- missing_code
    dim(genotypes) <- c(length(block), nrow(M))
    fwrite(
      x = cbind(
        data.table(
          CHROM = paste("chr", map$chrom[block], sep = ""),
          POS = formatC(map$pos[block], format = "f", digits = 0),
          ID = map$marker[block],
          REF = allele$ref[block],
          ALT = allele$alt[block],
          QUAL = ".",
          FILTER = "PASS",
          INFO = ".",
          FORMAT = "GT"
        ),
        as.data.table(genotypes)
      ),
      file = file, quote = FALSE, append = TRUE, sep = "\t",
      row.names = FALSE, col.names = FALSE
    )
  }
  invisible(NULL)
}
#' Builds a dummy map with evenly spaced markers
#'
#' Markers are placed \code{spacing} bp apart in their given order. When the
#' positions would exceed the VCF limit (2^31 - 1 bp), markers are split into
#' several pseudo-chromosomes of balanced size.
#'
#' @param marker_id Character vector with marker names.
#' @param spacing Distance in bp between consecutive markers.
#'
#' @return A data frame with columns \code{marker}, \code{chrom} and \code{pos}.
#' @keywords internal
dummy_map <- function(marker_id, spacing) {
  n <- length(marker_id)
  max_per_chrom <- floor((.Machine$integer.max - 1) / spacing)
  n_chrom <- ceiling(n / max_per_chrom)
  chrom <- ceiling(seq_len(n) * n_chrom / n)
  data.frame(
    marker = as.character(marker_id),
    chrom = as.integer(chrom),
    pos = stats::ave(seq_len(n), chrom, FUN = seq_along) * spacing
  )
}
#' Validates a Beagle map
#'
#' @param map A data frame with columns \code{marker}, \code{chrom}, \code{pos}
#' and optionally \code{cM}.
#'
#' @return Invisible; stops with an informative message on invalid input.
#' @keywords internal
check_map <- function(map) {
  if (anyNA(map$chrom) || any(grepl("[[:space:]]", map$chrom)))
    stop("The 'chrom' column in `map` must not contain NA or whitespace.")
  pos <- map$pos
  if (!is.numeric(pos) || anyNA(pos) || any(pos != round(pos)) ||
    any(pos < 1) || any(pos > .Machine$integer.max))
    stop("The 'pos' column in `map` must contain whole numbers (bp) between 1 and ",
      .Machine$integer.max, ".")
  if (!all(table(map[["chrom"]]) > 1))
    stop("Each chromosome in `map` must have at least two markers ",
      "(Beagle cannot process a chromosome with a single marker).")
  if ("cM" %in% names(map)) {
    if (!is.numeric(map$cM) || anyNA(map$cM))
      stop("The 'cM' column in `map` must be numeric without NA.")
    by_pos <- order(map$chrom, map$pos)
    decreasing <- tapply(map$cM[by_pos], map$chrom[by_pos], is.unsorted)
    if (any(decreasing))
      stop("Within each chromosome, 'cM' must not decrease as 'pos' increases.")
  }
  invisible()
}
#' Builds Beagle command-line arguments from \code{...}
#'
#' Logical values are converted to \code{true}/\code{false}; other values are
#' passed unchanged (file paths keep their case). Arguments set by
#' \code{impute.beagle} cannot be overridden.
#'
#' @param ... Named Beagle parameters.
#'
#' @return A character vector of quoted \code{name=value} arguments, or
#' \code{NULL}.
#' @keywords internal
beagle_args <- function(...) {
  args <- list(...)
  if (length(args) == 0)
    return(NULL)
  if (is.null(names(args)) || any(names(args) == ""))
    stop("All Beagle parameters passed in `...` must be named.")
  reserved <- intersect(names(args), c("gt", "out", "seed", "map"))
  if (length(reserved) > 0)
    stop("Beagle parameter(s) set by impute.beagle cannot be passed in `...`: ",
      paste(reserved, collapse = ", "),
      ". Use the function arguments, or the 'cM' column of `map` for a genetic map.")
  values <- vapply(args, function(x) {
    if (length(x) != 1)
      stop("Each Beagle parameter in `...` must be a single value.")
    if (is.logical(x) || toupper(x) %in% c("TRUE", "FALSE")) {
      tolower(as.character(x))
    } else {
      format(x, scientific = FALSE)
    }
  }, character(1))
  shQuote(paste0(names(args), "=", values))
}
