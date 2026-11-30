#' Finds Beagle installation path
#'
#' Looks, in order, at the \code{BEAGLE_JAR_PATH} environment variable, the
#' user folder used by \code{\link{install.beagle}}, and the \code{java}
#' folder of the installed package. Within a folder, the most recently
#' modified \code{.jar} file is used.
#'
#' @return A character string with path to Beagle, or \code{NA} if not found.
#' @keywords internal
beagle_path <- function() {
  beagle_env <- Sys.getenv("BEAGLE_JAR_PATH")
  if (nchar(beagle_env) > 0) {
    return(beagle_env)
  }
  folders <- c(
    beagle_user_dir(),
    file.path(find.package("ASRimpute"), "java")
  )
  for (folder in folders) {
    jars <- list.files(folder, pattern = "\\.jar$", full.names = TRUE)
    if (length(jars) > 0) {
      return(jars[which.max(file.mtime(jars))])
    }
  }
  NA_character_
}
#' User folder where Beagle is installed by \code{install.beagle}
#'
#' @return A character string with the folder path.
#' @keywords internal
beagle_user_dir <- function() {
  file.path(tools::R_user_dir("ASRimpute", which = "data"), "java")
}
#' Downloads and installs the Beagle software
#'
#' @description
#' Downloads the Beagle JAR file from the official Beagle website
#' (\url{https://faculty.washington.edu/browning/beagle/beagle.html}) into a
#' user folder (\code{tools::R_user_dir("ASRimpute", "data")}), so that it is
#' kept when \code{ASRimpute} is reinstalled or updated. Java (version 1.8 or
#' later) must be installed separately.
#'
#' Beagle is developed by Brian L. Browning and distributed under the GNU
#' General Public License v3; it is not part of \code{ASRimpute}.
#'
#' @param version A character string with the name of the Beagle JAR file to
#' download (default = \code{"beagle.27Feb25.75f.jar"}).
#' @param overwrite If \code{TRUE}, the file is downloaded again even if it
#' already exists (default = \code{FALSE}).
#'
#' @return Invisibly, the path to the installed JAR file.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' install.beagle()
#' }
install.beagle <- function(version = "beagle.27Feb25.75f.jar", overwrite = FALSE) {
  .argument_class(.data = version, .class = "character")
  check_flag(overwrite, "overwrite")
  if (length(version) != 1 || !grepl("^beagle\\.[[:alnum:].]+\\.jar$", version)) {
    stop("`version` must be a Beagle JAR file name such as 'beagle.27Feb25.75f.jar'.")
  }
  destination <- file.path(beagle_user_dir(), version)
  if (file.exists(destination) && !overwrite) {
    message("Beagle is already installed at: ", destination)
    return(invisible(destination))
  }
  dir.create(beagle_user_dir(), recursive = TRUE, showWarnings = FALSE)
  url <- paste0("https://faculty.washington.edu/browning/beagle/", version)
  temp_file <- tempfile(fileext = ".jar")
  on.exit(unlink(temp_file), add = TRUE)
  status <- tryCatch(
    utils::download.file(url, temp_file, mode = "wb", quiet = TRUE),
    error = function(e) conditionMessage(e)
  )
  if (!identical(status, 0L)) {
    stop("Could not download Beagle from ", url, ". ", if (is.character(status)) status)
  }
  if (!file.copy(temp_file, destination, overwrite = TRUE)) {
    stop("Could not copy Beagle to: ", destination)
  }
  message(
    "Beagle installed at: ", destination,
    "\nBeagle is distributed under the GNU GPL v3 (B. L. Browning)."
  )
  invisible(destination)
}
#' Checks Java and Beagle availability
#'
#' @param action A character indicating What to do if Java or Beagle are not found.
#' Options are: \code{"stop"} \code{"warning"}, and \code{"message"}
#' (default = \code{"stop"}).
#'
#' @return Invisible.
#' @keywords internal
lib_check <- function(action = c("stop", "warning", "message"), silent = FALSE) {
  action <- match.arg(action)
  java_check <- tryCatch(
    system2("java", "-version", stdout = TRUE, stderr = TRUE),
    error = function(e) e,
    warning = function(w) w
  )
  if (inherits(java_check, c("error", "warning"))) {
    get(action)("Java is not installed/not found.\n  ", conditionMessage(java_check))
  }
  if (!silent) {
    packageStartupMessage(
      "Java interpreter found:\n ",
      paste0(java_check, collapse = "\n ")
    )
  }
  beagle_path <- beagle_path()
  file_check <- !is.na(beagle_path) && file.access(beagle_path) == 0
  if (!file_check) {
    get(action)("Beagle not found. Install it with `install.beagle()`, or set ",
      "the path as: `Sys.setenv('BEAGLE_JAR_PATH' = 'path/to/beagle.jar')`")
  } else if (!silent) {
    packageStartupMessage("Beagle found at:\n ", beagle_path)
  }
  invisible()
}
#' Checks if verbose mode is requested (used for system debugging)
#'
#' @return Logical.
#' @keywords internal
verbose <-
  function() if (Sys.getenv("VERBOSE") == "TRUE") TRUE else FALSE
#' Checks if status updates are requested
#'
#' @return Logical.
#' @keywords internal
production <-
  function() if (Sys.getenv("PRODUCTION") == "TRUE") TRUE else FALSE
#' Sends a progress update when running in production mode
#'
#' @param progress An integer with the progress percentage.
#' @param context A character string describing the current step.
#'
#' @return Invisible.
#' @keywords internal
status_update <- function(progress, context) {
  if (production()) {
    .async_update_status(
      progress = progress,
      context = context,
      category = "inProgress",
      verbose = verbose()
    )
  }
  invisible()
}
#' Checks if debug messages are requested (for library development optimization).
#'
#' @return Logical.
#' @keywords internal
inspect <- function() {
  if (Sys.getenv("INSPECT") == "TRUE") TRUE else FALSE
}
#' Generates random string for working folders
#'
#' @return A character string.
#' @keywords internal
random_string <- function(n = 6) {
  string <- paste(c(sample(c(letters, LETTERS), 1), sample(c(
    0:9, letters, LETTERS
  ), n - 1, replace = TRUE)), collapse = "", sep = "")
  string
}
#' Evaluates an expression with a seed, restoring the user's RNG state
#'
#' @param seed A seed passed to \code{set.seed()}, or \code{NULL} to leave
#' the RNG untouched.
#' @param expr Expression to evaluate.
#'
#' @return The value of \code{expr}.
#' @keywords internal
with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(
    if (is.null(old_seed)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old_seed, envir = globalenv())
    }
  )
  set.seed(seed)
  expr
}
#' Checks that an argument is a single whole number
#'
#' @param x Value to check.
#' @param name Argument name used in the error message.
#' @param min,max Allowed range.
#'
#' @return Invisible; stops with an informative message otherwise.
#' @keywords internal
check_whole <- function(x, name, min = -Inf, max = Inf) {
  ok <- is.numeric(x) && length(x) == 1 &&
    !is.na(x) && x == round(x) && x >= min && x <= max
  if (!ok) {
    stop("`", name, "` must be a single whole number",
      if (is.finite(min) || is.finite(max)) paste0(" between ", min, " and ", max), ".")
  }
  invisible()
}
#' Checks that an argument is a single \code{TRUE} or \code{FALSE}
#'
#' @param x Value to check.
#' @param name Argument name used in the error message.
#'
#' @return Invisible; stops with an informative message otherwise.
#' @keywords internal
check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` must be a single TRUE or FALSE.")
  }
  invisible()
}
#' Checks that an argument is a single proportion strictly between 0 and 1
#'
#' @param x Value to check.
#' @param name Argument name used in the error message.
#' @param several If \code{TRUE}, a vector of proportions is accepted.
#'
#' @return Invisible; stops with an informative message otherwise.
#' @keywords internal
check_proportion <- function(x, name, several = FALSE) {
  if (!is.numeric(x) || length(x) == 0 || (!several && length(x) != 1) ||
    anyNA(x) || any(x <= 0 | x >= 1)) {
    stop("The argument '", name, "' must be numeric and between 0 and 1",
      if (several) " (one or more values)", ".")
  }
  invisible()
}
#' Checks that identifiers are unique and free of forbidden characters
#'
#' @param ids Character vector of identifiers.
#' @param label Description used in the error message.
#' @param bad Regular expression of forbidden characters.
#'
#' @return Invisible; stops with an informative message otherwise.
#' @keywords internal
check_ids <- function(ids, label, bad) {
  if (anyNA(ids) || any(ids == "")) {
    stop(label, " must not be empty or NA.")
  }
  if (anyDuplicated(ids)) {
    stop(label, " must be unique; duplicated: ",
      paste(utils::head(unique(ids[duplicated(ids)]), 5), collapse = ", "), ".")
  }
  if (any(grepl(bad, ids))) {
    stop(label, " must not contain whitespace",
      if (grepl(";", bad, fixed = TRUE)) " or ';'", "; e.g.: ",
      paste(utils::head(ids[grepl(bad, ids)], 3), collapse = ", "), ".")
  }
  invisible()
}
windows_short_path <- function(path) {
  if (.Platform$OS.type != "windows") {
    return(path)
  }
  short_path_name <- get("shortPathName", envir = asNamespace("utils"))
  short_path_name(path)
}
#' Checks that two matrices share row and column names
#'
#' @param M1,M2 Matrices whose \code{rownames} and \code{colnames} must match.
#'
#' @return Invisible; stops with an informative message if names differ.
#' @keywords internal
dimnames_match <- function(M1, M2) {
  name_m1 <- deparse(substitute(M1))
  name_m2 <- deparse(substitute(M2))
  if (!identical(rownames(M1), rownames(M2))) {
    stop(paste0("Row names of ", name_m1, " and ", name_m2, " do not match."))
  }
  if (!identical(colnames(M1), colnames(M2))) {
    stop(paste0("Column names of ", name_m1, " and ", name_m2, " do not match."))
  }
}
