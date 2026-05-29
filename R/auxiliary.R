#' Finds Beagle installation path
#'
#' @return A character string with path to Beagle.
#' @keywords internal
beagle_path <- function() {
  pkg_dir <- find.package("ASRimpute")
  beagle_env <- Sys.getenv("BEAGLE_JAR_PATH")
  if (nchar(beagle_env) > 0) {
    Sys.getenv("BEAGLE_JAR_PATH")
  } else {
    file.path(pkg_dir, "java", dir(file.path(pkg_dir, "java"))[1])
  }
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
  file_check <- file.access(beagle_path) == 0
  if (!file_check) {
    get(action)("Beagle not found. Set path as: ",
      "`Sys.setenv('BEAGLE_JAR_PATH' = 'path/to/beagle.jar')")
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
