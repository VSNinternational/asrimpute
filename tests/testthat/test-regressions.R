## Regression tests for bugs fixed after the 2026-11 review (section A).
beagle_available <- function() {
  tryCatch({ lib_check("stop", silent = TRUE); TRUE }, error = function(e) FALSE)
}
M_complete <- M.ref
M_complete[is.na(M_complete)] <- 0
M_masked <- delete.random(M_complete, p.miss = 0.2, seed = 1, message = FALSE)
test_that("A1: summary_imputed frequencies match the imputed values", {
  M_imp <- impute.naive(M_masked, method = "mode", message = FALSE)
  out <- impute.summary(M_complete, M_masked, M_imp, message = FALSE)
  masked <- is.na(M_masked)
  for (state in rownames(out$summary_imputed)) {
    expect_equal(
      unname(out$summary_imputed[state, "imputed"]),
      round(mean(M_imp[masked] == as.numeric(state)), 4)
    )
    expect_equal(
      unname(out$summary_imputed[state, "reference"]),
      round(mean(M_complete[masked] == as.numeric(state)), 4)
    )
  }
})
test_that("A2: test.impute labels methods by name", {
  out <- suppressMessages(test.impute(
    M = M_complete, map = NULL, seed = 1, p.miss = 0.1,
    methods = c("mean", "mode", "beagle_map"), message = FALSE
  ))
  expect_named(out$results[["0.1"]], c("mean", "mode"))
  expect_setequal(out$summary$jaccard$method, c("mean", "mode"))
  expect_false(anyNA(out$summary$jaccard$value))
})
test_that("A4: markers with no observed values stay NA with a warning", {
  M_na_col <- M_complete[, 1:5]
  M_na_col[, 3] <- NA
  for (method in c("mean", "mode")) {
    expect_warning(
      out <- impute.naive(M_na_col, method = method, message = FALSE),
      "no observed values"
    )
    expect_true(all(is.na(out[, 3])))
    expect_false(anyNA(out[, -3]))
  }
})
test_that("A5: mean imputation returns rounded column means", {
  out <- impute.naive(M_masked, method = "mean", message = FALSE)
  expected <- round(colMeans(M_masked, na.rm = TRUE))
  masked <- which(is.na(M_masked), arr.ind = TRUE)
  expect_equal(unname(out[masked]), unname(expected[masked[, 2]]))
})
test_that("A6/A7: integer seeds work and the global RNG is left untouched", {
  expect_no_error(delete.random(M_complete, 0.1, seed = 1L, message = FALSE))
  expect_identical(
    delete.random(M_complete, 0.1, seed = 5L, message = FALSE),
    delete.random(M_complete, 0.1, seed = 5, message = FALSE)
  )
  set.seed(99); a <- runif(1)
  set.seed(99)
  invisible(delete.random(M_complete, 0.1, seed = 5, message = FALSE))
  invisible(filter.markers(M_complete, sample.size = 10, seed = 5, message = FALSE))
  b <- runif(1)
  expect_identical(a, b)
})
test_that("A8/A9/A10: impute.plot works namespaced, on small matrices, and checks names", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scattermore")
  M_imp <- impute.naive(M_masked, method = "mode", message = FALSE)
  expect_s3_class(impute.plot(M_complete, M_masked, M_imp), "ggplot")
  expect_s3_class(
    impute.plot(M_complete[1:4, 1:4], M_masked[1:4, 1:4], M_imp[1:4, 1:4]),
    "ggplot"
  )
  M_bad <- M_imp
  rownames(M_bad) <- rev(rownames(M_bad))
  expect_error(impute.plot(M_complete, M_masked, M_bad), "do not match")
})
test_that("A11: filter.markers keeps a matrix when sampling one marker", {
  out <- filter.markers(M_complete, sample.size = 1, seed = 1, message = FALSE)
  expect_true(is.matrix(out$M))
  expect_equal(dim(out$M), c(nrow(M_complete), 1L))
})
test_that("A12: impute.beagle errors (not returns the log) when Beagle fails", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  expect_error(
    impute.beagle(M_masked, message = FALSE, bogus = 1),
    "Beagle failed to execute"
  )
})
test_that("A13: impute.beagle rejects values other than 0, 1, 2", {
  M_dec <- M_masked
  M_dec[1, 1] <- 0.5
  expect_error(impute.beagle(M_dec, message = FALSE), "0, 1, 2 or NA")
})
test_that("A14: a chromosome with a single marker gives an accurate error", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  map_one <- map_reference
  map_one$chrom[nrow(map_one)] <- 99L
  expect_error(
    impute.beagle(M_masked, map = map_one, message = FALSE),
    "at least two markers"
  )
})
test_that("A15: imputed output does not inherit the delete.random class", {
  out <- impute.naive(M_masked, method = "mode", message = FALSE)
  expect_false(inherits(out, "delete.random"))
  expect_s3_class(out, "imputed")
})
## Section B: Beagle wrapper robustness.
test_that("B1: dummy map is evenly spaced and respects the VCF position limit", {
  dm <- ASRimpute:::dummy_map(paste0("m", 1:10), spacing = 1e5)
  expect_equal(dm$pos, (1:10) * 1e5)
  expect_true(all(dm$chrom == 1L))
  dm_big <- ASRimpute:::dummy_map(paste0("m", 1:30001), spacing = 1e5)
  expect_true(max(dm_big$pos) <= .Machine$integer.max)
  expect_true(all(table(dm_big$chrom) >= 2))
  expect_false(is.unsorted(order(dm_big$chrom, dm_big$pos)))
})
test_that("B2: a cM column is passed to Beagle as a genetic map", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  map_cm <- map_reference
  map_cm$cM <- map_cm$pos / 1e6
  out <- impute.beagle(M_masked, map = map_cm, seed = 1, message = FALSE)
  expect_false(anyNA(out))
  expect_true(any(grepl("map=", attr(out, "log"))))
  bad_cm <- map_cm
  bad_cm$cM <- rev(bad_cm$cM)
  expect_error(impute.beagle(M_masked, map = bad_cm, message = FALSE), "must not decrease")
})
test_that("B3: unsorted input gives the same result in the original column order", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  shuffle <- sample(ncol(M_masked))
  M_shuffled <- M_masked[, shuffle]
  map_shuffled <- map_reference[shuffle, ]
  out_sorted <- impute.beagle(M_masked, map = map_reference, seed = 1, message = FALSE, nthreads = 1)
  out_shuffled <- impute.beagle(M_shuffled, map = map_shuffled, seed = 1, message = FALSE, nthreads = 1)
  expect_identical(colnames(out_shuffled), colnames(M_shuffled))
  expect_identical(unclass(out_shuffled)[, colnames(M_masked)][,], unclass(out_sorted)[,])
})
test_that("B4/B9: Java errors are reported and temporary files are removed", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  wd <- file.path(tempfile("wd"), "dir with space")
  expect_error(
    impute.beagle(M_masked, workingdir = wd, message = FALSE, bogus = 1),
    "unrecognized parameter"
  )
  expect_length(list.files(wd), 0)
  out <- impute.beagle(M_masked, workingdir = wd, message = FALSE)
  expect_equal(dim(out), dim(M_masked))
  expect_length(list.files(wd), 0)
})
test_that("B3: non-contiguous chromosomes are sorted before calling Beagle", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  map_mixed <- data.frame(
    marker = colnames(M_masked),
    chrom = rep(1:2, length.out = ncol(M_masked)),
    pos = seq_len(ncol(M_masked)) * 1000L
  )
  out <- impute.beagle(M_masked, map = map_mixed, message = FALSE)
  expect_identical(colnames(out), colnames(M_masked))
  expect_false(anyNA(out))
})
test_that("B5: Beagle parameters keep their case; reserved ones are refused", {
  args <- ASRimpute:::beagle_args(em = FALSE, excludemarkers = "C:/Data/EXCL.txt", ne = 1e5)
  expect_true(any(grepl("em=false", args)))
  expect_true(any(grepl("excludemarkers=C:/Data/EXCL.txt", args, fixed = TRUE)))
  expect_true(any(grepl("ne=100000", args)))
  expect_true(any(grepl("nthreads=1", ASRimpute:::beagle_args(nthreads = 1))))
  expect_error(ASRimpute:::beagle_args(map = "x.map"), "cannot be passed")
  expect_error(ASRimpute:::beagle_args("true"), "must be named")
})
test_that("B6: temporary folders are unique", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  wd <- tempfile("wd")
  out <- impute.beagle(M_masked, workingdir = wd, keep.files = TRUE, message = FALSE)
  out <- impute.beagle(M_masked, workingdir = wd, keep.files = TRUE, message = FALSE)
  expect_length(list.dirs(wd, recursive = FALSE), 2)
})
test_that("B7: java.mem is validated and used", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  expect_error(impute.beagle(M_masked, java.mem = "lots", message = FALSE), "java.mem")
  out <- impute.beagle(M_masked, java.mem = "512m", message = FALSE)
  command <- grep("Command line: java -Xmx", attr(out, "log"), value = TRUE)
  heap_mb <- as.numeric(sub(".*-Xmx([0-9]+)m.*", "\\1", command))
  expect_true(heap_mb <= 512)
})
test_that("B8: inputs are validated before running Beagle", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  M_dup <- M_masked
  colnames(M_dup)[2] <- colnames(M_dup)[1]
  expect_error(impute.beagle(M_dup, message = FALSE), "unique")
  M_space <- M_masked
  rownames(M_space)[1] <- "ind 1"
  expect_error(impute.beagle(M_space, message = FALSE), "whitespace")
  expect_error(
    impute.beagle(M_masked, allele = data.frame(ref = "A", alt = "C"), message = FALSE),
    "one row per marker"
  )
  same <- data.frame(ref = rep("A", ncol(M_masked)), alt = rep("A", ncol(M_masked)))
  expect_error(impute.beagle(M_masked, allele = same, message = FALSE), "must differ")
  map_na <- map_reference
  map_na$pos[1] <- NA
  expect_error(impute.beagle(M_masked, map = map_na, message = FALSE), "whole numbers")
  expect_error(impute.beagle(M_masked, seed = 1.5, message = FALSE), "single whole number")
})
test_that("B11: beagle_path prefers the environment variable and returns a .jar", {
  path <- ASRimpute:::beagle_path()
  expect_type(path, "character")
  if (!is.na(path)) expect_match(path, ".jar", fixed = TRUE)
  old_env <- Sys.getenv("BEAGLE_JAR_PATH")
  Sys.setenv(BEAGLE_JAR_PATH = "custom/beagle.jar")
  on.exit(Sys.setenv(BEAGLE_JAR_PATH = old_env))
  expect_identical(ASRimpute:::beagle_path(), "custom/beagle.jar")
  expect_error(install.beagle(version = "not-a-jar"), "Beagle JAR file name")
})
## Section C: evaluation metrics.
small_ref <- matrix(
  c(0, 1, 2, 2,  1, 1, 0, 2,  2, NA, 0, 1), 4, 3,
  dimnames = list(paste0("i", 1:4), paste0("m", 1:3))
)
small_miss <- small_ref
small_miss[cbind(c(1, 2, 3, 2, 4), c(1, 1, 2, 3, 3))] <- NA
small_imp <- small_ref
small_imp[1, 1] <- 0
small_imp[2, 1] <- 2
small_imp[3, 2] <- 0
small_imp[2, 3] <- 1
small_imp[4, 3] <- NA
test_that("C1/C3: concordance and jaccard use only evaluable masked values", {
  out <- impute.summary(small_ref, small_miss, small_imp, message = FALSE)
  expect_equal(out$concordance, 0.5)
  expect_equal(out$jaccard, round(2 / (2 * 4 - 2), 4))
  expect_false(anyNA(out$confusion$reference))
})
test_that("C1/C2: impute.misses counts and denominators", {
  out <- impute.misses(small_ref, small_miss, small_imp)
  m1 <- out$markers[marker == "m1"]
  m3 <- out$markers[marker == "m3"]
  expect_equal(c(m1$n_added_na, m1$na_on_ref, m1$n_misses, m1$f_miss), c(2, 0, 1, 0.5))
  expect_equal(c(m3$n_added_na, m3$na_on_ref, m3$n_misses, m3$f_miss), c(1, 1, 1, 1))
  expect_false("m2" %in% out$markers$marker)
  i2 <- out$individuals[individual == "i2"]
  expect_equal(c(i2$n_added_na, i2$na_on_ref, i2$n_misses, i2$f_miss), c(1, 1, 1, 1))
  expect_setequal(out$individuals$individual, c("i2", "i4"))
})
test_that("C4: concordance by reference genotype class", {
  out <- impute.summary(small_ref, small_miss, small_imp, message = FALSE)
  expect_equal(out$concordance.class, c("0" = 1, "1" = 0))
})
test_that("C5: per-marker r2 rules", {
  expect_equal(ASRimpute:::marker_r2(c(0, 1, 2), c(0, 1, 2)), 1)
  expect_equal(ASRimpute:::marker_r2(c(0, 1, 2), c(1, 1, 1)), 0)
  expect_true(is.na(ASRimpute:::marker_r2(c(1, 1, 1), c(0, 1, 2))))
  expect_true(is.na(ASRimpute:::marker_r2(1, 1)))
  M_imp <- impute.naive(M_masked, method = "mode", message = FALSE)
  out <- impute.summary(M_complete, M_masked, M_imp, message = FALSE)
  expect_equal(out$r2, 0)
  expect_s3_class(out$r2.maf, "data.frame")
  expect_named(out$r2.maf, c("maf.bin", "n.markers", "r2", "concordance"))
  expect_true(sum(out$r2.maf$n.markers) > 0)
})
test_that("C6: test.impute replicates report mean and sd", {
  out <- suppressMessages(test.impute(
    M = M_complete, seed = 1, p.miss = c(0.1, 0.2),
    methods = c("mean", "mode"), reps = 2, message = FALSE
  ))
  expect_named(out$summary, c("concordance", "correlation", "jaccard", "mae", "r2"))
  conc <- out$summary$concordance
  expect_equal(nrow(conc), 4)
  expect_true(all(conc$n.reps == 2))
  expect_false(anyNA(conc$sd))
  expect_named(out$results[["0.1"]], c("rep1", "rep2"))
  expect_named(out$results[["0.1"]][["rep1"]], c("mean", "mode"))
  rep_values <- c(
    out$results[["0.1"]][["rep1"]][["mean"]][["metrics"]][["concordance"]],
    out$results[["0.1"]][["rep2"]][["mean"]][["metrics"]][["concordance"]]
  )
  expect_equal(conc[conc$p.miss == 0.1 & conc$method == "mean", "value"], round(mean(rep_values), 4))
  single <- suppressMessages(test.impute(
    M = M_complete, seed = 1, p.miss = 0.1,
    methods = "mean", message = FALSE
  ))
  expect_named(single$results[["0.1"]], "mean")
  expect_true(is.na(single$summary$concordance$sd))
})
test_that("C7: panel masking hides the same markers for a subset of individuals", {
  out <- delete.random(M_complete, p.miss = 0.2, by = "panel", p.ind = 0.4, seed = 1, message = FALSE)
  masked_rows <- which(rowSums(is.na(out)) > 0)
  expect_length(masked_rows, round(0.4 * nrow(M_complete)))
  masked_cols <- lapply(masked_rows, function(i) which(is.na(out[i, ])))
  expect_true(all(vapply(masked_cols, identical, logical(1), masked_cols[[1]])))
  expect_equal(mean(is.na(out)), 0.2, tolerance = 0.02)
  expect_error(delete.random(M_complete, p.miss = 0.5, by = "panel", p.ind = 0.4), "smaller than")
  expect_identical(
    delete.random(M_complete, p.miss = 0.1, seed = 3, message = FALSE),
    delete.random(M_complete, p.miss = 0.1, seed = 3, message = FALSE, by = "cell")
  )
})
test_that("C8: test.method rejects p.miss = 1 like delete.random", {
  expect_error(
    ASRimpute:::test.method(M = M_complete, p.miss = 1, methods = "mean", message = FALSE),
    "between 0 and 1"
  )
})
## Section D: speed and memory (results must match the previous implementations).
old_mode <- function(M) {
  apply(M, 2, function(x) {
    if (all(is.na(x))) return(NA_real_)
    as.numeric(names(which.max(table(x, useNA = "no"))))
  })
}
test_that("D: vectorised mode matches the table-based mode, including ties", {
  M_tie <- M_masked[, 1:50]
  M_tie[, 1] <- c(rep(0, 7), rep(2, 7), NA)
  M_tie[, 2] <- NA
  expect_equal(unname(ASRimpute:::column_modes(M_tie)), unname(old_mode(M_tie)))
  M_other <- M_tie
  M_other[1, 3] <- 0.5
  expect_equal(unname(ASRimpute:::column_modes(M_other)), unname(old_mode(M_other)))
})
test_that("D: delete.random masks are unchanged for a given seed", {
  old_delete <- function(M, p.miss, seed) {
    missing_mask <- is.na(M)
    k <- round(length(M) * (p.miss - mean(missing_mask)))
    idx <- which(!missing_mask, arr.ind = TRUE, useNames = FALSE)
    set.seed(seed)
    idx <- idx[sample(seq_len(nrow(idx)), k, replace = FALSE), , drop = FALSE]
    M[idx] <- NA
    M
  }
  for (M_input in list(M_complete, M.ref)) {
    new <- delete.random(M_input, p.miss = 0.2, seed = 11, message = FALSE)
    expect_identical(is.na(unclass(new)), is.na(old_delete(M_input, 0.2, 11)))
  }
})
test_that("D: impute.hits rows and columns match arr.ind positions", {
  M_imp <- impute.naive(M_masked, "mode", message = FALSE)
  hits <- impute.hits(M_complete, M_masked, M_imp)
  expected <- which(is.na(M_masked), arr.ind = TRUE, useNames = FALSE)
  expect_identical(cbind(hits$row, hits$col), expected)
})
test_that("D: test.method metrics equal impute.summary on the same mask", {
  out <- suppressMessages(ASRimpute:::test.method(
    M = M_complete, seed = 4, p.miss = 0.1, methods = c("mean", "mode"), message = FALSE
  ))
  masked <- delete.random(M_complete, p.miss = 0.1, seed = 4, message = FALSE)
  expected <- impute.summary(
    M_complete, masked, impute.naive(masked, "mode", message = FALSE), message = FALSE
  )
  expect_equal(out$mode$metrics, expected)
  expect_named(out, c("mean", "mode"))
})
test_that("D: VCF written in several blocks equals one block", {
  map_d <- ASRimpute:::dummy_map(colnames(M_masked), 1e5)
  allele_d <- data.frame(ref = rep("G", ncol(M_masked)), alt = rep("C", ncol(M_masked)))
  order_d <- seq_len(ncol(M_masked))
  one <- tempfile(fileext = ".vcf")
  many <- tempfile(fileext = ".vcf")
  ASRimpute:::write_vcf(M_masked, order_d, map_d, allele_d, FALSE, one)
  ASRimpute:::write_vcf(M_masked, order_d, map_d, allele_d, FALSE, many, block_cells = 7 * nrow(M_masked))
  vcf <- readLines(many)
  expect_identical(vcf[-2], readLines(one)[-2])
  expect_length(vcf, 5 + ncol(M_masked))
  first <- strsplit(vcf[6], "\t")[[1]]
  expected <- c("0/0", "0/1", "1/1")[M_masked[, 1] + 1]
  expected[is.na(expected)] <- "./."
  expect_identical(first[-(1:9)], expected)
})
test_that("D: reading Beagle output ignores extra FORMAT fields (gp = TRUE)", {
  skip_if_not(beagle_available(), "Java or Beagle not available")
  plain <- impute.beagle(M_masked, seed = 1, message = FALSE, nthreads = 1)
  with_gp <- impute.beagle(M_masked, seed = 1, message = FALSE, gp = TRUE, nthreads = 1)
  expect_identical(unclass(with_gp)[, ], unclass(plain)[, ])
})
## Section E: API consistency and argument checks.
test_that("E: logical arguments must be a single TRUE or FALSE", {
  expect_error(impute.naive(M_masked, message = NA), "single TRUE or FALSE")
  expect_error(delete.random(M_complete, 0.1, message = c(TRUE, FALSE)), "single TRUE or FALSE")
  expect_error(impute.summary(M_complete, M_masked, M_masked, message = "yes"), "single TRUE or FALSE")
  expect_error(impute.plot(M_complete, M_masked, plot = NA), "single TRUE or FALSE")
  expect_error(impute.hits(M_complete, M_masked, M_masked, names = NA), "single TRUE or FALSE")
})
test_that("E: numeric arguments are checked for length, NA and range", {
  expect_error(delete.random(M_complete, p.miss = NA_real_), "between 0 and 1")
  expect_error(delete.random(M_complete, p.miss = c(0.1, 0.2)), "between 0 and 1")
  expect_error(delete.random(M_complete, 0.1, seed = c(1, 2)), "single whole number")
  expect_error(filter.markers(M_complete, call.rate = NA_real_), "single value between 0 and 1")
  expect_error(filter.markers(M_complete, sample.size = 1.5), "single whole number")
  expect_error(test.impute(M = M_complete, p.miss = c(0.1, 0.1), methods = "mean"), "distinct")
  expect_error(test.impute(M = M_complete, p.miss = c(0.1, NA), methods = "mean"), "between 0 and 1")
})
test_that("E: test.impute default p.miss is 0.1, as documented", {
  out <- suppressMessages(test.impute(M = M_complete, seed = 1, methods = "mean", message = FALSE))
  expect_named(out$results, "0.1")
})
test_that("E: threads is no longer an argument", {
  expect_false("threads" %in% names(formals(impute.naive)))
  expect_false("threads" %in% names(formals(impute.beagle)))
  expect_false("threads" %in% names(formals(test.impute)))
  expect_false("threads" %in% names(formals(ASRimpute:::test.method)))
})
test_that("E: filter.markers is exported and accepts a cM column", {
  expect_true("filter.markers" %in% getNamespaceExports("ASRimpute"))
  map_cm <- map_reference
  map_cm$cM <- map_cm$pos / 1e6
  out <- filter.markers(M.ref, map = map_cm, sample.size = 10, seed = 1, message = FALSE)
  expect_identical(out$map$marker, colnames(out$M))
})
test_that("E: print.imputed shows the matrix without class or log attributes", {
  out <- impute.naive(M_masked[1:3, 1:3], message = FALSE)
  printed <- capture.output(print(out))
  expect_false(any(grepl("attr(", printed, fixed = TRUE)))
  expect_identical(capture.output(print(unclass(out)[, ])), printed)
})
test_that("E: Beagle's ne and err estimates are summarised from the log", {
  log <- c("Estimated ne:                  51", "Estimated err:                 2.2e-02",
           "Estimated ne:                  80", "Estimated err:                 1.0e-02")
  expect_identical(
    ASRimpute:::beagle_estimates(log),
    "Beagle estimated ne = 51 to 80 and err = 0.01 to 0.022 (over 2 windows)."
  )
  expect_null(ASRimpute:::beagle_estimates(c("no estimates here")))
})
