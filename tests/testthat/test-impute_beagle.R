test_that("impute.beagle no error", {
  skip_if_not(
    tryCatch({ lib_check("stop"); TRUE }, error = function(e) FALSE),
    "Java or Beagle not available; skipping impute.beagle tests"
  )
  expect_no_error(
    impute.beagle(
      M = M_NA,
      map = map_reference,
      allele = allele_f,
      phase = FALSE,
      threads = 1,
      seed = -99999,
      workingdir = tempdir(),
      keep.files = FALSE,
      stdout = FALSE,
      message = FALSE
    )
  )
  expect_no_error(
    impute.beagle(
      M = M_NA,
      map = map_reference,
      allele = allele_f,
      phase = TRUE,
      threads = 2,
      seed = 1,
      workingdir = tempdir(),
      keep.files = TRUE,
      stdout = TRUE,
      message = TRUE
    )
  )
  expect_no_error(
    impute.beagle(
      M = M_NA,
      map = NULL,
      allele = NULL,
      phase = TRUE,
      threads = 10,
      seed = 1,
      workingdir = tempdir(),
      keep.files = TRUE,
      stdout = TRUE,
      message = TRUE
    )
  )
  expect_no_error(
    impute.beagle(
      M = M_NA,
      map = NULL,
      allele = NULL,
      phase = FALSE,
      threads = 10,
      seed = 1,
      workingdir = tempdir(),
      keep.files = FALSE,
      stdout = FALSE,
      message = FALSE
    )
  )
  M_imputed <- impute.beagle(
    M = M_NA,
    map = map_reference,
    allele = allele_f,
    phase = FALSE,
    threads = 1,
    seed = 123,
    workingdir = tempdir(),
    keep.files = FALSE,
    stdout = FALSE,
    message = FALSE
  )
  expect_equal(sum(is.na(M_imputed)), 0)
})
#####################################
test_that("test traps on impute.beagle", {
  expect_error(
    impute.beagle(
      M = NA,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = NA,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NA,
      phase = FALSE,
      threads = 1,
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = "FALSE",
      threads = 1,
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = "1",
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      seed = "123",
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      seed = -99999,
      workingdir = NA,
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      seed = -99999,
      workingdir = tempdir(),
      stdout = "FALSE",
      keep.files = FALSE,
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      keep.files = "FALSE",
      message = FALSE
    )
  )
  expect_error(
    impute.beagle(
      M = geno.sealice,
      map = map.sealice,
      allele = NULL,
      phase = FALSE,
      threads = 1,
      keep.files = FALSE,
      message = "FALSE"
    )
  )
})
