test_that("test.impute no error", {
  expect_no_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      phase = FALSE,
      seed = 123,
      p.miss = 0.1,
      methods = c("mean", "mode", "beagle", "beagle_map"),
      stdout = FALSE,
      message = TRUE
    )
  )
  expect_no_error(
    test.impute(
      M = M_reference,
      map = NULL,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      message = TRUE
    )
  )
  out <- test.impute(
    M = M_reference,
    map = NULL,
    allele = NULL,
    seed = 123,
    p.miss = 0.1,
    message = FALSE
  )
  expect_named(out, c("summary", "results", "error_log"))
})
## test.impute traps
test_that("test traps on test.impute", {
  expect_error(
    test.impute(
      M = NA,
      map = map_reference,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = NA,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NA,
      seed = 123,
      p.miss = 0.1,
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      phase = "FALSE",
      seed = 123,
      p.miss = 0.1,
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      seed = "123",
      p.miss = 0.1,
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      seed = 123,
      p.miss = "0.1",
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      methods = "wrong",
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      stdout = "FALSE",
      message = TRUE
    )
  )
  expect_error(
    test.impute(
      M = M_reference,
      map = map_reference,
      allele = NULL,
      seed = 123,
      p.miss = 0.1,
      message = "TRUE"
    )
  )
})
