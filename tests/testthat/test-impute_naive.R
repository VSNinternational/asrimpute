test_that("impute.naive no error", {
  expect_no_error(
    impute.naive(
      M = M_NA,
      method = "mean",
      threads = 1,
      message = TRUE
    )
  )
  expect_no_error(
    impute.naive(
      M = M_NA,
      method = "mode",
      threads = 1,
      message = FALSE
    )
  )
  M_imputed <- impute.naive(M = M_NA, method = "mean", threads = 1, message = FALSE)
  expect_equal(sum(is.na(M_imputed)), 0)
})
#####################################
test_that("test traps on impute.naive", {
  expect_error(
    impute.naive(
      M = NA,
      method = "mean"
    )
  )
  expect_error(
    impute.naive(
      M = NA,
      method = "mode"
    )
  )
  expect_error(
    impute.naive(
      M = M_NA,
      method = ""
    )
  )
  expect_error(
    impute.naive(
      M = M_NA,
      method = "mean",
      message = NA
    )
  )
})
