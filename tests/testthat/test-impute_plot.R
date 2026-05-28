library(ggplot2)
library(scattermore)
test_that("impute.plot no error", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("scattermore")
  expect_no_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_no_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = NULL
    )
  )
  expect_no_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      plot = FALSE,
      plot.data = TRUE
    )
  )
  out <- impute.plot(
    M.ref = M.ref,
    M.miss = M.miss,
    M.imp = M.imp,
    plot = FALSE,
    plot.data = TRUE
  )
  expect_true(all(c("row", "col", "colour") %in% names(out)))
})
## impute.plot traps
test_that("test traps on impute.plot", {
  expect_error(
    impute.plot(
      M.ref = NA,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = NA,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = NA
    )
  )
  expect_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      plot = FALSE,
      plot.data = FALSE
    )
  )
  expect_error(
    impute.plot(
      M.ref = M.ref,
      M.miss = NULL,
      M.imp = M.imp
    )
  )
})
