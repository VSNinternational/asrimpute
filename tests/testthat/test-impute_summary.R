test_that("impute.summary no error", {
  expect_no_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      message = TRUE
    )
  )
  expect_no_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      message = FALSE
    )
  )
  out <- impute.summary(M.ref = M.ref, M.miss = M.miss, M.imp = M.imp, message = FALSE)
  expect_true(all(
    c("missingness", "summary_imputed", "jaccard", "correlation", "mae",
      "confusion", "p.confusion") %in% names(out)
  ))
})
## impute.summary traps
test_that("test traps on impute.summary", {
  expect_error(
    impute.summary(
      M.ref = NA,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = NA,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = NA
    )
  )
  expect_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = M.miss[1:10, 1:100],
      M.imp = M.imp[1:5, 1:50]
    )
  )
  expect_error(
    impute.summary(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      message = NA
    )
  )
})
