test_that("impute.hits no error", {
  expect_no_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_no_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      names = TRUE
    )
  )
  out <- impute.hits(M.ref = M.ref, M.miss = M.miss, M.imp = M.imp)
  expect_true("hit" %in% names(out))
})
## impute.hits traps
test_that("test traps on impute.hits", {
  expect_error(
    impute.hits(
      M.ref = NA,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = NA,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = NA
    )
  )
  expect_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp,
      names = "FALSE"
    )
  )
  expect_error(
    impute.hits(
      M.ref = M.ref,
      M.miss = M.miss[1:10, 1:100],
      M.imp = M.imp[1:5, 1:50]
    )
  )
})
