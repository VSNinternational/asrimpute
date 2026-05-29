test_that("impute.misses no error", {
  expect_no_error(
    impute.misses(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  out <- impute.misses(M.ref = M.ref, M.miss = M.miss, M.imp = M.imp)
  expect_named(out, c("markers", "individuals"))
})
test_that("test traps on impute.misses", {
  expect_error(
    impute.misses(
      M.ref = NA,
      M.miss = M.miss,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.misses(
      M.ref = M.ref,
      M.miss = NA,
      M.imp = M.imp
    )
  )
  expect_error(
    impute.misses(
      M.ref = M.ref,
      M.miss = M.miss,
      M.imp = NA
    )
  )
  expect_error(
    impute.misses(
      M.ref = M.ref,
      M.miss = M.miss[1:10, 1:100],
      M.imp = M.imp[1:5, 1:50]
    )
  )
})
