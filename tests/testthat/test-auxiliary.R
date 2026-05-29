test_that("auxiliary simple call", {
  expect_no_error(
   beagle_path()
   )
  expect_no_error(
    lib_check(action = "stop", silent = FALSE)
  )
  expect_no_error(
    lib_check(action = "warning", silent = FALSE)
  )
  expect_no_error(
    lib_check(action = "message", silent = FALSE)
  )
  expect_no_error(
    lib_check(action = "stop", silent = TRUE)
  )
  expect_no_error(
    lib_check(action = "warning", silent = TRUE)
  )
  expect_no_error(
    lib_check(action = "message", silent = TRUE)
  )
  expect_no_error(
    verbose()
  )
  expect_no_error(
    production()
  )
  expect_no_error(
    inspect()
  )
  expect_type(beagle_path(), "character")
  expect_type(verbose(), "logical")
  expect_type(production(), "logical")
  expect_type(inspect(), "logical")
})
