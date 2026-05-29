test_that("delete.random no error", {
  expect_no_error(
    delete.random(
      M = M_reference,
      p.miss = 0.1,
      seed = NULL,
      message = TRUE
      )
    )
  expect_no_error(
    delete.random(
      M = M_reference,
      p.miss = 0.1,
      seed = NULL,
      message = TRUE
    )
  )
  expect_no_error(
    delete.random(
      M = M_reference,
      p.miss = 0.1,
      seed = 123,
      message = FALSE
    )
  )
  M_with_na <- delete.random(
    M = M_reference,
    p.miss = 0.1,
    seed = 123,
    message = FALSE
  )
  expect_gt(sum(is.na(M_with_na)), 0)
})
#####################################
test_that("delete.random is reproducible with same seed", {
  res1 <- delete.random(
    M = M_reference,
    p.miss = 0.1,
    seed = 123,
    message = FALSE
  )
  res2 <- delete.random(
    M = M_reference,
    p.miss = 0.1,
    seed = 123,
    message = FALSE
  )
  expect_identical(res1, res2)
})
#####################################
test_that("test traps on delete.random", {
  expect_error(
    delete.random(
      M = NA,
      p.miss = 0.1,
      seed = 123
      )
  )
  expect_error(
    delete.random(
      M = M_reference,
      p.miss = "0.1",
      seed = 123
      )
  )
  expect_error(
    delete.random(
      M = M_reference,
      p.miss = 1.1,
      seed = 123
    )
  )
  expect_error(
    delete.random(
      M = M_reference,
      p.miss = 0.1,
      seed = "123"
      )
  )
  expect_error(
    delete.random(
      M = M_reference,
      p.miss = 0.1,
      seed = 123,
      message = "TRUE"
      )
  )
})