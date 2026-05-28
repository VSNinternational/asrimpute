test_that("ASRimpute:::filter.markers simple call", {
 expect_no_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = 1,
     sample.size = 1000,
     seed = 123,
     message = TRUE
     )
   )
 expect_no_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = NULL,
     call.rate = 1,
     sample.size = 1000,
     seed = 123,
     message = FALSE
   )
 )
 out <- ASRimpute:::filter.markers(
   M = geno.sealice,
   map = map.sealice,
   call.rate = 1,
   sample.size = 1000,
   seed = 123,
   message = FALSE
 )
 expect_named(out, c("M", "map"))
})
####################################
test_that("test traps on ASRimpute:::filter.markers", {
 expect_error(
   ASRimpute:::filter.markers(
     M = NA,
     map = map.sealice,
     call.rate = 1,
     sample.size = 1000,
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = NA,
     call.rate = 1,
     sample.size = 1000,
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = "1",
     sample.size = 1000,
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = 1.1,
     sample.size = 1000,
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = 1,
     sample.size = "1000",
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = 1,
     sample.size = 100000,
     seed = 123
     )
 )
 expect_error(
   ASRimpute:::filter.markers(
     M = geno.sealice,
     map = map.sealice,
     call.rate = 1,
     sample.size = 1000,
     seed = "123"
     )
 )
})
