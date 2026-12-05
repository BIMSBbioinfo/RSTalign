test_that("the toy point clouds are x/y data frames in micrometers", {
  for (d in list(pc_source, pc_target)) {
    expect_s3_class(d, "data.frame")
    expect_identical(names(d), c("x", "y"))
    expect_true(all(is.finite(as.matrix(d))))
    expect_gt(nrow(d), 5000)
  }
})
