ref <- readRDS(test_path("fixtures", "rasterize-reference.rds"))

test_that("rasterize reproduces the Python package's rasterize", {
  # reference images: STalign.rasterize (STalign/_raster.py) on the same cells; the Python tests use
  # the same criterion, 1e-12 of the largest value
  for (cs in ref) {
    got <- do.call(rasterize, c(list(x = cs$x, y = cs$y, g = cs$g), cs$args))
    info <- cs$name
    expect_identical(got$x, cs$out$x, info = info)  # same pixel grid, to the last bit
    expect_identical(got$y, cs$out$y, info = info)
    want <- cs$out$M  # Python's image is (channels, rows, columns); one channel is a matrix here
    if (dim(want)[1L] == 1L) dim(want) <- dim(want)[-1L]
    expect_identical(dim(got$M), dim(want), info = info)
    expect_true(max(abs(got$M - want)) <= 1e-12 * max(abs(want)), info = info)
  }
})

test_that("one channel is a matrix (rows = y), several channels come first, and every cell adds its weight", {
  set.seed(1)
  x <- runif(200, 0, 900); y <- runif(200, 0, 400)
  r <- rasterize(x, y, dx = 20, blur = 1)
  expect_identical(dim(r$M), c(length(r$y), length(r$x)))
  expect_gt(length(r$x), length(r$y))              # wider than tall: columns are x
  expect_equal(sum(r$M), 200)                      # unit mass per cell, also at the border
  r3 <- rasterize(x, y, dx = 20, blur = c(2, 1, 0.5))
  expect_identical(dim(r3$M), c(3L, length(r3$y), length(r3$x)))
  expect_equal(apply(r3$M, 1, sum), rep(200, 3))
  # the matrix is the single channel of the array: same numbers as the multi-scale channel of that blur
  expect_equal(r$M, rasterize(x, y, dx = 20, blur = c(1, 1))$M[1, , ])
})

test_that("the grid is the box of the cells grown by `expand`", {
  r <- rasterize(c(0, 100), c(0, 50), dx = 10, expand = 1.2)
  expect_equal(r$x[1], -10)  # centre 50, half width 50 * 1.2 = 60
  expect_equal(r$y[1], -5)
  expect_equal(diff(r$x), rep(10, length(r$x) - 1))
  expect_lt(max(r$x), 110); expect_gte(max(r$x) + 10, 110)
})

test_that("blur_um is blur / (2 dx) and weights recycle", {
  set.seed(2)
  x <- runif(50, 0, 500); y <- runif(50, 0, 500)
  expect_identical(rasterize(x, y, dx = 25, blur_um = 100), rasterize(x, y, dx = 25, blur = 2))
  expect_identical(rasterize(x, y, g = c(1, 3), dx = 25), rasterize(x, y, g = rep(c(1, 3), 25), dx = 25))
})

test_that("inconsistent input is an error, missing coordinates a warning", {
  x <- c(0, 10, 25, 40); y <- c(0, 15, 5, 30)
  expect_error(rasterize(x, y[-1]), "same length")
  expect_error(rasterize(x, y, blur = 1, blur_um = 30), "not both")
  expect_error(rasterize(x, y, blur = c(1, 2), wavelet_magnitude = TRUE), "sorted")
  expect_error(rasterize(x, y, blur = 0), "positive")
  expect_error(rasterize(x, y, dx = -1), "dx")
  expect_error(rasterize(1, 1), "empty")  # one cell spans no area
  expect_warning(r <- rasterize(c(x, NA), c(y, 3), dx = 5), "missing coordinate")
  expect_equal(sum(r$M), 4)
  expect_error(rasterize(c(x, Inf), c(y, 3)), "finite")
})

test_that("the image feeds lddmm", {
  set.seed(3)
  x <- runif(300, 0, 900); y <- runif(300, 0, 600)
  s <- rasterize(x, y, dx = 50, blur = 1)
  t <- rasterize(x + 40, y - 30, dx = 50, blur = 1)
  res <- lddmm(list(s$y, s$x), s$M / max(s$M), list(t$y, t$x), t$M / max(t$M),
               a = 200, sigmaM = 0.3, sigmaR = 5e3, epL = 1e-5, epT = 1e-2, epV = 0.2, niter = 3)
  expect_identical(dim(res$AI), c(1L, length(t$y), length(t$x)))
})
