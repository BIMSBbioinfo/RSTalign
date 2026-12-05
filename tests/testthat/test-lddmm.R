blob <- function(y, x, cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
y <- seq(-30, 30, by = 1)
x <- seq(-40, 40, by = 1)
I <- blob(y, x, -5, 8, 6) + 0.6 * blob(y, x, 10, -12, 4)
J <- blob(y, x, 0, 5, 6) + 0.6 * blob(y, x, 15, -15, 4)  # I moved by (+5, -3): rows first
fit <- function(...) {
  lddmm(list(y, x), I, list(y, x), J, a = 8, sigmaM = 0.3, sigmaR = 5e3,
        epL = 1e-5, epT = 1e-2, epV = 0.2, ...)
}

test_that("2D fit reproduces the original Python engine", {
  # reference values: STalign's pybind11 Engine2D on the same inputs (30 iterations)
  res <- fit(niter = 30)
  expect_equal(res$A, rbind(c(1.0002915471200975, 0.0021479905323547404, 0.9110664301422393),
                            c(-0.00013545888991616322, 0.9984601840593048, -0.533573131237254),
                            c(0, 0, 1)), tolerance = 1e-9)
  expect_equal(unname(res$Esave[1, ]), c(146.7324840398654, 146.7324840398654, 0), tolerance = 1e-9)
  expect_equal(unname(res$Esave[30, 1:2]), c(96.47139660927941, 96.47137545970853), tolerance = 1e-9)
  expect_equal(sum(res$WM), 2470.5, tolerance = 1e-9)
  expect_equal(sum(res$AI), 286.49357593940294, tolerance = 1e-9)
  expect_equal(max(abs(res$v)), 0.3173180374631859, tolerance = 1e-9)
})

test_that("2D fit registers the images, with the right axis order and shapes", {
  res <- fit(niter = 300)
  expect_equal(dim(res$A), c(3, 3))
  expect_equal(dim(res$v), c(3, lengths(res$xv), 2))
  expect_equal(dim(res$AI), c(1, length(y), length(x)))
  expect_equal(dim(res$WM), c(length(y), length(x)))
  expect_equal(colnames(res$Esave), c("E", "EM", "ER"))
  expect_lt(res$Esave[300, "E"], 0.01 * res$Esave[1, "E"])
  expect_lt(sqrt(mean((res$AI[1, , ] - J)^2)), 0.05 * sqrt(mean((I - J)^2)))
  expect_gt(res$A[1, 3], 2)  # translation along the first (row) axis is positive ...
  expect_lt(res$A[2, 3], -1) # ... and along the second (column) axis negative
})

test_that("the result does not depend on the number of threads", {
  expect_identical(fit(niter = 20, num_threads = 1), fit(niter = 20, num_threads = 3))
})

test_that("landmarks add the EP energy and the mapped points", {
  pI <- rbind(c(-5, 8), c(10, -12), c(0, 0))
  pJ <- pI + rep(c(5, -3), each = 3)
  res <- fit(niter = 20, pointsI = pI, pointsJ = pJ)
  expect_equal(colnames(res$Esave), c("E", "EM", "ER", "EP"))
  expect_equal(dim(res$pointsIt), c(3, 2))
})

test_that("3D volume to slice runs and returns the sampled locations", {
  z <- seq(-10, 10, by = 2)
  yy <- seq(-10, 10, by = 2)
  xx <- seq(-12, 12, by = 2)
  V <- array(0, c(length(z), length(yy), length(xx)))
  for (i in seq_along(z)) V[i, , ] <- exp(-z[i]^2 / 20) * blob(yy, xx, 0, 0, 5)
  S <- V[6, , ]  # the slice z = 0
  res <- lddmm(list(z, yy, xx), V, list(yy, xx), S, a = 10, sigmaM = 0.1, niter = 10, num_threads = 2)
  expect_equal(dim(res$A), c(4, 4))
  expect_equal(dim(res$Xs), c(1, length(yy), length(xx), 3))
  expect_equal(dim(res$fAI), c(1, 1, length(yy), length(xx)))
})

test_that("inconsistent inputs are errors, not crashes", {
  expect_error(lddmm(list(y, x), I[-1, ], list(y, x), J), "match xI")
  expect_error(lddmm(list(y, x), I, list(y, x), J[, -1]), "match xJ")
  expect_error(lddmm(list(y, x), I, list(y, x), J, niter = 0), "niter")
  expect_error(lddmm(list(y, x), I, list(y, x), J, A = diag(2)), "matrix")
  expect_error(lddmm(list(y, x), I, list(y, x), J, pointsI = matrix(0, 2, 2)), "together")
  expect_error(lddmm(list(y, x), I, list(y, x), J, muA = 1:3), "muA")
  expect_error(lddmm(list(y), I, list(y, x), J), "xI needs")
})
