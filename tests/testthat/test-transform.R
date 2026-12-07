# A synthetic fit: a smooth velocity field that varies in time, vanishes at the edge of its grid and
# moves points by up to about 1.5 grid cells (grid step 4), and a mild affine map.
synthetic_fit <- function() {
  y <- seq(-30, 30); x <- seq(-40, 40)
  xv <- velocity_grid(list(y, x), 2, 8)
  n <- lengths(xv); nt <- 3L
  win <- outer(sin(pi * seq(0, 1, length.out = n[1]))^2, sin(pi * seq(0, 1, length.out = n[2]))^2)
  Y <- outer(xv[[1]], rep(1, n[2])); X <- outer(rep(1, n[1]), xv[[2]])
  v <- array(0, c(nt, n, 2))
  for (t in 1:nt) {
    v[t, , , 1] <- 6 * win * sin(X / 17 + t) * cos(Y / 23)
    v[t, , , 2] <- -5 * win * cos(Y / 19 - t / 2) * sin(X / 29)
  }
  A <- rbind(c(1.02, 0.03, 2.5), c(-0.02, 0.97, -1.5), c(0, 0, 1))
  list(A = A, v = v, xv = xv)
}
fit0 <- synthetic_fit()
cells <- cbind(x = c(8, -12, 0, 30, -35), y = c(-5, 10, 0, 20, -25))

# Reference: the backward map that lddmm() fits, in plain R (bilinear v[t], zero outside the grid):
#   x = A^-1 y, then for t = nt..1: x <- x - v[t](x) / nt        (row, column coordinates)
bilinear_v <- function(xv, vt, P) {
  n <- lengths(xv)
  u <- cbind((P[, 1] - xv[[1]][1]) / diff(xv[[1]][1:2]), (P[, 2] - xv[[2]][1]) / diff(xv[[2]][1:2]))
  i0 <- floor(u); f <- u - i0
  out <- matrix(0, nrow(P), 2)
  for (c1 in 0:1) for (c2 in 0:1) {
    a <- i0[, 1] + c1; b <- i0[, 2] + c2
    ok <- a >= 0 & a < n[1] & b >= 0 & b < n[2]
    w <- (if (c1) f[, 1] else 1 - f[, 1]) * (if (c2) f[, 2] else 1 - f[, 2]) * ok
    a <- pmin(pmax(a, 0), n[1] - 1) + 1; b <- pmin(pmax(b, 0), n[2] - 1) + 1
    out <- out + w * cbind(vt[cbind(a, b, 1)], vt[cbind(a, b, 2)])
  }
  out
}
backward_map <- function(fit, rc) {  # rc: N x 2, (row, column)
  nt <- dim(fit$v)[1]
  P <- t(solve(fit$A)[1:2, 1:2] %*% t(rc)) + rep(solve(fit$A)[1:2, 3], each = nrow(rc))
  for (t in nt:1) P <- P - bilinear_v(fit$xv, fit$v[t, , , ], P) / nt
  P
}
to_xy <- function(rc) rc[, 2:1, drop = FALSE]
to_rc <- function(xy) xy[, 2:1, drop = FALSE]

test_that("the points are moved as Python's transform_points_source_to_target moves them", {
  # reference values: STalign 1.1 (8a84bf1), transform_points_source_to_target on fit0, in (x, y)
  exact <- cbind(
    x = c(5.836118090682202, -12.087292376713465, -1.5734385683311543, 25.537405175026144, -36.07641282020468),
    y = c(0.22140081694086217, 15.29542845642822, 6.245366984888859, 23.022792811105422, -24.15736113465861))
  euler <- cbind(
    x = c(5.861943272953235, -12.05065887786533, -1.5745697518493282, 25.54545917812871, -36.07446523110132),
    y = c(0.1609341834133517, 15.39550195683089, 6.303057344315723, 23.048746579075402, -24.15617785236613))
  expect_lt(max(abs(transform_points(cells, fit0) - exact)), 1e-6)  # Python stops at 1e-6 cells
  expect_lt(max(abs(transform_points(cells, fit0, exact_inverse = FALSE) - euler)), 1e-9)
})

test_that("the exact map inverts the fitted backward map, which forward Euler does not", {
  set.seed(1)
  P <- cbind(x = runif(300, -35, 35), y = runif(300, -25, 25))
  Q <- transform_points(P, fit0)
  expect_lt(max(abs(backward_map(fit0, to_rc(Q)) - to_rc(P))), 1e-6)
  Qe <- transform_points(P, fit0, exact_inverse = FALSE)
  expect_gt(max(abs(backward_map(fit0, to_rc(Qe)) - to_rc(P))), 1e-2)
})

test_that("the points are moved as the landmark term of lddmm() moves them", {
  y <- seq(-30, 30); x <- seq(-40, 40)
  blob <- function(y, x, cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
  I <- blob(y, x, -5, 8, 6) + 0.6 * blob(y, x, 10, -12, 4)
  J <- blob(y, x, 0, 5, 6) + 0.6 * blob(y, x, 15, -15, 4)
  pI <- rbind(c(-5, 8), c(10, -12), c(0, 0), c(-10, 15))  # (row, column) landmarks
  pJ <- sweep(pI, 2, c(5, -3), "+")
  fit <- lddmm(list(y, x), I, list(y, x), J, pointsI = pI, pointsJ = pJ, a = 8, sigmaM = 0.3,
               sigmaR = 5e3, sigmaP = 2, epL = 1e-5, epT = 1e-2, epV = 0.2, niter = 60)
  moved <- transform_points(to_xy(pI), fit)
  expect_lt(max(abs(to_rc(moved) - fit$pointsIt)), 1e-9)
  # forward Euler steps are a different map: it is the exact one that the fit's landmark term uses
  expect_gt(max(abs(to_rc(transform_points(to_xy(pI), fit, exact_inverse = FALSE)) - fit$pointsIt)), 1e-6)
})

test_that("positions are (x, y) while the fitted axes are (row, column) = (y, x)", {
  fit <- fit0
  fit$A <- diag(3)
  fit$v[, , , 2] <- 0  # the velocity has a row (y) component only
  Q <- transform_points(cells, fit)
  expect_equal(unname(Q[, "x"]), unname(cells[, "x"]), tolerance = 1e-12)
  expect_gt(max(abs(Q[, "y"] - cells[, "y"])), 0.1)
  fit$v[] <- 0; fit$A <- rbind(c(1, 0, 7), c(0, 1, -2), c(0, 0, 1))  # a shift of (+7 rows, -2 columns)
  expect_equal(unname(transform_points(cells, fit)), unname(cells + rep(c(-2, 7), each = nrow(cells))),
               tolerance = 1e-12)
})

test_that("far from the velocity grid the map is the fitted affine only", {
  far <- cbind(x = c(500, -900), y = c(800, 300))
  A <- fit0$A
  expected <- to_xy(t(A[1:2, 1:2] %*% t(to_rc(far))) + rep(A[1:2, 3], each = 2))
  for (exact in c(TRUE, FALSE))
    expect_equal(unname(transform_points(far, fit0, exact_inverse = exact)), unname(expected), tolerance = 1e-12)
})

test_that("data frames keep their other columns and order, matrices their column names", {
  df <- data.frame(id = letters[1:5], y = cells[, "y"], x = cells[, "x"], z = 5:1)
  out <- transform_points(df, fit0)
  expect_identical(names(out), names(df))
  expect_identical(out$id, df$id); expect_identical(out$z, df$z)
  expect_equal(cbind(x = out$x, y = out$y), transform_points(cells, fit0))
  m <- cells; colnames(m) <- c("X", "Y")
  expect_identical(colnames(transform_points(m, fit0)), c("X", "Y"))
  expect_equal(unname(transform_points(m, fit0)), unname(transform_points(cells, fit0)))
  expect_equal(unname(transform_points(list(x = cells[, 1], y = cells[, 2]), fit0)),
               unname(transform_points(cells, fit0)))
})

test_that("no points give no points", {
  expect_identical(dim(transform_points(cells[0, , drop = FALSE], fit0)), c(0L, 2L))
  expect_identical(nrow(transform_points(data.frame(x = numeric(), y = numeric()), fit0)), 0L)
})

test_that("a velocity field too rough for its time steps warns, and Euler steps do not", {
  set.seed(4)
  xv <- list(seq(0, 100, length.out = 11), seq(0, 100, length.out = 11))
  v <- array(rnorm(1 * 11 * 11 * 2) * 40, c(1, 11, 11, 2))
  rough <- list(A = diag(3), v = v, xv = xv)
  P <- cbind(x = runif(200, 10, 90), y = runif(200, 10, 90))
  expect_warning(Q <- transform_points(P, rough), "did not converge")
  expect_true(all(is.finite(Q)))
  expect_no_warning(transform_points(P, rough, exact_inverse = FALSE))
})

test_that("unusable arguments are errors", {
  expect_error(transform_points(cells, list(A = diag(3))), "result of lddmm")
  expect_error(transform_points(cells, "fit"), "result of lddmm")
  expect_error(transform_points(cells, fit0, exact_inverse = NA), "TRUE or FALSE")
  expect_error(transform_points(rbind(cells, c(NA, 1)), fit0), "finite")
  expect_error(transform_points(cbind(cells, 1), fit0), "two numeric columns|columns x and y")
  fit3 <- fit0; fit3$xv <- c(fit0$xv, list(0:1))
  expect_error(transform_points(cells, fit3), "2D")
  bad <- fit0; bad$v <- bad$v[, -1, , ]
  expect_error(transform_points(cells, bad), "dimensions")
  bad <- fit0; bad$A <- diag(2)
  expect_error(transform_points(cells, bad), "3 x 3")
})

test_that("the inputs are not modified", {
  f <- synthetic_fit(); p <- cells
  transform_points(p, f)
  expect_identical(f, synthetic_fit()); expect_identical(p, cells)
})
