M_true <- rbind(c(0.8, -0.5, 30), c(0.6, 0.9, -12))
set.seed(1)
from <- cbind(x = runif(7, 0, 100), y = runif(7, 0, 100))

test_that("affine_from_landmarks recovers a known map, from 3 or more pairs", {
  to <- apply_affine(from, M_true)
  expect_equal(affine_from_landmarks(from, to), M_true)
  expect_equal(affine_from_landmarks(from[1:3, ], to[1:3, ]), M_true)  # exact with three
  expect_identical(dim(affine_from_landmarks(from, to)), c(2L, 3L))
  expect_null(dimnames(affine_from_landmarks(from, to)))
})

test_that("with noisy landmarks it is the least-squares fit", {
  set.seed(2)
  to <- apply_affine(from, M_true) + matrix(rnorm(14, sd = 2), 7)
  M <- affine_from_landmarks(from, to)
  ref <- coef(lm(to ~ from))  # 3 x 2: intercept, x, y for each output coordinate
  expect_equal(M, unname(t(ref[c(2, 3, 1), ])))
})

test_that("data frames and lists are accepted, in the order x then y", {
  to <- apply_affine(from, M_true)
  df_from <- data.frame(y = from[, "y"], x = from[, "x"])  # columns found by name
  df_to <- data.frame(y = to[, "y"], x = to[, "x"])
  expect_equal(affine_from_landmarks(df_from, df_to), M_true)
  expect_equal(affine_from_landmarks(list(x = from[, 1], y = from[, 2]), list(x = to[, 1], y = to[, 2])), M_true)
})

test_that("unusable landmarks are errors", {
  to <- apply_affine(from, M_true)
  expect_error(affine_from_landmarks(from[1:2, ], to[1:2, ]), "at least 3")
  expect_error(affine_from_landmarks(from, to[-1, ]), "same number")
  line <- cbind(x = 1:5, y = 2 * (1:5))
  expect_error(affine_from_landmarks(line, line), "line")
  expect_error(affine_from_landmarks(rbind(from[1:3, ], from[1, ]), to[c(1:3, 1), ]), NA)  # a repeat is fine
  expect_error(affine_from_landmarks(from[c(1, 1, 1), ], to[c(1, 1, 1), ]), "line")
  expect_error(affine_from_landmarks(cbind(from, 1), to), "two numeric columns|x and y")
  expect_error(affine_from_landmarks(replace(from, 1, NA), to), "finite")
})

test_that("apply_affine moves positions, x first, and keeps the form of the input", {
  quarter <- rbind(c(0, -1, 5), c(1, 0, 0))  # counter-clockwise quarter turn, then +5 in x
  cells <- data.frame(x = c(0, 10, 3), y = c(0, 0, 4), type = c("a", "b", "c"))
  moved <- apply_affine(cells, quarter)
  expect_s3_class(moved, "data.frame")
  expect_identical(moved$type, cells$type)  # other columns are kept
  expect_equal(moved$x, c(5, 5, 1))
  expect_equal(moved$y, c(0, 10, 3))
  m <- apply_affine(cbind(x = cells$x, y = cells$y), quarter)
  expect_true(is.matrix(m))
  expect_equal(unname(m), cbind(moved$x, moved$y))
  expect_equal(apply_affine(cells, rbind(c(1, 0, 0), c(0, 1, 0))), cells)  # identity
  expect_identical(nrow(apply_affine(data.frame(x = numeric(), y = numeric()), quarter)), 0L)  # no cells
})

test_that("apply_affine rejects anything but a finite 2 x 3 matrix", {
  cells <- data.frame(x = 1, y = 2)
  expect_error(apply_affine(cells, diag(3)), "2 x 3")
  expect_error(apply_affine(cells, rbind(c(1, 0, NA), c(0, 1, 0))), "2 x 3")
  expect_error(apply_affine(cells, "M"), "2 x 3")
})
