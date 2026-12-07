#' Affine map from landmark pairs
#'
#' Least-squares affine map taking landmarks of a source to the matching landmarks of a target.
#' This is what [landmark_affine()] computes from the points you click.
#'
#' The result is a `2 x 3` matrix `M = [L | T]` that acts on positions `(x, y)` (x first):
#' `(x', y') = L (x, y) + T`, with `L = M[, 1:2]` and `T = M[, 3]`. Apply it with [apply_affine()].
#'
#' This is not the matrix `A` of [lddmm()]. `A` is `3 x 3` and works on `(row, column) = (y, x)`
#' coordinates of the rasterized images. The usual route is to move the source cells with
#' [apply_affine()] before rasterizing, as in `vignette("lddmm-merfish")`.
#'
#' @param from,to Matrices (or data frames) with two columns, `x` and `y`, and one row per
#'   landmark: the landmarks in the source and the matching ones in the target, in the same order.
#'   Three or more are needed, and not all on one line. With exactly three the map is exact, with
#'   more it is the least-squares fit.
#'
#' @return A `2 x 3` matrix.
#' @seealso [apply_affine()], [landmark_affine()]
#' @examples
#' from <- cbind(x = c(0, 10, 0, 10), y = c(0, 0, 10, 10))
#' to <- cbind(x = c(5, 5, -5, -5), y = c(0, 10, 0, 10))  # a counter-clockwise quarter turn, then +5 in x
#' M <- affine_from_landmarks(from, to)
#' round(M, 6)
#' apply_affine(from, M)
#' @export
affine_from_landmarks <- function(from, to) {
  from <- as_xy_matrix(from, "from"); to <- as_xy_matrix(to, "to")
  if (!identical(dim(from), dim(to))) stop("from and to must have the same number of landmarks")
  if (nrow(from) < 3L) stop("an affine map needs at least 3 landmark pairs")
  X <- cbind(from, 1)
  if (qr(X)$rank < 3L)
    stop("the landmarks lie on a line (or coincide): an affine map needs 3 points that do not")
  unname(t(qr.solve(X, to)))
}

#' Apply a 2 x 3 affine matrix to positions
#'
#' Moves positions `(x, y)` by an affine map `(x', y') = L (x, y) + T`, given as the `2 x 3`
#' matrix `[L | T]` (see [affine_from_landmarks()]).
#'
#' @param points A data frame with columns `x` and `y` (other columns are kept), or a matrix with
#'   two columns (x, y).
#' @param M A `2 x 3` numeric matrix.
#'
#' @return `points` with the moved positions, in the same form (data frame or matrix).
#' @seealso [affine_from_landmarks()], [landmark_affine()]
#' @examples
#' cells <- data.frame(x = c(0, 10), y = c(0, 0))
#' R <- rbind(c(0, -1, 5), c(1, 0, 0))  # turn by 90 degrees about the origin, then shift x by 5
#' apply_affine(cells, R)
#' @export
apply_affine <- function(points, M) {
  M <- check_affine(M)
  xy <- as_xy_matrix(points, "points")
  moved <- t(M[, 1:2, drop = FALSE] %*% t(xy)) + rep(M[, 3], each = nrow(xy))
  if (is.data.frame(points)) {
    points$x <- moved[, 1]; points$y <- moved[, 2]
    points
  } else {
    colnames(moved) <- colnames(points)
    moved
  }
}

check_affine <- function(M) {
  if (!is.matrix(M) || !is.numeric(M) || !identical(dim(M), c(2L, 3L)) || any(!is.finite(M)))
    stop("M must be a finite numeric 2 x 3 matrix")
  M
}

# x and y of a data frame (columns x and y), a two-column matrix, or a list(x, y), as an N x 2 matrix
as_xy_matrix <- function(p, what = "points") {
  if (is.data.frame(p)) {
    p <- if (all(c("x", "y") %in% names(p))) p[c("x", "y")] else if (ncol(p) == 2L) p else
      stop(what, " needs columns x and y")
    p <- as.matrix(p)
    if (!nrow(p)) storage.mode(p) <- "double"  # as.matrix() of a data frame without rows is logical
  } else if (is.list(p)) {
    if (!all(c("x", "y") %in% names(p))) stop(what, " needs elements x and y")
    p <- cbind(as.numeric(p$x), as.numeric(p$y))
  }
  if (!is.matrix(p) || ncol(p) != 2L || !is.numeric(p)) stop(what, " must have two numeric columns, x and y")
  if (any(!is.finite(p))) stop(what, " must be finite")
  out <- unname(p)
  colnames(out) <- c("x", "y")
  out
}
