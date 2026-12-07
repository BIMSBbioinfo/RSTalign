# Derived from STalign
# (https://github.com/JEFworks-Lab/STalign, GPL-3, commit 8a84bf1): STalign/_transforms.py
# (transform_points_source_to_target).
# Modified, 2026-12-07: the Python function is replaced by an R function that has the
# compiled engine (STalign/_cpp, unmodified) map the points.
# See inst/COPYRIGHTS for the notices of the code this package contains.

#' Move points by a fitted LDDMM map
#'
#' Applies the map found by [lddmm()] to points: the cells of the source go to their positions in
#' the target. This is the R counterpart of `transform_points_source_to_target` of the Python
#' package STalign.
#'
#' The points must be in the pose of the image that was given to [lddmm()] as the source. When
#' the source cells were moved by [apply_affine()] before [rasterize()], as in
#' `vignette("lddmm-merfish")`, these are the moved cells, and the result is in the coordinates
#' of the target cells. The initial `2 x 3` matrix of [apply_affine()] is not part of the fit and
#' is not applied here.
#'
#' The map is the flow of the fitted velocity field `fit$v`, then the fitted affine `fit$A`
#' (`fit$A` is the small correction `lddmm()` found on top of the matrix that moved the cells,
#' and it is part of the fit). `lddmm()` fits the backward map, from target to source. By default
#' the points follow its exact inverse, solved step by step as in STalign, and not forward Euler
#' steps, which invert it only up to an error of order `1 / nt`; on real data that error is
#' several micrometers on average and up to about 100 micrometers (Python STalign, 1.1).
#'
#' It is the map that the landmark term of [lddmm()] applies, and the code is the engine's own:
#' the points are handed to the compiled engine as landmarks of a fit with the velocity field and
#' the affine of `fit`, and nothing is fitted. For landmarks moved by a fit, the positions are those
#' of `fit$pointsIt`.
#'
#' Positions are `(x, y)` and the axes of the fitted images are `(y, x)`, as in
#' `lddmm(xI = list(src$y, src$x), ...)` with the output of [rasterize()], which is the layout this
#' function assumes. Only 2D fits are supported: the 3D engine has no landmark map.
#'
#' @param points A data frame with columns `x` and `y` (other columns are kept), or a matrix with
#'   two columns (x, y). The positions must be finite.
#' @param fit The result of [lddmm()] (a 2D fit): the list with `A`, `v` and `xv`.
#' @param exact_inverse Use the exact inverse of the fitted backward map (`TRUE`), or forward Euler
#'   steps (`FALSE`), the map of earlier STalign versions.
#'
#' @return `points` with the moved positions, in the same form (data frame or matrix).
#' @seealso [lddmm()], [apply_affine()], [rasterize()]
#' @examples
#' # two blobs, the second one moved by (+5 rows, -3 columns), and cells placed on the first
#' blob <- function(y, x, cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
#' y <- seq(-30, 30); x <- seq(-40, 40)
#' I <- blob(y, x, -5, 8, 6) + 0.6 * blob(y, x, 10, -12, 4)
#' J <- blob(y, x, 0, 5, 6) + 0.6 * blob(y, x, 15, -15, 4)
#' fit <- lddmm(list(y, x), I, list(y, x), J, a = 8, sigmaM = 0.3, sigmaR = 5e3,
#'              epL = 1e-5, epT = 1e-2, epV = 0.2, niter = 100)
#' cells <- data.frame(x = c(8, -12), y = c(-5, 10), id = c("a", "b"))
#' transform_points(cells, fit)  # about (+5 rows, -3 columns) away, in (x, y): x - 3, y + 5
#' @export
transform_points <- function(points, fit, exact_inverse = TRUE) {
  if (!is.list(fit) || !all(c("A", "v", "xv") %in% names(fit)))
    stop("fit must be the result of lddmm(), a list with A, v and xv")
  if (length(fit$xv) != 2L)
    stop("transform_points() works on 2D fits (the 3D engine has no landmark map)")
  if (!is.logical(exact_inverse) || length(exact_inverse) != 1L || is.na(exact_inverse))
    stop("exact_inverse must be TRUE or FALSE")
  xy <- as_xy_matrix(points, "points")
  moved <- if (nrow(xy)) map_with_engine(xy[, 2:1, drop = FALSE], fit$A, fit$v, fit$xv, exact_inverse)[, 2:1, drop = FALSE]
           else xy
  if (is.data.frame(points)) {
    points$x <- moved[, 1]; points$y <- moved[, 2]
    points
  } else {
    colnames(moved) <- colnames(points)
    moved
  }
}

# Forward map of the (row, column) points `rc` (N x 2) by the affine A (3 x 3) and the velocity
# field v (nt x grid x 2) on the grid xv: the landmark map of the engine. The engine gets the
# points as landmarks (pointsI = pointsJ, so no residual matters), the fitted A and v, and
# images of 2 x 2 pixels; one iteration evaluates exactly this initial state (A and v are only
# changed after the evaluation, and the step sizes are 0 anyway), and `pointsIt` is the result.
map_with_engine <- function(rc, A, v, xv, exact_inverse) {
  D <- 2L
  nt <- dim(v)[1L]
  nv <- lengths(xv)
  if (!is.numeric(v) || !identical(as.integer(dim(v)), c(as.integer(nt), as.integer(nv), D)))
    stop("fit$v must have dimensions (nt, ", paste(nv, collapse = ", "), ", 2) to match fit$xv")
  if (!is.numeric(A) || !identical(dim(A), c(D + 1L, D + 1L)) || any(!is.finite(A)))
    stop("fit$A must be a finite 3 x 3 matrix")
  img <- array(1, c(1L, 2L, 2L))
  px <- list(c(0, 1), c(0, 1))
  one <- function(n) rep(1, n)
  args <- list(
    I = as.vector(aperm(img)), dI = dim(img), xI = px,
    J = as.vector(aperm(img)), dJ = dim(img), xJ = px,
    v = as.vector(aperm(v)), dv = c(as.integer(nt), as.integer(nv), D), xv = lapply(xv, as.numeric),
    L = as.vector(t(A[1:D, 1:D])), T = A[1:D, D + 1L],
    K = one(prod(nv)), LL = one(prod(nv)), DV = 1,
    WM = rep(0.5, 4), WA = rep(0.1, 4), WB = rep(0.4, 4),
    pointsI = as.vector(t(rc)), pointsJ = as.vector(t(rc)),
    sigmaM = 1, sigmaB = 2, sigmaA = 5, sigmaR = 1, sigmaP = 1,
    epL = 0, epT = 0, epV = 0, diffeo_start = 0,
    affine_step_control = FALSE, landmark_exact = exact_inverse)
  args$dI <- as.integer(args$dI); args$dJ <- as.integer(args$dJ)
  eng <- .engine_new(D, args, 1L)
  .engine_run(eng, 1L)
  s <- .engine_state(eng)
  if (s$landmark_unconverged > 0)
    warning(s$landmark_unconverged, " of ", nrow(rc) * nt, " (point, time step) solves of the exact ",
            "map did not converge or met a singular Jacobian; the positions there are approximate. ",
            "The velocity field may be too large for its nt time steps to be invertible; ",
            "exact_inverse = FALSE gives forward Euler steps.")
  aperm(s$pointsIt)
}
