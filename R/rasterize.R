# Derived from STalign
# (https://github.com/JEFworks-Lab/STalign, GPL-3, commit 8a84bf1): STalign/_raster.py.
# Modified, 2026-12-05: the Python code of the original is rewritten in R.
# See inst/COPYRIGHTS for the notices of the code this package contains.

#' Rasterize a point cloud into a density image
#'
#' Turns the positions of cells (or spots, or transcripts) into the image that [lddmm()] needs.
#' This is `STalign.rasterize` of the Python package, without the figure it draws: the pixel
#' grid, the kernel and the weights follow it step by step, so the images are the same up to
#' floating point rounding.
#'
#' The grid covers the bounding box of the points, enlarged by `expand` about its center, with
#' pixels `dx` apart, so every cloud gets its own grid (the two images given to [lddmm()] do not
#' need to share one). Each cell then adds a Gaussian kernel centered on its exact position, with
#' standard deviation `2 * blur` pixels (`2 * blur * dx` in the units of `x` and `y`). The kernel is
#' evaluated on a square window of pixels around the cell's nearest pixel, extending
#' `ceiling(4 * max(blur))` pixels to each side, clipped at the border of the image, and divided by
#' its sum over that window. A cell therefore adds a total of its weight (`1` for a density image), and the
#' window holds about 95% of the Gaussian, so the kernel acts like one about 4% narrower. With
#' `use_windowing = FALSE` the whole image is used instead, which is much slower.
#'
#' The image is not rescaled. Its values are on the scale of cells per pixel, so for [lddmm()] you
#' will want to divide it by its maximum (or similar), because the step sizes `epL`, `epT` and
#' `epV` depend on the intensity scale.
#'
#' @param x,y Numeric vectors with the horizontal and the vertical position of each cell. Cells
#'   with a missing coordinate are ignored, with a warning.
#' @param g Weight of each cell (recycled to the number of cells), for example its RNA count. The
#'   default `1` gives a density image. Unless all weights are `1` they are min-max normalized to
#'   `[0, 1]`, so the cells with the smallest weight add nothing, and equal weights give an image of
#'   zeros.
#' @param dx Pixel size, in the units of `x` and `y`.
#' @param blur Width of the Gaussian kernel in pixels (its standard deviation is `2 * blur`
#'   pixels). A vector makes a multi-scale image with one channel per entry. The default is 1,
#'   unless `blur_um` is given.
#' @param expand Factor by which the grid extends beyond the bounding box of the cells.
#' @param wavelet_magnitude If `TRUE`, channel `i` holds the absolute value of the difference
#'   between the kernels `i` and `i - 1` (a difference between scales). `blur` must then be sorted
#'   from greatest to least.
#' @param use_windowing If `TRUE`, evaluate each kernel on a window of pixels (see above) and not
#'   on the whole image.
#' @param blur_um The standard deviation of the kernel in the units of `x` and `y` (for example
#'   micrometers), instead of `blur`: `blur = blur_um / (2 * dx)`. The kernel then keeps its
#'   physical width at any pixel size. Give `blur` or `blur_um`, not both.
#'
#' @return A list with
#'   * `x`: the coordinates of the pixel columns,
#'   * `y`: the coordinates of the pixel rows,
#'   * `M`: the image. With a single `blur` (one channel) a matrix of dimensions
#'     `c(length(y), length(x))`, the rows being `y` as in [lddmm()]. With several, an array of
#'     dimensions `c(length(blur), length(y), length(x))`, channels first.
#'
#'   So `lddmm(xI = list(src$y, src$x), I = src$M, ...)` aligns an image made here, whichever form it
#'   has: [lddmm()] takes a matrix as one channel.
#'
#' @seealso [lddmm()]; `vignette("lddmm-merfish")` for an alignment of two sets of cells.
#' @examples
#' # cell positions (micrometers) of a MERFISH mouse-brain section shipped with the package
#' file <- system.file("extdata", package = "RSTalign", mustWork = TRUE)
#' cells <- read.csv(list.files(file, pattern = "S2R3[.]csv[.]gz$", full.names = TRUE))
#' img <- rasterize(cells$center_x, cells$center_y, dx = 30, blur = 1.5)
#' dim(img$M)                 # rows (y), columns (x)
#' image(img$x, img$y, t(img$M), asp = 1)
#' multi <- rasterize(cells$center_x, cells$center_y, dx = 30, blur = c(2, 1))
#' dim(multi$M)               # several blurs: channels, rows (y), columns (x)
#' @export
rasterize <- function(x, y, g = 1, dx = 30, blur = NULL, expand = 1.1, wavelet_magnitude = FALSE,
                      use_windowing = TRUE, blur_um = NULL) {
  x <- as.numeric(x); y <- as.numeric(y)
  n <- length(x)
  if (length(y) != n) stop("x and y must have the same length")
  if (n < 1L) stop("there are no cells to rasterize")
  if (!is.numeric(dx) || length(dx) != 1L || !is.finite(dx) || dx <= 0) stop("dx must be a positive number")
  if (!is.numeric(expand) || length(expand) != 1L || !is.finite(expand) || expand <= 0)
    stop("expand must be a positive number")

  # kernel width in pixels
  if (!is.null(blur_um)) {
    if (!is.null(blur)) stop("give the kernel width either as blur (in pixels) or as blur_um (in the ",
                             "units of x and y), not both")
    blur <- as.numeric(blur_um) / (2 * dx)
  } else if (is.null(blur)) {
    blur <- 1
  }
  blur <- as.numeric(blur)
  if (!length(blur) || anyNA(blur) || any(!is.finite(blur)) || any(blur <= 0))
    stop("blur must be a positive number, or a vector of them")
  if (wavelet_magnitude && any(blur != sort(blur, decreasing = TRUE)))
    stop("when using wavelet_magnitude, blur must be sorted from greatest to least")

  # weights: recycled to the cells, and min-max normalized unless all ones
  g <- rep_len(as.numeric(g), n)
  if (!isTRUE(all(g == 1))) {
    rng <- max(g) - min(g)
    if (isTRUE(rng == 0)) rng <- 1
    g <- (g - min(g)) / rng
  }

  # cells with a missing coordinate are ignored
  keep <- !is.na(x) & !is.na(y)
  if (!all(keep)) {
    warning("ignoring ", sum(!keep), " cells with a missing coordinate")
    x <- x[keep]; y <- y[keep]; g <- g[keep]
  }
  if (!length(x)) stop("there are no cells with finite coordinates")
  if (any(!is.finite(x)) || any(!is.finite(y))) stop("the coordinates must be finite")

  gx <- pixel_axis(x, dx, expand)
  gy <- pixel_axis(y, dx, expand)
  M <- .rasterize(x, y, g, gx, gy, dx, blur, isTRUE(use_windowing), isTRUE(wavelet_magnitude))
  if (wavelet_magnitude) M <- abs(M)
  list(x = gx, y = gy, M = M)  # M: a matrix (rows = y, columns = x) for one blur, else channels first
}

# Pixel centers along one axis, exactly as numpy.arange(lo, hi, dx) on the box of the cells grown by
# `expand` about its center (numpy fills start + i * ((start + dx) - start)).
pixel_axis <- function(v, dx, expand) {
  lo <- min(v); hi <- max(v)
  start <- (lo + hi) / 2 - (hi - lo) / 2 * expand
  stop_ <- (lo + hi) / 2 + (hi - lo) / 2 * expand
  n <- ceiling((stop_ - start) / dx)
  if (!is.finite(n) || n < 1)
    stop("the image grid is empty: the cells must span a nonzero extent in x and y")
  if (n > 2^28) stop("the image grid would have ", n, " pixels along one axis: increase dx")
  out <- numeric(n)
  out[1L] <- start
  if (n >= 2) {
    out[2L] <- start + dx
    delta <- out[2L] - start
    if (n >= 3) out[3:n] <- start + (2:(n - 1)) * delta
  }
  out
}
