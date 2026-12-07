# Part of RSTalign, released under the GNU GPL, version 3 (see LICENSE). Derived from STalign
# (https://github.com/JEFworks-Lab/STalign, GPL-3, commit 8a84bf1): the velocity grid and the
# smoothing kernel follow STalign/_lddmm_common.py.
# Modified, 2026-12-05: the Python code of the original is rewritten in R.
# See inst/COPYRIGHTS for the notices of the code this package contains.

#' @useDynLib RSTalign, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

.onUnload <- function(libpath) {
  .pool_shutdown()  # no worker thread may outlive the shared library
  library.dynam.unload("RSTalign", libpath)
}

# ---- set-up of the engine (ports of velocity_grid and kernels in STalign/_lddmm_common.py) ------

# Velocity grid: the box of the source grid grown by `expand`, spacing a/2.
velocity_grid <- function(xI, expand, a) {
  lo <- vapply(xI, function(x) x[1L], 0)
  hi <- vapply(xI, function(x) x[length(x)], 0)
  mid <- (lo + hi) * 0.5
  half <- 0.5 * (hi - lo) * expand
  step <- a * 0.5
  unname(Map(function(m, M) m + (seq_len(ceiling((M - m) / step)) - 1) * step, mid - half, mid + half))
}

# Fourier symbol LL of (1 - a^2 Laplacian)^(2p) on the velocity grid (finite differences),
# its inverse K (the smoothing kernel) and the volume DV of a grid cell.
kernels <- function(xv, a, p) {
  n <- lengths(xv)
  dv <- vapply(xv, function(x) x[2L] - x[1L], 0)
  S <- array(0, n)
  for (d in seq_along(n)) {
    f <- ((slice.index(S, d) - 1) / n[d]) / dv[d]  # frequency of each index along axis d
    S <- S + (1 - cos(2 * pi * f * dv[d])) / dv[d]^2
  }
  LL <- (1 + 2 * a^2 * S)^(p * 2)
  list(LL = LL, K = 1 / LL, DV = prod(dv))
}

# ---- the fit -----------------------------------------------------------------------------------

#' LDDMM with the STalign C++ engine
#'
#' Jointly estimates an affine map `A` and a diffeomorphism (a velocity field `v`) between a
#' source image `I` and a target image `J`, running the C++ engine of the Python package STalign
#' (CPU, float64). Two problems are supported, chosen by the number of axes of the source: 2D
#' to 2D (`LDDMM`) and a 3D volume to a 2D slice (`LDDMM_3D_to_slice`).
#'
#' This is only the engine: there is no affine pre-fit and no data-driven choice of `sigmaR`,
#' `epL`, `epT`, `epV` (the Python front-end's default). The defaults here are the fixed
#' defaults of STalign 1.0 (Python's `legacy_defaults = TRUE`) and depend on the units and
#' intensity scale of the data, so set them for your data. Coordinates are assumed to be in
#' micrometers.
#'
#' Arrays follow the Python package: channels first, `I` has dimensions `c(C, n1, n2)` (2D) or
#' `c(C, n1, n2, n3)` (3D), the target `J` has `c(C, m1, m2)` (a matrix is one channel; in 3D the
#' target is a slice, with `c(C, 1, m1, m2)` also accepted), and the first axis is the "row"
#' axis. `xI` and `xJ` are lists with the pixel coordinates along each axis, and landmarks are
#' (row, column) coordinates.
#'
#' @param xI List of coordinate vectors of the source pixels, one per axis (2 or 3).
#' @param I Source image, array with channels first (a matrix or 3D array is one channel).
#' @param xJ List of coordinate vectors of the target pixels (in 3D, 2 vectors place the slice
#'   at z = 0).
#' @param J Target image, array with channels first (a matrix is one channel).
#' @param pointsI,pointsJ Optional `N x 2` matrices of corresponding landmarks in the source and
#'   target (2D only).
#' @param A Initial affine, a `(d+1) x (d+1)` matrix (default: identity). It maps source
#'   coordinates to target coordinates.
#' @param a Smoothness scale of the velocity field.
#' @param p Power of the Laplacian in the regularizer.
#' @param expand Factor by which the velocity grid extends beyond the source grid (default 2 in
#'   2D, 1.25 in 3D).
#' @param nt Number of time steps of the velocity field.
#' @param niter Number of iterations (at least 1).
#' @param diffeo_start Number of initial iterations that fit the affine only.
#' @param epL,epT,epV Gradient step sizes of the linear part, the translation and the velocity
#'   field (defaults 2e-8, 0.2, 2e3 in 2D; 1e-6, 10, 1e3 in 3D).
#' @param sigmaM,sigmaB,sigmaA Standard deviations of the matching, background and artifact
#'   classes.
#' @param sigmaR Regularization; smaller is smoother (default 5e5 in 2D, 2e6 in 3D).
#' @param sigmaP Standard deviation of the landmark term.
#' @param muA,muB Fixed means of the artifact and background classes (one value or one per
#'   target channel). `NULL` estimates them.
#' @param affine_step_control Scale the step of every affine parameter by a multiplier that
#'   shrinks when its gradient changes sign (default `FALSE` in 2D and `TRUE` in 3D, as in
#'   STalign).
#' @param landmark_exact Map the landmarks with the exact inverse of the fitted map (`TRUE`) or
#'   with forward Euler steps.
#' @param num_threads Number of threads. The result does not depend on it.
#'
#' @return A list with the affine `A`, the velocity field `v` (`nt` x grid x `d`) and its grid
#'   `xv`, the weights `WM`, `WB`, `WA` (matching, background, artifact) on the target pixels,
#'   the deformed source `AI` and its contrast-fitted version `fAI` (channels first, target
#'   pixels), the energies of every iteration `Esave` (columns E, EM, ER and, with landmarks,
#'   EP), and, when they exist, `Xs` (3D: the source location sampled for each target pixel)
#'   and `pointsIt` (the landmarks of `pointsI` mapped to the target). As in Python, `A` and `v`
#'   are those of the last iteration's forward pass.
#' @export
lddmm <- function(xI, I, xJ, J, pointsI = NULL, pointsJ = NULL, A = NULL,
                  a = 500, p = 2, expand = NULL, nt = 3L, niter = 5000L, diffeo_start = 0L,
                  epL = NULL, epT = NULL, epV = NULL,
                  sigmaM = 1, sigmaB = 2, sigmaA = 5, sigmaR = NULL, sigmaP = 20,
                  muA = NULL, muB = NULL, affine_step_control = NULL, landmark_exact = TRUE,
                  num_threads = 1L) {
  D <- length(xI)
  if (!D %in% 2:3) stop("xI needs 2 (2D) or 3 (3D) coordinate vectors")
  def <- if (D == 2) list(expand = 2, epL = 2e-8, epT = 0.2, epV = 2e3, sigmaR = 5e5, step = FALSE)
         else list(expand = 1.25, epL = 1e-6, epT = 10, epV = 1e3, sigmaR = 2e6, step = TRUE)
  or <- function(x, default) if (is.null(x)) default else x
  expand <- or(expand, def$expand); epL <- or(epL, def$epL); epT <- or(epT, def$epT)
  epV <- or(epV, def$epV); sigmaR <- or(sigmaR, def$sigmaR)
  affine_step_control <- or(affine_step_control, def$step)
  if (niter < 1) stop("niter must be >= 1")

  # images: channels first, matching the pixel coordinates
  xI <- lapply(xI, as.numeric)
  xJ <- lapply(xJ, as.numeric)
  if (length(dim(I)) == D) dim(I) <- c(1L, dim(I))
  if (D == 3L) {  # the target is a slice: (C, 1, H, W), at z = 0 unless given
    if (length(xJ) == 2L) xJ <- c(list(0), xJ)
    if (length(dim(J)) == 2L) dim(J) <- c(1L, dim(J))
    if (length(dim(J)) == 3L) dim(J) <- c(dim(J)[1L], 1L, dim(J)[2:3])
  } else if (length(dim(J)) == 2L) {
    dim(J) <- c(1L, dim(J))
  }
  if (length(dim(I)) != D + 1L || !identical(as.integer(dim(I)[-1L]), as.integer(lengths(xI))))
    stop("I must have dimensions (channels, ", paste(lengths(xI), collapse = ", "), ") to match xI")
  if (length(dim(J)) != D + 1L || length(xJ) != D ||
      !identical(as.integer(dim(J)[-1L]), as.integer(lengths(xJ))))
    stop("J must have dimensions (channels, ", paste(lengths(xJ), collapse = ", "), ") to match xJ")
  C <- dim(J)[1L]

  # affine
  A <- or(A, diag(D + 1L))
  if (!identical(dim(A), c(D + 1L, D + 1L))) stop("A must be a ", D + 1L, " x ", D + 1L, " matrix")

  # landmarks (2D)
  if (D == 3L && (!is.null(pointsI) || !is.null(pointsJ))) {
    warning("there is no landmark term in 3D: pointsI and pointsJ are ignored")
    pointsI <- pointsJ <- NULL
  }
  if (is.null(pointsI) != is.null(pointsJ)) stop("pointsI and pointsJ must be given together")
  if (!is.null(pointsI)) {
    pointsI <- as.matrix(pointsI); pointsJ <- as.matrix(pointsJ)
    if (ncol(pointsI) != 2L || !identical(dim(pointsI), dim(pointsJ)))
      stop("pointsI and pointsJ must both be N x 2")
  }

  mu <- function(x, name) {
    if (is.null(x)) return(NULL)
    if (!length(x) %in% c(1L, C)) stop(name, " must have 1 or ", C, " entries (one per target channel)")
    rep_len(as.numeric(x), C)
  }

  xv <- velocity_grid(xI, expand, a)
  kn <- kernels(xv, a, p)
  nJ <- prod(dim(J)[-1L])
  args <- list(
    I = as.vector(aperm(I)), dI = dim(I), xI = xI,
    J = as.vector(aperm(J)), dJ = dim(J), xJ = xJ,
    v = numeric(nt * prod(lengths(xv)) * D), dv = c(as.integer(nt), lengths(xv), D), xv = xv,
    L = as.vector(t(A[1:D, 1:D, drop = FALSE])), T = A[1:D, D + 1L],
    K = as.vector(aperm(kn$K)), LL = as.vector(aperm(kn$LL)), DV = kn$DV,
    WM = rep(0.5, nJ), WA = rep(0.1, nJ), WB = rep(0.4, nJ),
    muA = mu(muA, "muA"), muB = mu(muB, "muB"),
    pointsI = if (!is.null(pointsI)) as.vector(t(pointsI)),
    pointsJ = if (!is.null(pointsJ)) as.vector(t(pointsJ)),
    sigmaM = sigmaM, sigmaB = sigmaB, sigmaA = sigmaA, sigmaR = sigmaR, sigmaP = sigmaP,
    epL = epL, epT = epT, epV = epV, diffeo_start = diffeo_start,
    affine_step_control = affine_step_control, landmark_exact = landmark_exact)
  args$dI <- as.integer(args$dI); args$dJ <- as.integer(args$dJ); args$dv <- as.integer(args$dv)

  eng <- .engine_new(D, args, as.integer(num_threads))
  done <- 0L
  while (done < niter) {  # short segments: R can handle an interrupt between them
    n <- min(100L, as.integer(niter) - done)
    .engine_run(eng, n)
    done <- done + n
  }
  engine_result(eng, xv)
}

# the engine returns row-major data tagged with the reversed shape: aperm() restores the shape
engine_result <- function(eng, xv) {
  s <- lapply(.engine_state(eng), function(x) if (length(dim(x)) > 1L) aperm(x) else x)
  if (s$landmark_unconverged > 0)
    warning(s$landmark_unconverged, " exact landmark solves did not converge or met a singular ",
            "Jacobian; the landmark term used approximate positions there. The velocity field may ",
            "be too large for its nt time steps to be invertible.")
  colnames(s$Esave) <- c("E", "EM", "ER", "EP")[seq_len(ncol(s$Esave))]
  if (dim(s$AI)[1L] == 1L) dim(s$AI) <- dim(s$AI)[-1L]
  if (dim(s$fAI)[1L] == 1L) dim(s$fAI) <- dim(s$fAI)[-1L]
  out <- c(s[c("A", "v")], list(xv = xv), s[c("WM", "WB", "WA", "AI", "fAI", "Xs", "pointsIt", "Esave")])
  out[!vapply(out, is.null, NA)]
}
