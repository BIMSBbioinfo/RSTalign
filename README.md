# RSTalign

A minimal R interface to the C++ LDDMM engine of the Python package
[STalign](https://github.com/JEFworks-Lab/STalign) (CPU, float64), through Rcpp.

* `src/stalign/` holds the engine sources, **byte-identical** to `STalign/STalign/_cpp/`
  (`engine.hpp`, `fft.hpp`, `pool.hpp`, and pocketfft).
* `src/rstalign.cpp` is the Rcpp counterpart of `_cpp/module.cpp` (a thin wrapper around
  `stalign::Engine<2>` / `<3>`).
* `R/lddmm.R` is one function, `lddmm()`, plus the two bits of set-up the engine needs (the
  velocity grid and the smoothing kernel, ports of `velocity_grid` / `kernels` in
  `_lddmm_common.py`).

It runs both engines: 2D image to 2D image (`LDDMM`) and 3D volume to 2D slice
(`LDDMM_3D_to_slice`), chosen by the number of axes of the source.

## Install

Needs a C++17 compiler (Xcode command line tools on macOS) and Rcpp.

```r
install.packages("Rcpp")
# from the folder that contains RSTalign/ (quote the path if it has spaces):
install.packages("RSTalign", repos = NULL, type = "source")
# or, for development:  devtools::load_all("RSTalign")
```

## Use

```r
library(RSTalign)

blob <- function(y, x, cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
y <- seq(-30, 30); x <- seq(-40, 40)
I <- blob(y, x, -5, 8, 6) + 0.6 * blob(y, x, 10, -12, 4)    # source
J <- blob(y, x,  0, 5, 6) + 0.6 * blob(y, x, 15, -15, 4)    # target: source moved by (+5, -3)

res <- lddmm(xI = list(y, x), I = I, xJ = list(y, x), J = J,
             niter = 300, a = 8, sigmaM = 0.3, sigmaR = 5e3,
             epL = 1e-5, epT = 1e-2, epV = 0.2, num_threads = 4)

res$A                       # affine, maps source coordinates to target coordinates
res$AI[1, , ]               # deformed source on the target grid (channel 1)
res$Esave                   # energy per iteration
```

The result also holds `v` and its grid `xv` (the velocity field, `nt` x grid x `d`), the weights
`WM`, `WB`, `WA`, `fAI` (deformed source after the contrast fit), and, when they exist, `Xs` (3D)
and `pointsIt` (landmarks mapped to the target). `?lddmm` documents every argument.

Conventions are those of the Python package: channels first (`I` is `c(C, n1, n2)`; a plain
matrix is one channel), the first axis is the row axis, `xI` / `xJ` are lists of pixel
coordinates per axis, landmarks are `N x 2` (row, column) matrices, and coordinates are in
micrometers. For 3D, pass a 3-axis source and a 2D target slice: `lddmm(list(z, y, x), V,
list(y, x), S)`.

## What is not included

Deliberately left out, to keep this a bare interface to the engine:

* the Python front-end's affine **pre-fit** and **data-driven defaults**. `sigmaR`, `epL`, `epT`,
  `epV` and `niter` default to the fixed values of STalign 1.0 (Python's `legacy_defaults=True`),
  which depend on the scale of your data, so set them for it;
* the mixture EM for the weights (the engine has it; it is not exposed here), warm starts from a
  given `v`, `niter = 0`, plotting, and the point / image transformation helpers.

## Notes

* `num_threads` defaults to 1. The engine uses its own `std::thread` pool (no OpenMP); the result
  does not depend on the number of threads.
* The default R build flags use `-O2`; the Python package builds with `-O3`. To match it, put
  `CXXFLAGS = -O3` in `~/.R/Makevars` before installing.
* Long fits run in segments of 100 iterations, so Ctrl-C works.

## Verification

The wrapper was compared against the original pybind11 extension (`Engine2D` / `Engine3D`
built from the same sources) on identical raw inputs: 2D with 3 -> 2 channels and landmarks, 2D with
fixed `muA` / `muB` and affine step control, and 3D volume -> slice. After 60 iterations `A`, `v`,
the weights, the deformed images, `Xs`, the mapped landmarks and the energies all agree to about 1e-15
(relative). `tests/testthat/test-lddmm.R` keeps a regression against the original engine's numbers,
and checks axis order, thread independence, the 3D and landmark paths, and input validation.
