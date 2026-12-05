# RSTalign

A minimal R interface to the C++ LDDMM engine of the Python package
[STalign](https://github.com/JEFworks-Lab/STalign) (CPU, float64), through Rcpp.

* `src/stalign/` holds the engine sources, **vendored** (copied unmodified) from `STalign/_cpp/` of
  the original repository: `engine.hpp`, `fft.hpp`, `pool.hpp`, and pocketfft. The source
  repository, the exact commit ID, and how to check or update the copy are in
  [`src/README.md`](src/README.md).
* `src/rstalign.cpp` is the Rcpp counterpart of `_cpp/module.cpp` (a thin wrapper around
  `stalign::Engine<2>` / `<3>`).
* `R/lddmm.R` is one function, `lddmm()`, plus the two bits of set-up the engine needs (the
  velocity grid and the smoothing kernel, ports of `velocity_grid` / `kernels` in
  `_lddmm_common.py`).
* `R/rasterize.R` and `src/rasterize.cpp` are `rasterize()`, which turns a point cloud into the
  density image `lddmm()` needs: the C++ port of `STalign.rasterize` (`_raster.py`), without the
  figure it draws.
* `R/affine.R` and `R/app.R` are the tools for the initial alignment: `affine_from_landmarks()`
  and `apply_affine()` (`2 x 3` affine matrices), and `landmark_affine()`, a small Shiny app in
  which you click matching landmarks on the two point clouds to get such a matrix.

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

To align point clouds (cells, spots), rasterize them first. `rasterize()` returns the pixel
coordinates and the image in exactly the layout `lddmm()` takes:

```r
# source_cells, target_cells: data frames with the x and y position (micrometers) of each cell.
# The source must already be roughly in the pose of the target: there is no affine pre-fit.
src <- rasterize(source_cells$x, source_cells$y, dx = 30, blur = 1.5)   # list(x, y, M)
tgt <- rasterize(target_cells$x, target_cells$y, dx = 30, blur = 1.5)
res <- lddmm(list(src$y, src$x), src$M, list(tgt$y, tgt$x), tgt$M, niter = 3000)
```

`lddmm()` has no affine pre-fit, so the source has to start in roughly the pose of the target. A
rotation and a shift, or any other affine map, is written as a `2 x 3` matrix `[L | t]` acting on
`(x, y)`; `apply_affine()` applies it to the cells. To get the matrix by pointing at matching
structures instead of guessing an angle, `landmark_affine()` opens an app (needs the `shiny` package)
that rasterizes the two clouds, lets you click landmark pairs (source first, then target), and returns
the least-squares matrix once you press Done:

```r
M0 <- landmark_affine(source_cells, target_cells)    # click >= 3 pairs, check the overlay, Done
source_start <- apply_affine(source_cells, M0)       # then rasterize source_start as above
```

This `M0` is not the `3 x 3` `A` of `lddmm()`, which acts on `(row, column) = (y, x)`.

The package ships two MERFISH sections of the adult mouse brain in `inst/extdata`.
`vignette("lddmm-merfish")` aligns them, including the rough initial rotation (as a `2 x 3` matrix)
and how to get it from the app, with before / after figures.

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
  given `v`, `niter = 0`, plotting, and the point / image transformation helpers;
* of the rasterization helpers, `rasterize_with_signal`, `normalize` and the `draw` figure.
  `rasterize()` itself takes every other argument of `STalign.rasterize` (`g`, `dx`, `blur`,
  `expand`, `wavelet_magnitude`, `use_windowing`, `blur_um`), except that `blur` must be positive.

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

`rasterize()` was compared against the Python package's own `rasterize` (`STalign/_raster.py`, run
directly) on 11 cases: the two MERFISH sections of `inst/extdata` at four settings (the vignette's,
two pixel sizes with `blur_um`, and `expand = 1.5`), a 100k-cell cloud with random weights, one
and three blur scales with and without `wavelet_magnitude`, recycled weights,
`use_windowing = FALSE`, cells on exact half-pixel rounding ties, and a coarse grid where most
windows are clipped at the border. The pixel grids are bit-identical and the images agree to a
relative difference of at most 5.2e-15 (largest value). `tests/testthat/test-rasterize.R` keeps a
regression against Python's numbers (`tests/testthat/fixtures/rasterize-reference.rds`, rebuilt with
`inst/scripts/make_rasterize_reference.R`) with the criterion of the Python tests, 1e-12 of the largest
value.

## License

RSTalign is released under the **GNU General Public License, version 3** (the file `LICENSE`;
`License: GPL-3` in `DESCRIPTION`). It could not be released under a more permissive license: it
contains the C++ engine of [STalign](https://github.com/JEFworks-Lab/STalign), which is GPL-3, and
ports of its Python code.

In short (a summary, not legal advice; the license text is what counts):

* You may use RSTalign for any purpose, including research and commercial work, and change it.
  Using it in your own analysis, without passing it on, carries no obligations.
* If you distribute RSTalign, a modified version of it, or something that includes or is derived
  from it, it must be under GPL-3 as well, with its source code, its copyright and license notices,
  and a note of your changes.

Two parts are not under the GPL:

* **pocketfft**, the FFT library the engine includes, is BSD-3-Clause (its notice must accompany
  binary distributions, so it is repeated in `inst/COPYRIGHTS`).
* **The example data** in `inst/extdata` (two MERFISH sections from Vizgen's Mouse Brain Receptor
  Map) belong to Vizgen and are used under Vizgen's own terms; see
  <https://info.vizgen.com/mouse-brain-data>, which asks that the data be cited as "Vizgen Data
  Release V1.0".

`inst/COPYRIGHTS` lists the origin and license of every part, and [`src/README.md`](src/README.md)
the commit of STalign that the engine was copied from. If you use STalign in your work, see the
publication linked in its README.
