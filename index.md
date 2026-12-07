# RSTalign

RSTalign is an experimental R port of the C++ engine of
[STalign](https://github.com/JEFworks-Lab/STalign) (Clifton et al.,
2023). It is not an official STalign release, and it is still under
development.

If you use STalign or RSTalign, please cite the paper
(`citation("RSTalign")`):

> Clifton K, Anant M, Aihara G, Atta L, Aimiuwu OK, Kebschull JM, Miller
> MI, Tward D, Fan J (2023). STalign: Alignment of spatial
> transcriptomics data using diffeomorphic metric mapping. *Nature
> Communications* 14, 8123. <https://doi.org/10.1038/s41467-023-43915-7>

## Implementation

A minimal R interface, through `Rcpp`, to the C++ LDDMM engine (CPU,
float64) of the Python package
[STalign](https://github.com/JEFworks-Lab/STalign):

- [`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
  runs the LDDMM. It runs both engines of STalign, chosen by the number
  of axes of the source: 2D image to 2D image (`LDDMM`) and 3D volume to
  2D slice (`LDDMM_3D_to_slice`).
- [`affine_from_landmarks()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/affine_from_landmarks.md)
  and
  [`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md)
  (`2 x 3` affine matrices) are the tools for the initial alignment, and
  [`landmark_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/landmark_affine.md)
  is a small Shiny app in which you click matching landmarks on the two
  point clouds to get such a matrix.
- [`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
  (`R/rasterize.R` and `src/rasterize.cpp`) turns a point cloud into the
  density image
  [`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
  needs: the C++ port of `STalign.rasterize` (`_raster.py`), without the
  figure it draws. A single `blur` gives a matrix (rows = `y`), several
  give an array with the channels first.
- [`transform_points()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/transform_points.md)
  moves the cells themselves by the fitted map, from the source to the
  target (`transform_points_source_to_target` of STalign), in 2D. The
  compiled engine does the mapping.
- `src/stalign/` holds the engine sources, **vendored** (copied
  unmodified) from `STalign/_cpp/` of the original repository, including
  `pocketfft`. The source repository, the exact commit ID, and how to
  check or update the copy are in
  [`src/README.md`](https://github.com/BIMSBbioinfo/RSTalign/blob/main/src/README.md).

## Installation

You can install RSTalign from R-universe:

``` r

install.packages('RSTalign', repos = c('https://bimsbbioinfo.r-universe.dev',
                                       'https://cloud.r-project.org'))
```

The development version is compiled when it is installed, so it needs a
C++17 compiler (Xcode command line tools on macOS, Rtools on Windows)
and Rcpp.

``` r

devtools::install_github("BIMSBbioinfo/RSTalign")
```

## Usage

The cells of the source and of the target are data frames with columns
`x` and `y` (or matrices with two columns), in the same units.

[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
has no affine pre-fit, so the source has to start in roughly the pose of
the target. A rotation and a shift, or any other affine map, is written
as a `2 x 3` matrix `[L | t]` acting on `(x, y)`;
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md)
applies it to the cells. To get the matrix by pointing at matching
structures instead of guessing an angle,
[`landmark_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/landmark_affine.md)
(it needs the `shiny` package) opens a Shiny app that rasterizes the two
clouds, lets you click landmark pairs (source first, then target), and
returns the least-squares matrix once you press Done. The whole workflow
is then:

1.  initial alignment (using interactive Shiny application)

``` r

library(RSTalign)
M0 <- landmark_affine(source_cells, target_cells)    # click >= 3 pairs, check the overlay, Done
source_start <- apply_affine(source_cells, M0)
```

2.  rasterize both sets of cells into density images (here with 30 µm
    pixels)

``` r

src <- rasterize(source_start$x, source_start$y, dx = 30, blur = 1.5)
tgt <- rasterize(target_cells$x, target_cells$y, dx = 30, blur = 1.5)
```

3.  LDDMM: the fit holds the affine `A`, the velocity field `v` and the
    deformed source image `AI`

``` r

res <- lddmm(xI = list(src$y, src$x), I = src$M,
             xJ = list(tgt$y, tgt$x), J = tgt$M, niter = 3000)
```

4.  move the cells by the fitted map; they must be in the pose of the
    image that was fitted, so `source_start` and not `source_cells`

``` r

moved_cells <- transform_points(source_start, res)
```
