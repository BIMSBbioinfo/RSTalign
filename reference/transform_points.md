# Move points by a fitted LDDMM map

Applies the map found by
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
to points: the cells of the source go to their positions in the target.
This is the R counterpart of `transform_points_source_to_target` of the
Python package STalign.

## Usage

``` r
transform_points(points, fit, exact_inverse = TRUE)
```

## Arguments

- points:

  A data frame with columns `x` and `y` (other columns are kept), or a
  matrix with two columns (x, y). The positions must be finite.

- fit:

  The result of
  [`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
  (a 2D fit): the list with `A`, `v` and `xv`.

- exact_inverse:

  Use the exact inverse of the fitted backward map (`TRUE`), or forward
  Euler steps (`FALSE`), the map of earlier STalign versions.

## Value

`points` with the moved positions, in the same form (data frame or
matrix).

## Details

The points must be in the pose of the image that was given to
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
as the source. When the source cells were moved by
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md)
before
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md),
as in
[`vignette("lddmm-merfish")`](http://bioinformatics.mdc-berlin.de/RSTalign/articles/lddmm-merfish.md),
these are the moved cells, and the result is in the coordinates of the
target cells. The initial `2 x 3` matrix of
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md)
is not part of the fit and is not applied here.

The map is the flow of the fitted velocity field `fit$v`, then the
fitted affine `fit$A` (`fit$A` is the small correction
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
found on top of the matrix that moved the cells, and it is part of the
fit).
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
fits the backward map, from target to source. By default the points
follow its exact inverse, solved step by step as in STalign, and not
forward Euler steps, which invert it only up to an error of order
`1 / nt`; on real data that error is several micrometers on average and
up to about 100 micrometers (Python STalign, 1.1).

It is the map that the landmark term of
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
applies, and the code is the engine's own: the points are handed to the
compiled engine as landmarks of a fit with the velocity field and the
affine of `fit`, and nothing is fitted. For landmarks moved by a fit,
the positions are those of `fit$pointsIt`.

Positions are `(x, y)` and the axes of the fitted images are `(y, x)`,
as in `lddmm(xI = list(src$y, src$x), ...)` with the output of
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md),
which is the layout this function assumes. Only 2D fits are supported:
the 3D engine has no landmark map.

## See also

[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md),
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md),
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)

## Examples

``` r
# two blobs, the second one moved by (+5 rows, -3 columns), and cells placed on the first
blob <- function(y, x, cy, cx, w) outer(y, x, function(Y, X) exp(-((Y - cy)^2 + (X - cx)^2) / (2 * w^2)))
y <- seq(-30, 30); x <- seq(-40, 40)
I <- blob(y, x, -5, 8, 6) + 0.6 * blob(y, x, 10, -12, 4)
J <- blob(y, x, 0, 5, 6) + 0.6 * blob(y, x, 15, -15, 4)
fit <- lddmm(list(y, x), I, list(y, x), J, a = 8, sigmaM = 0.3, sigmaR = 5e3,
             epL = 1e-5, epT = 1e-2, epV = 0.2, niter = 100)
cells <- data.frame(x = c(8, -12), y = c(-5, 10), id = c("a", "b"))
transform_points(cells, fit)  # about (+5 rows, -3 columns) away, in (x, y): x - 3, y + 5
#>            x          y id
#> 1   5.397526 -0.6370628  a
#> 2 -14.365931 13.9782427  b
```
