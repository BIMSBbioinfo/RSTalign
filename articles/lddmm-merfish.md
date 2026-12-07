# Aligning two MERFISH mouse-brain sections with RSTalign

This vignette aligns two real single-cell spatial datasets: coronal
sections of the adult mouse brain from matched positions, measured by
MERFISH. It follows the STalign tutorial “Aligning two coronal sections
of adult mouse brain from MERFISH”, with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
and
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
in place of the Python calls. The recipe is the usual one for point
data: rotate the source by hand into roughly the same pose, turn both
sets of cells into density images, and let
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
find the remaining affine part and the nonlinear deformation.

The alignment engine is the one of
[STalign](https://github.com/JEFworks-Lab/STalign) (Clifton et al.,
2023, *Nature Communications*, <doi:10.1038/s41467-023-43915-7>), which
RSTalign makes available from R. If you use it, please cite that paper
(`citation("RSTalign")`).

## The data

The two tables are in the package’s `inst/extdata` folder. Each has one
row per cell, with its position (`center_x`, `center_y`) and a few other
columns that alignment does not use. We take the positions only. They
are in micrometers.

``` r

library(RSTalign)

read_cells <- function(file) {
  d <- read.csv(system.file("extdata", file, package = "RSTalign"))
  data.frame(x = d$center_x, y = d$center_y)
}
source_cells <- read_cells("datasets_mouse_brain_map_BrainReceptorShowcase_Slice2_Replicate3_cell_metadata_S2R3.csv.gz")
target_cells <- read_cells("datasets_mouse_brain_map_BrainReceptorShowcase_Slice2_Replicate2_cell_metadata_S2R2.csv.gz")

# replicate 3 is the source, replicate 2 the target
c(source = nrow(source_cells), target = nrow(target_cells))
#> source target 
#>  85958  84172
rbind(source = colMeans(source_cells), target = colMeans(target_cells))
#>               x        y
#> source 5144.960 3901.513
#> target 4991.189 5282.806
```

``` r

red   <- rgb(0.85, 0.10, 0.45, 0.30)
green <- rgb(0.10, 0.65, 0.25, 0.30)

# the two clouds on one set of axes (y up, as in the data)
overlay_points <- function(a, b, main, xlim = range(a$x, b$x), ylim = range(a$y, b$y)) {
  plot(NA, xlim = xlim, ylim = ylim, asp = 1, xlab = "x (µm)", ylab = "y (µm)", main = main)
  points(a$x, a$y, pch = ".", col = red)
  points(b$x, b$y, pch = ".", col = green)
}
both_x <- range(source_cells$x, target_cells$x)
both_y <- range(source_cells$y, target_cells$y)
par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
overlay_points(source_cells, source_cells[0, ], "Source (replicate 3)", both_x, both_y)
overlay_points(target_cells[0, ], target_cells, "Target (replicate 2)", both_x, both_y)
overlay_points(source_cells, target_cells, "Both, as measured", both_x, both_y)
```

![](lddmm-merfish_files/figure-html/raw-points-1.png)

The two sections show the same structures (the outline of the cortex,
and the paired structure near the middle), but the target is rotated and
bent: no rigid motion will align them, which is why the nonlinear part
of
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
is needed.

## A rough initial alignment

[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
refines an alignment by gradient descent, so it needs to start from
roughly the right pose. RSTalign has no automatic pre-fit, so we do this
step by hand, as the STalign tutorial does: rotate the source clockwise
about its center, then move its center onto the center of the target.

### The start pose as a 2 x 3 matrix

A rotation plus a shift is an affine map, and the natural way to write
one down is a `2 x 3` matrix `M = [L | t]`, which takes a position
`(x, y)` to `L %*% c(x, y) + t`. That is what
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md)
takes, and what
[`affine_from_landmarks()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/affine_from_landmarks.md)
and the app described below return. Here `L` is the clockwise rotation,
and `t` is chosen so that the centroid of the source lands on the
centroid of the target:

``` r

# the 2 x 3 matrix that rotates clockwise by `degrees` about the centroid of `from` and moves that
# centroid onto the centroid of `to`:  L = rotation,  t = centroid(to) - L %*% centroid(from)
rotation_affine <- function(degrees, from, to) {
  th <- -degrees * pi / 180
  L <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2)
  unname(cbind(L, colMeans(to) - as.vector(L %*% colMeans(from))))
}

M0 <- rotation_affine(45, source_cells, target_cells)
round(M0, 3)
#>        [,1]  [,2]      [,3]
#> [1,]  0.707 0.707 -1405.633
#> [2,] -0.707 0.707  6162.055
```

The first two columns are the rotation (cosine 0.707 on the diagonal),
the last is the shift in micrometers. The matrix is applied to the cells
with
[`apply_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/apply_affine.md),
which keeps any other columns of a data frame and returns the moved `x`
and `y`:

``` r

source_start <- apply_affine(source_cells, M0)
rbind(source = colMeans(source_start), target = colMeans(target_cells))  # same centroid now
#>               x        y
#> source 4991.189 5282.806
#> target 4991.189 5282.806
```

The angle is found by eye. Three candidates are shown below, and 45
degrees, the tutorial’s choice, looks best of the three: it leaves the
least tissue of the source sticking out.

``` r

par(mfrow = c(1, 3), mar = c(4, 4, 2, 1))
for (degrees in c(35, 45, 55)) {
  overlay_points(apply_affine(source_cells, rotation_affine(degrees, source_cells, target_cells)),
                 target_cells, paste("Rotated by", degrees, "degrees"))
}
```

![](lddmm-merfish_files/figure-html/rotate-1.png)

This `M0` is **not** the matrix `res$A` that
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
returns later. `M0` is `2 x 3`, acts on cells in `(x, y)` order and is
applied before the images are made. `res$A` is `3 x 3`, acts on the
image coordinates in `(row, column) = (y, x)` order and is what remains
to be found after `M0`.

## Choosing the start pose by landmarks

Trying angles by eye, as above, only gets you so far. It is often easier
to point at a few structures that are in both sections.
[`landmark_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/landmark_affine.md)
opens a small Shiny app for that (it needs the `shiny` package, which is
only suggested). It rasterizes the two sets of cells with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
(at a coarser default pixel size than below, which `dx` changes) and
shows the two images side by side. You click a structure on the source,
then the same structure on the target, and repeat. From the third pair
on, the app fits the affine map through the pairs by least squares and
shows the moved source over the target in a third panel (white where
they agree), together with the matrix and the error left at each
landmark. When the overlay looks right, press **Done**.

``` r

# opens the app in your browser; returns the 2 x 3 matrix when you press Done
M0 <- landmark_affine(source_cells, target_cells)

# used exactly like the hand-made matrix above
source_start <- apply_affine(source_cells, M0)
```

The matrix is also printed to the console as code that you can paste
into a script, so the alignment can be repeated without opening the app.
Use at least 3 pairs that do not lie on a line; more pairs average out
the error of each click, which is about one screen pixel (a few tens of
micrometers at the default pixel size).
[`affine_from_landmarks()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/affine_from_landmarks.md)
does the same fit from landmark coordinates that you already have, for
example from another tool:

``` r

# three cells of the source and where M0 puts them: the matrix is recovered from the pairs
pick <- c(1000, 5000, 9000)
all.equal(affine_from_landmarks(source_cells[pick, ], source_start[pick, ]), M0)
#> [1] TRUE
```

## From cells to images

[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
turns each cloud into a density image, with 30 µm pixels and a Gaussian
kernel of `blur = 1.5` pixels (so a standard deviation of 3 pixels, 90
µm), the values of the STalign tutorial. Each cloud gets its own grid,
and the result is a list with the pixel coordinates `x` (columns) and
`y` (rows) and the image `M`, channels first, whose first image axis is
the row axis (`y`). That is the layout
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
takes.

``` r

src <- rasterize(source_start$x, source_start$y, dx = 30, blur = 1.5)
tgt <- rasterize(target_cells$x, target_cells$y, dx = 30, blur = 1.5)
rbind(source = dim(src$M)[2:3], target = dim(tgt$M)[2:3])  # rows (y) and columns (x) of each image
#>        [,1] [,2]
#> source  323  345
#> target  342  326
range(src$M)
#> [1] 0.000000 4.004951
```

We do not rescale the images. Each cell adds a total of 1, so the values
are cells per pixel (at most about 4 here), which is a scale the default
step sizes of
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
cope with.

``` r

pal <- colorRampPalette(c("white", "navy"))(64)
xlim <- range(src$x, tgt$x); ylim <- range(src$y, tgt$y)
show_image <- function(r, main) {
  image(r$x, r$y, t(r$M[1, , ]), col = pal, asp = 1, xlim = xlim, ylim = ylim,
        xlab = "x (µm)", ylab = "y (µm)", main = main)
}
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
show_image(src, "Source image (rotated)")
show_image(tgt, "Target image")
```

![](lddmm-merfish_files/figure-html/images-1.png)

## Aligning

We only set the number of iterations. Every other argument keeps its
default, so this also shows that the defaults work on data at this scale
(micrometers, cells per pixel). The STalign tutorial runs 10000
iterations with a smaller velocity step (`epV = 50`); with the larger
default step the fit settles in about 3000 (the energy plot at the end
shows it).

``` r

res <- lddmm(
  xI = list(src$y, src$x), I = src$M,   # source: rows = y, columns = x
  xJ = list(tgt$y, tgt$x), J = tgt$M,   # target, on its own grid
  niter = 3000,
  num_threads = 2
)
names(res)
#> [1] "A"     "v"     "xv"    "WM"    "WB"    "WA"    "AI"    "fAI"   "Esave"
```

`res$AI` is the deformed source on the target’s grid, channels first.

## Before and after

The top row overlays the images: the source in magenta, the target in
green, white where they agree. The bottom row shows the target’s cells
(green dots) over the source image, before and after. “Before” is the
source after the rotation above and before
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md).
It needs a lookup onto the target’s grid for the picture (the “after”
image is already on it).

``` r

# the image `img` (on the grid `from`, a list with x and y) looked up at the pixels of `to`
on_grid <- function(img, from, to) {
  i <- round((to$y - from$y[1]) / (from$y[2] - from$y[1])) + 1
  j <- round((to$x - from$x[1]) / (from$x[2] - from$x[1])) + 1
  out <- matrix(0, length(to$y), length(to$x))
  ok_i <- i >= 1 & i <= length(from$y); ok_j <- j >= 1 & j <= length(from$x)
  out[ok_i, ok_j] <- img[i[ok_i], j[ok_j]]
  out
}

I0 <- on_grid(src$M[1, , ], src, tgt)   # source on the target grid, before lddmm()
AI <- res$AI[1, , ]                     # deformed source, after
J  <- tgt$M[1, , ]                      # target

scale01 <- function(M) pmin(M / quantile(M, 0.995), 1)

# source image in magenta (and target in green) on black, drawn on the grid `g`; optionally the
# target cells on top
plot_overlay <- function(s, t = NULL, g, main, cells = NULL) {
  dx <- g$x[2] - g$x[1]; dy <- g$y[2] - g$y[1]
  plot(NA, xlim = range(g$x), ylim = range(g$y), asp = 1, xlab = "x (µm)", ylab = "y (µm)",
       main = main)
  s <- scale01(s)
  t <- if (is.null(t)) 0 * s else scale01(t)
  cols <- matrix(rgb(s, t, s), nrow(s))
  # rasterImage draws row 1 at the top, our row 1 is the smallest y: flip
  rasterImage(as.raster(cols[nrow(cols):1, ]), min(g$x) - dx / 2, min(g$y) - dy / 2,
              max(g$x) + dx / 2, max(g$y) + dy / 2, interpolate = FALSE)
  if (!is.null(cells)) points(cells$x, cells$y, pch = ".", col = rgb(0.2, 1, 0.4, 0.15))
}

par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
plot_overlay(I0, J, tgt, "Before: source (magenta) + target (green)")
plot_overlay(AI, J, tgt, "After: deformed source + target")
plot_overlay(I0, NULL, tgt, "Before: target cells on the source", cells = target_cells)
plot_overlay(AI, NULL, tgt, "After: target cells on the deformed source", cells = target_cells)
```

![](lddmm-merfish_files/figure-html/before-after-1.png)

The outline of the section now follows the target’s, including the upper
right edge where the source stuck out, and the structure in the middle
lines up. Some mismatch is left, mostly where one section contains
tissue or cells that the other lacks. These are two separate tissue
sections, not one section measured twice, so a perfect match is not
possible.

In numbers, over the pixels of the target image:

``` r

rmse <- function(a, b) sqrt(mean((a - b)^2))
rbind(
  before = c(rmse = rmse(I0, J), correlation = cor(as.vector(I0), as.vector(J))),
  after  = c(rmse = rmse(AI, J), correlation = cor(as.vector(AI), as.vector(J)))
)
#>             rmse correlation
#> before 0.4350248   0.8525587
#> after  0.2000637   0.9726930
```

## What was found

`res$A` maps source coordinates to target coordinates in **(row, column)
= (y, x)** order, and applies to the *rotated* source. Because we
rotated by hand first, it is nearly the identity: a shift of a few
micrometers and a change of under 1% in the linear part. The deformation
that bends one section onto the other is in the velocity field `v`.

``` r

round(res$A, 3)
#>       [,1]   [,2]   [,3]
#> [1,] 1.001 -0.005 -6.290
#> [2,] 0.002  1.002  4.215
#> [3,] 0.000  0.000  1.000
dim(res$v)                          # time steps, rows, columns of the velocity grid, (y, x)
#> [1]  3 78 83  2
round(max(sqrt(res$v[, , , 1]^2 + res$v[, , , 2]^2))) # largest velocity (µm per unit time)
#> [1] 842
```

## Moving the cells

The images were the means of finding the map.
[`transform_points()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/transform_points.md)
applies it to the cells themselves. Give it the cells in the pose the
source image had when it was fitted, here `source_start` (the cells
after `M0`, not `source_cells`), and it returns them in the target’s
coordinates. It applies the whole fitted map, the flow of `res$v` and
then `res$A`, and it keeps the other columns of a data frame. `M0` is
not applied again.

``` r

moved_cells <- transform_points(source_start, res)
head(moved_cells)
#>          x        y
#> 1 1149.763 7938.925
#> 2 1182.329 8020.151
#> 3 1159.805 8020.701
#> 4 1163.766 8036.919
#> 5 1152.576 7959.663
#> 6 1159.881 7988.879

# how far the cells moved, in micrometers
moved_by <- sqrt((moved_cells$x - source_start$x)^2 + (moved_cells$y - source_start$y)^2)
round(summary(moved_by))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>       2     192     294     291     381     810
```

The source cells (magenta) are drawn over the target cells (green)
before and after:

``` r

par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
overlay_points(source_start, target_cells, "Before: rotated source cells", both_x, both_y)
overlay_points(moved_cells, target_cells, "After: moved source cells", both_x, both_y)
```

![](lddmm-merfish_files/figure-html/cells-after-1.png)

## Convergence

`Esave` holds the energy of every iteration: the total `E`, the matching
term `EM` and the regularization term `ER`. The fit has settled when the
curve is flat; if it is still falling, raise `niter`.

``` r

energy <- res$Esave[, c("E", "EM", "ER")]
energy[energy <= 0] <- NA  # ER is exactly 0 at the first iteration, where v is still 0
par(mar = c(4, 4, 1, 1))
matplot(energy, type = "l", lty = 1, lwd = 2, log = "y",
        col = c("black", "firebrick", "steelblue"), xlab = "iteration", ylab = "energy")
legend("right", c("E", "EM", "ER"), col = c("black", "firebrick", "steelblue"), lwd = 2, bty = "n")
```

![](lddmm-merfish_files/figure-html/energy-1.png)

## What is not covered

[`transform_points()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/transform_points.md)
moves cells from the source to the target. It has no backward direction
(target to source), and it works on 2D fits only. There is also no
ground truth for these data, so the quality is judged from the overlays
and the image difference above.
