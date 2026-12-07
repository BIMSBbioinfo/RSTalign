# Aligning two MERFISH mouse-brain sections with RSTalign

This vignette aligns the cells of two MERFISH datasets: coronal sections
of the adult mouse brain from matched positions. The data are from the
[Vizgen MERFISH mouse brain
map](https://info.vizgen.com/mouse-brain-map). We use the second and
third replicates of the second sample: S2R3 is the *source* and S2R2 is
the *target*.

The workflow is similar to the original [STalign
tutorial](https://jef.works/STalign/notebooks/merfish-merfish-alignment.html)
for these data. First, the source is moved into roughly the same pose as
the target by an affine transformation, given as a matrix or chosen by
clicking matching landmarks in a Shiny app. Then both sets of cells are
rasterized into density images, and large deformation diffeomorphic
metric mapping (LDDMM) finds the remaining affine part and the non-rigid
deformation between the images. Finally, the fitted map is applied to
the cells themselves.

RSTalign runs the alignment engine of
[STalign](https://github.com/JEFworks-Lab/STalign) (Clifton et al.,
2023, *Nature Communications*, <doi:10.1038/s41467-023-43915-7>) from R.
If you use it, please cite that paper (`citation("RSTalign")`).

``` r

library(ggplot2)
library(patchwork)
library(RSTalign)
```

## MERFISH data

We read the `x` and `y` coordinates of the cells, which are in
micrometers. The other columns of the tables are not needed for the
alignment.

``` r

read_cells <- function(file) {
  d <- read.csv(system.file("extdata", file, package = "RSTalign"))
  data.frame(x = d$center_x, y = d$center_y)
}
source_cells <- read_cells("datasets_mouse_brain_map_BrainReceptorShowcase_Slice2_Replicate3_cell_metadata_S2R3.csv.gz")
target_cells <- read_cells("datasets_mouse_brain_map_BrainReceptorShowcase_Slice2_Replicate2_cell_metadata_S2R2.csv.gz")
head(source_cells)
#>          x        y
#> 1 617.9166 2666.520
#> 2 596.8080 2763.450
#> 3 578.8800 2748.978
#> 4 572.6160 2766.690
#> 5 608.3640 2687.418
#> 6 597.2940 2719.332
head(target_cells)
#>         x        y
#> 1 594.918 5628.150
#> 2 576.450 5762.286
#> 3 564.462 5721.624
#> 4 538.164 5605.476
#> 5 610.362 5652.936
#> 6 547.668 5647.536
```

The two sections show the same structures (the outline of the cortex,
and the paired structure near the middle), but the target is rotated and
bent. No rigid motion will align them, which is why the non-rigid
alignment of
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
is needed. The source is drawn in red and the target in green.

``` r

ggplot() +
  geom_point(aes(x, y, colour = "Source"), data = source_cells, shape = ".", alpha = 0.5) +
  geom_point(aes(x, y, colour = "Target"), data = target_cells, shape = ".", alpha = 0.5) +
  scale_colour_manual(
    name   = NULL,
    values = c(Source = "red", Target = "green"),
    breaks = c("Target", "Source")
  ) +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1))) +
  coord_equal() +
  labs(title = "Cells as measured", x = "x (µm)", y = "y (µm)") +
  theme_classic()
```

![](lddmm-merfish_files/figure-html/raw-points-1.png)

## The initial alignment

[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
refines an alignment by gradient descent, so the source has to start in
roughly the pose of the target. RSTalign does not find this start
automatically. You give it as an affine transformation, a `2 x 3` matrix
`M = [L | t]` that takes a position `(x, y)` to `L %*% c(x, y) + t`, for
example one found by selecting matching landmarks in the two sections.

[`landmark_affine()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/landmark_affine.md)
opens an interactive Shiny app for this. It rasterizes the two sets of
cells with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md),
for display only (the pixel size defaults to about 1/250 of the largest
extent, and `dx` changes it), and shows the two images side by side. You
click a structure on the source, then the same structure on the target,
and repeat. From the third pair on, the app fits the affine map through
the pairs by least squares and shows the moved source over the target in
a third panel (white where they agree), together with the matrix and the
error left at each landmark. When the overlay looks right, press
**Done**.

``` r

# opens the app in your browser and returns the 2 x 3 matrix when you press Done
M0 <- landmark_affine(source_cells, target_cells)
```

![](../inst/images/shinyapp.png)

The resulting affine transformation matrix `M0` is used to perform the
initial alignment of cell coordinates.

``` r

# move the source cells with it
source_start <- apply_affine(source_cells, M0)
```

[`affine_from_landmarks()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/affine_from_landmarks.md)
does the same fit from landmark coordinates that you already have, for
example from another tool:

``` r

# three cells of the source and where M0 puts them: the matrix is recovered from the pairs
pick <- c(1000, 5000, 9000)
all.equal(affine_from_landmarks(source_cells[pick, ], source_start[pick, ]), M0)
```

The app is interactive, so here we use a fixed start instead, the choice
of the STalign tutorial: a clockwise rotation by 45 degrees, followed by
the shift that puts the centroid of the source on the centroid of the
target. The first two columns of `M0` are the rotation, and the last is
the shift in micrometers.

``` r

s <- sqrt(2) / 2
L <- matrix(c( s, s,
              -s, s), nrow = 2, byrow = TRUE)
shift <- colMeans(target_cells) - as.vector(L %*% colMeans(source_cells))
M0 <- unname(cbind(L, shift))
round(M0, 3)
#>        [,1]  [,2]      [,3]
#> [1,]  0.707 0.707 -1405.633
#> [2,] -0.707 0.707  6162.055

source_start <- apply_affine(source_cells, M0)
```

``` r

ggplot() +
  geom_point(aes(x, y, colour = "Source"), data = source_start, shape = ".", alpha = 0.5) +
  geom_point(aes(x, y, colour = "Target"), data = target_cells, shape = ".", alpha = 0.5) +
  scale_colour_manual(
    name   = NULL,
    values = c(Source = "red", Target = "green"),
    breaks = c("Target", "Source")
  ) +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1))) +
  coord_equal() +
  labs(title = "Cells after the initial alignment", x = "x (µm)", y = "y (µm)") +
  theme_classic()
```

![](lddmm-merfish_files/figure-html/affine-points-1.png)

## Rasterizing cell coordinates

To run LDDMM, we first turn the cell coordinates into images.
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
turns each cloud into a density image with 30 µm pixels. Each cell adds
a Gaussian kernel of `blur = 1.5` pixels, so its standard deviation is 3
pixels (90 µm). The result is a list with the coordinates of the pixel
columns (`x`) and rows (`y`), and the image `M`, a matrix with one row
per `y`. That is the layout
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
takes. Each cloud gets its own grid.

``` r

src <- rasterize(source_start$x, source_start$y, dx = 30, blur = 1.5)
tgt <- rasterize(target_cells$x, target_cells$y, dx = 30, blur = 1.5)

# visualize rasterized cells
img_src <- src$M/max(src$M)
img_tgt <- tgt$M/max(src$M)

raster <- function(M, x = NULL, y = NULL){
  x <- seq_len(ncol(M)); y <- seq_len(nrow(M))
  data.frame(x = rep(x, each = length(y)), 
             y = rep(y, times = length(x)),
             value = as.vector(M)) 
}

g_list <- list()
img_list <- list(img_src, img_tgt)
for(i in 1:2){
  g_list[[i]] <- ggplot(raster(img_list[[i]]), ggplot2::aes(x, y, fill = value)) +
  geom_raster() +
  scale_fill_gradient(low = "black", high = "white", limits = c(0, 1),
                                 oob = scales::squish) +
  coord_fixed(expand = FALSE) + 
  theme(legend.position = "none") + 
  labs(title = title, x = "x (µm)", y = "y (µm)")
}
g_list[[1]] <- g_list[[1]] + labs(title = "Source (after the initial alignment)", x = "x (µm)", y = "y (µm)")
g_list[[2]] <- g_list[[2]] + labs(title = "Target", x = "x (µm)", y = "y (µm)")
patchwork::wrap_plots(g_list)
```

![](lddmm-merfish_files/figure-html/rasterize-1.png)

## LDDMM Alignment

We only set the number of iterations. Every other argument keeps its
default, which also shows that the defaults work for data at this scale
(micrometers, cells per pixel). The STalign tutorial runs 10,000
iterations with a smaller velocity step (`epV = 50`). With the larger
default step the fit settles after about 3,000 (the energy plot below
shows it).

``` r

res <- lddmm(
  xI = list(src$y, src$x), I = src$M,  
  xJ = list(tgt$y, tgt$x), J = tgt$M,  
  niter = 3000,
  num_threads = 2
)
names(res)
#> [1] "A"     "v"     "xv"    "WM"    "WB"    "WA"    "AI"    "fAI"   "Esave"
```

`res$A` maps source coordinates to target coordinates in **(row, column)
= (y, x)** order, and acts on the initially aligned source
(`source_start`). Because we aligned by hand first, it is nearly the
identity: a shift of a few micrometers and a change of under 1% in the
linear part. The deformation that bends one section onto the other is in
the velocity field `v`.

``` r

round(res$A, 3)
#>       [,1]   [,2]   [,3]
#> [1,] 1.001 -0.005 -6.290
#> [2,] 0.002  1.002  4.215
#> [3,] 0.000  0.000  1.000

# time steps, rows, columns of the velocity grid, (y, x)
dim(res$v)                         
#> [1]  3 78 83  2

# largest velocity (µm per unit time)
round(max(sqrt(res$v[, , , 1]^2 + res$v[, , , 2]^2))) 
#> [1] 842
```

`res$AI` is the deformed source on the target’s grid, a matrix with one
row per `y` like the images above. The figure compares it with the
target on the same scale as above. The right panel shows their
difference: red where the deformed source has more cells per pixel than
the target, blue where it has fewer.

## Convergence

`Esave` holds the energy of every iteration: the total `E`, the matching
term `EM` and the regularization term `ER`. The fit has settled when the
curves are flat. If they are still falling, raise `niter`.

``` r

energy <- data.frame(iteration = rep(seq_len(nrow(res$Esave)), 3),
                     term = rep(c("E", "EM", "ER"), each = nrow(res$Esave)),
                     value = as.vector(res$Esave[, c("E", "EM", "ER")]))

# ER is exactly 0 at the first iteration, where v is still 0
energy <- energy[energy$value > 0, ]  

ggplot(energy, aes(iteration, value, colour = term)) +
  geom_line(linewidth = 0.8) +
  scale_y_log10() +
  scale_colour_manual(name = NULL,
                      values = c(E = "black", EM = "firebrick", ER = "steelblue"),
                      labels = c(E = "E (total)", EM = "EM (matching)", ER = "ER (regularization)")) +
  labs(x = "iteration", y = "energy") +
  theme_classic()
```

![](lddmm-merfish_files/figure-html/energy-1.png)

## Transforming cell coordinates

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
```

The source cells (red) are drawn over the target cells (green) before
and after, on the same axes:

``` r

g_list <- list()
data_list <- list(source_start, moved_cells)
for(i in 1:2){
  g_list[[i]] <- ggplot() +
  geom_point(aes(x, y, colour = "Source"), data = data_list[[i]], shape = ".", alpha = 0.5) +
  geom_point(aes(x, y, colour = "Target"), data = target_cells, shape = ".", alpha = 0.5) +
  scale_colour_manual(
    name   = NULL,
    values = c(Source = "red", Target = "green"),
    breaks = c("Target", "Source")
  ) +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1))) +
  coord_equal() +
  labs(title = "Source (after LDDMM alignment)", x = "x (µm)", y = "y (µm)") +
  theme_classic()
}
g_list[[1]] <- g_list[[1]] + labs(title = "Source (after initial alignment)", x = "x (µm)", y = "y (µm)")
g_list[[2]] <- g_list[[2]] + labs(title = "Source (after LDDMM alignment)", x = "x (µm)", y = "y (µm)")
g_list[[1]] + g_list[[2]] + patchwork::plot_layout(guides = "collect")
```

![](lddmm-merfish_files/figure-html/cells-after-1.png)

## Limitations

[`transform_points()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/transform_points.md)
moves cells from the source to the target. It has no backward direction
(target to source), and it works on 2D fits only. There is also no
ground truth for these data, so the quality of the alignment is judged
from the overlays and the image difference above.
