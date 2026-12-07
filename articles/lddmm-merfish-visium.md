# Aligning MERFISH cells to a Visium H&E image with RSTalign

This vignette aligns the cells of a MERFISH dataset to a histology
image. The source is the section of the [MERFISH mouse brain
map](https://info.vizgen.com/mouse-brain-map) of the [MERFISH
vignette](http://bioinformatics.mdc-berlin.de/RSTalign/articles/lddmm-merfish.md)
(S2R3). The target is an H&E-stained image of a coronal section of the
adult mouse brain from a Visium experiment of 10x Genomics, from a
different sample (and different tissue block) at about the same position
along the anterior-posterior axis.

It is the image of the [MERFISH to Visium
tutorial](https://jef.works/STalign/notebooks/merfish-visium-alignment.html)
of STalign, which this vignette follows.

The workflow is that of the MERFISH vignette, with two differences. The
target is an image, so rasterization is only performed on the MERFISH
data, and the image shows one hemisphere of the brain, while the MERFISH
section shows both.

``` r

library(EBImage)
library(ggplot2)
library(patchwork)
library(RSTalign)
```

## The data

The source cells are read as in the MERFISH vignette, from the `x` and
`y` coordinates, which are in micrometers.

``` r

read_cells <- function(file) {
  d <- read.csv(system.file("extdata", file, package = "RSTalign"))
  data.frame(x = d$center_x, y = d$center_y)
}
source_cells <- read_cells("datasets_mouse_brain_map_BrainReceptorShowcase_Slice2_Replicate3_cell_metadata_S2R3.csv.gz")
head(source_cells)
#>          x        y
#> 1 617.9166 2666.520
#> 2 596.8080 2763.450
#> 3 578.8800 2748.978
#> 4 572.6160 2766.690
#> 5 608.3640 2687.418
#> 6 597.2940 2719.332
```

STalign scales the image to the range 0 to 1 before the alignment, and
so does
[`normalize()`](https://rdrr.io/pkg/BiocGenerics/man/normalize.html) of
EBImage.

``` r

he <- readImage(system.file("extdata", "adut_mouse_brain_visium.png", package = "RSTalign"))
he <- normalize(he, separate = FALSE)
he
#> Image 
#>   colorMode    : Color 
#>   storage.mode : double 
#>   dim          : 1838 2000 3 
#>   frames.total : 3 
#>   frames.render: 1 
#> 
#> imageData(object)[1:5,1:6,1]
#>           [,1]      [,2]      [,3]      [,4]      [,5]      [,6]
#> [1,] 1.0000000 1.0000000 1.0000000 1.0000000 1.0000000 1.0000000
#> [2,] 0.9894981 0.9894981 0.9894981 0.9894981 0.9894981 0.9894981
#> [3,] 0.9675552 0.9543894 0.9482591 0.9482591 0.9482591 0.9543894
#> [4,] 0.9526477 0.9350933 0.9350933 0.9350933 0.9350933 0.9350933
#> [5,] 0.9526477 0.9350933 0.9350933 0.9350933 0.9350933 0.9350933
```

Here are the two data sets. The cells have `y` pointing up, and the rows
of an image count downward, so the `y` axis of the image is reversed.
This way the dorsal side is at the top in both.

``` r

g_source <- ggplot(source_cells, aes(x, y)) +
  geom_point(shape = ".", alpha = 0.5) +
  coord_equal() +
  labs(title = "MERFISH cells (source)", x = "x (µm)", y = "y (µm)") +
  theme_classic()

g_target <- ggplot() +
  annotation_raster(as.raster(he), xmin = 0.5, xmax = dim(he)[1] + 0.5,
                              ymin = dim(he)[2] + 0.5, ymax = 0.5) +
  expand_limits(x = c(0.5, dim(he)[1] + 0.5), y = c(0.5, dim(he)[2] + 0.5)) +
  scale_y_reverse() +
  coord_fixed(expand = FALSE) +
  labs(title = "H&E image (target)", x = "x (pixels)", y = "y (pixels)") +
  theme_classic()

g_source + g_target
```

![](lddmm-merfish-visium_files/figure-html/raw-1.png)

## The initial alignment

As in the MERFISH vignette,
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
needs the source to start in roughly the pose of the target, which we
give as an affine transformation found from matching landmarks.

``` r

landmarks <- data.frame(
  landmark = c("dentate gyrus", "ventral notch", "lateral notch"),
  cell_x  = c(5470, 6750, 9680), cell_y  = c(4880, 1000, 3450),   # source (µm)
  image_x = c( 695,  952, 1505), image_y = c(1045, 1700, 1320)    # target (pixels)
)
landmarks
#>        landmark cell_x cell_y image_x image_y
#> 1 dentate gyrus   5470   4880     695    1045
#> 2 ventral notch   6750   1000     952    1700
#> 3 lateral notch   9680   3450    1505    1320
```

The figure shows the landmarks on a density image of the cells, made
with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md)
for display only, and on the image. The dashed line is the midline: the
image shows the half to its right. The image is shown in the window that
holds the tissue.

``` r

shown <- rasterize(source_cells$x, source_cells$y, dx = 30, blur = 1.5)

# the density image, one row per y
shown_frame <- expand.grid(y = shown$y, x = shown$x)
shown_frame$value <- as.vector(shown$M)

p_source <- ggplot(shown_frame, aes(x, y, fill = value)) +
  geom_raster() +
  scale_fill_gradientn(colours = gray.colors(256, start = 0, end = 1), guide = "none") +
  geom_vline(xintercept = 4900, colour = "cyan", linetype = "dashed") +
  geom_point(aes(cell_x, cell_y), data = landmarks, inherit.aes = FALSE,
             shape = 21, fill = "yellow", size = 3) +
  geom_text(aes(cell_x, cell_y, label = seq_len(3)), data = landmarks, inherit.aes = FALSE,
            colour = "yellow", fontface = "bold", hjust = -1) +
  coord_fixed(xlim = c(0, 10500), expand = FALSE) +
  labs(title = "Source", x = "x (µm)", y = "y (µm)") +
  theme_classic()

p_target <- ggplot() +
  annotation_raster(as.raster(he), xmin = 0.5, xmax = dim(he)[1] + 0.5,
                              ymin = dim(he)[2] + 0.5, ymax = 0.5) +
  geom_point(aes(image_x, image_y), data = landmarks, shape = 21, fill = "yellow", size = 3) +
  geom_text(aes(image_x, image_y, label = seq_len(3)), data = landmarks,
            colour = "yellow", fontface = "bold", hjust = -1) +
  scale_y_reverse() +
  coord_fixed(xlim = c(380, 1620), ylim = c(1920, 510), expand = FALSE) +
  labs(title = "Target", x = "x (pixels)", y = "y (pixels)") +
  theme_classic()

p_source + p_target
```

![](lddmm-merfish-visium_files/figure-html/landmark-points-1.png)

[`affine_from_landmarks()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/affine_from_landmarks.md)
finds the `2 x 3` matrix that takes the cells to the image: micrometers
of the cells to pixels of the image. All the cells are moved with it.

``` r

M0 <- affine_from_landmarks(from = cbind(landmarks$cell_x, landmarks$cell_y),
                            to   = cbind(landmarks$image_x, landmarks$image_y))
round(M0, 4)
#>        [,1]    [,2]      [,3]
#> [1,] 0.1913 -0.0031 -336.4392
#> [2,] 0.0090 -0.1658 1805.1879
source_start <- apply_affine(source_cells, M0)

ggplot() +
  annotation_raster(as.raster(he), xmin = 0.5, xmax = dim(he)[1] + 0.5,
                              ymin = dim(he)[2] + 0.5, ymax = 0.5) +
  geom_point(aes(x, y), data = source_start, shape = ".", alpha = 0.6, color = "orange") +
  guides(colour = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1))) +
  scale_y_reverse() +
  coord_fixed(xlim = c(-300, 1620), ylim = c(1920, 510), expand = FALSE) +
  labs(title = "Cells after the initial alignment", x = "x (pixels)", y = "y (pixels)") +
  theme_classic()
```

![](lddmm-merfish-visium_files/figure-html/affine-1.png)

## Preparing the images

The cells become a density image with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md),
with 30 µm pixels and `blur = 1.5` as in the MERFISH vignette.
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
takes arrays with the channels first, then the rows and the columns.
[`aperm()`](https://rdrr.io/r/base/aperm.html) reorders the axes of the
image to that layout.

``` r

src <- rasterize(source_cells$x, source_cells$y, dx = 30, blur = 1.5)

density <- src$M / max(src$M)
I <- array(rep(density, 3), c(dim(density), 3))
I <- aperm(I, c(3, 1, 2))

# (width, height, channels) to (channels, rows, columns)
J <- aperm(imageData(he), c(3, 2, 1))

# channels, rows, columns
dim(I)
#> [1]   3 256 336
dim(J)
#> [1]    3 2000 1838
```

The figure shows the two images side by side, in the pose of the image:
the density image is drawn from the cells after the initial alignment
(with
[`rasterize()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/rasterize.md),
for display only), so that it has the pixels of the image as
coordinates.

``` r

src_vis <- rasterize(source_start$x, source_start$y, dx = 4, blur = 1.5)

src_frame <- expand.grid(y = src_vis$y, x = src_vis$x)
src_frame$value <- as.vector(src_vis$M / max(src_vis$M))

p_source <- ggplot(src_frame, aes(x, y, fill = value)) +
  annotate("rect", xmin = -300, xmax = 1620, ymin = 510, ymax = 1920, fill = "black") +
  geom_raster() +
  scale_fill_gradientn(colours = gray.colors(256, start = 0, end = 1), guide = "none") +
  scale_y_reverse() +
  coord_fixed(xlim = c(-300, 1620), ylim = c(1920, 510), expand = FALSE) +
  labs(title = "Source (after the initial alignment)", x = "x (pixels)", y = "y (pixels)") +
  theme_classic()

p_target <- ggplot() +
  annotation_raster(as.raster(he), xmin = 0.5, xmax = dim(he)[1] + 0.5,
                              ymin = dim(he)[2] + 0.5, ymax = 0.5) +
  scale_y_reverse() +
  coord_fixed(xlim = c(-300, 1620), ylim = c(1920, 510), expand = FALSE) +
  labs(title = "Target", x = "x (pixels)", y = "y (pixels)") +
  theme_classic()

p_source + p_target
```

![](lddmm-merfish-visium_files/figure-html/rasterize-images-1.png)

## LDDMM alignment

We give
[`lddmm()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/lddmm.md)
the initial alignment as its starting affine `A`, and set the number of
iterations and a few more arguments. They are those of the STalign
tutorial for this pair of images, and they are in its units: the source
in micrometers, the target in pixels.

``` r

# the initial alignment as a 3 x 3 matrix on (row, column) = (y, x)
A0 <- rbind(M0[2, c(2, 1, 3)], M0[1, c(2, 1, 3)], c(0, 0, 1))

res <- lddmm(
  xI = list(src$y, src$x), I = I,
  xJ = list(seq_len(dim(J)[2]), seq_len(dim(J)[3])), J = J,
  A = A0,
  niter = 200,
  diffeo_start = 100,
  epL = 5e-11, epT = 5e-4, epV = 50,
  sigmaM = 0.18, sigmaB = 0.18, sigmaA = 0.18,
  num_threads = 2
)
names(res)
#> [1] "A"     "v"     "xv"    "WM"    "WB"    "WA"    "AI"    "fAI"   "Esave"
```

`res$A` maps source coordinates (micrometers) to target coordinates
(pixels) in **(row, column) = (y, x)** order. It started as `A0`, so it
contains the initial alignment.

``` r

round(A0, 3)
#>        [,1]  [,2]     [,3]
#> [1,] -0.166 0.009 1805.188
#> [2,] -0.003 0.191 -336.439
#> [3,]  0.000 0.000    1.000
round(res$A, 3)
#>        [,1]  [,2]     [,3]
#> [1,] -0.189 0.024 1811.076
#> [2,]  0.000 0.194 -316.288
#> [3,]  0.000 0.000    1.000

# largest velocity (µm per unit time)
round(max(sqrt(res$v[, , , 1]^2 + res$v[, , , 2]^2)))
#> [1] 563
```

## Convergence

`Esave` holds the energy of every iteration: the total `E`, the matching
term `EM` and the regularization term `ER`.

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

![](lddmm-merfish-visium_files/figure-html/energy-1.png)

## Transforming cell coordinates

[`transform_points()`](http://bioinformatics.mdc-berlin.de/RSTalign/reference/transform_points.md)
moves the cells themselves. Give it the cells in the pose the source
image had when it was fitted.

``` r

moved_cells <- transform_points(source_cells, res)
head(moved_cells)
#>           x        y
#> 1 -197.2392 1307.050
#> 2 -201.1251 1289.663
#> 3 -204.6570 1292.014
#> 4 -205.8360 1288.800
#> 5 -199.0524 1303.249
#> 6 -201.1366 1297.477
```

The cells are drawn over the image before and after the fit.

``` r

g_list <- list()
data_list <- list(source_start, moved_cells)
title_list <- c("After the initial alignment", "After LDDMM")
for (i in 1:2) {
  g_list[[i]] <- ggplot() +
    annotation_raster(as.raster(he), xmin = 0.5, xmax = dim(he)[1] + 0.5,
                      ymin = dim(he)[2] + 0.5, ymax = 0.5) +
    geom_point(aes(x, y), data = data_list[[i]], shape = ".", alpha = 0.3, color = "orange") +
    guides(colour = guide_legend(override.aes = list(shape = 16, size = 3, alpha = 1))) +
    scale_y_reverse() +
    coord_fixed(xlim = c(-300, 1620), ylim = c(1920, 510), expand = FALSE) +
    labs(title = title_list[i], x = "x (pixels)", y = "y (pixels)") +
    theme_classic()
}
g_list[[1]] + g_list[[2]] + patchwork::plot_layout(guides = "collect")
```

![](lddmm-merfish-visium_files/figure-html/cells-after-1.png)
