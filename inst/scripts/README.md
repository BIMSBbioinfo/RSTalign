## Verification (RSTalign)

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