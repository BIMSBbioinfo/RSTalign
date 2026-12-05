# Builds tests/testthat/fixtures/rasterize-reference.rds: the output of the Python package's
# rasterize (the reference) on a few small point clouds.
# Run from the package root:  source("inst/scripts/make_rasterize_reference.R")
# Needs python3 with numpy and jsonlite; STALIGN_RASTER can point at STalign/_raster.py.

raster_py <- Sys.getenv("STALIGN_RASTER", file.path("..", "STalign", "STalign", "_raster.py"))
stopifnot(file.exists(raster_py))
tmp <- tempfile("rasterize-ref"); dir.create(tmp)
status <- system2("python3", c(shQuote("inst/scripts/make_rasterize_reference.py"), shQuote(raster_py), shQuote(tmp)))
stopifnot(status == 0)

read_bin <- function(file) {
  n <- file.size(file) / 8
  con <- file(file, "rb"); on.exit(close(con))
  readBin(con, "double", n, size = 8, endian = "little")
}

manifest <- jsonlite::fromJSON(file.path(tmp, "manifest.json"), simplifyVector = FALSE)
ref <- lapply(manifest, function(cs) {
  bin <- function(key) read_bin(file.path(tmp, paste0(cs$name, ".", key, ".bin")))
  shape <- unlist(cs$shape)  # (channels, rows, columns)
  list(name = cs$name,
       args = lapply(cs$args, function(v) if (length(v) > 1L) unlist(v) else v),
       x = bin("x"), y = bin("y"), g = if (cs$has_g) bin("g") else 1,
       # raw bytes are C-order (channels, rows, columns); R wants the same array, column-major
       out = list(x = bin("gridx"), y = bin("gridy"),
                  M = aperm(array(bin("M"), dim = rev(shape)))))
})
names(ref) <- vapply(ref, `[[`, "", "name")

dir.create("tests/testthat/fixtures", showWarnings = FALSE)
saveRDS(ref, "tests/testthat/fixtures/rasterize-reference.rds", compress = "xz")
