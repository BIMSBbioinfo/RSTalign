# Generates the two toy point clouds shipped in data/ (pc_source.rda, pc_target.rda).
# Run from the package root:  source("data-raw/make_data.R")
#
# Both clouds are INDEPENDENT random draws of the same asymmetric "tissue section" (so they are
# different cells, like two adjacent sections). The target is then moved by a known deformation:
# an affine part (rotation, isotropic scaling, translation) followed by a smooth nonlinear warp.
# Coordinates are in micrometers.

set.seed(2026)

# ---- one tissue section: an ellipse body, a lobe, two dense clusters and a hole ------------------
runif_ellipse <- function(n, cx, cy, a, b) {
  r <- sqrt(runif(n)); th <- runif(n, 0, 2 * pi)
  cbind(x = cx + a * r * cos(th), y = cy + b * r * sin(th))
}

sample_section <- function() {
  body <- runif_ellipse(6000, 0, 0, 2400, 1500)
  lobe <- runif_ellipse(1500, 1700, -1300, 700, 700)
  cl1 <- cbind(x = rnorm(1200, -900, 300), y = rnorm(1200, 300, 300))
  cl2 <- cbind(x = rnorm(700, 800, 200), y = rnorm(700, 500, 200))
  pts <- rbind(body, lobe, cl1, cl2)
  # a hole (think of a ventricle) breaks the symmetry, so the pose is unambiguous
  pts <- pts[(pts[, "x"] + 300)^2 + (pts[, "y"] + 600)^2 > 350^2, ]
  # sparse background debris
  rbind(pts, cbind(x = runif(100, -3000, 3000), y = runif(100, -2500, 2500)))
}

# ---- the known deformation: source -> target ----------------------------------------------------
truth <- list(angle = 15 * pi / 180, scale = 1.05, shift = c(x = 500, y = -300))

deform <- function(p) {
  R <- truth$scale * matrix(c(cos(truth$angle), sin(truth$angle),
                              -sin(truth$angle), cos(truth$angle)), 2)  # acts on (x, y)
  q <- t(R %*% t(p)) + rep(truth$shift, each = nrow(p))
  # smooth nonlinear warp, up to ~200 um
  cbind(x = q[, 1] + 200 * sin(2 * pi * q[, 2] / 4500 + 0.5),
        y = q[, 2] + 150 * sin(2 * pi * q[, 1] / 5500))
}

pc_source <- sample_section()
pc_target <- deform(sample_section())

pc_source <- data.frame(x = round(pc_source[, "x"], 1), y = round(pc_source[, "y"], 1))
pc_target <- data.frame(x = round(pc_target[, "x"], 1), y = round(pc_target[, "y"], 1))

dir.create("data", showWarnings = FALSE)
save(pc_source, file = "data/pc_source.rda", compress = "xz", version = 3)
save(pc_target, file = "data/pc_target.rda", compress = "xz", version = 3)
