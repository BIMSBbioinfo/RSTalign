#' Pick landmarks in a Shiny app to get an initial affine alignment
#'
#' Opens a small Shiny app with the source and the target cells rasterized side by side. Click a
#' recognizable point on the source, then the same point on the target, and repeat. From three
#' pairs on, the app fits the affine map from the source to the target (least squares, see
#' [affine_from_landmarks()]) and shows the source moved by it over the target, so you can see
#' whether it is good enough as a starting point for [lddmm()], which has no affine pre-fit of its
#' own. Add pairs where the overlay is still off. "Done" closes the app and returns the matrix.
#'
#' The images are made with [rasterize()] from the cells you give, with the pixel size and blur
#' set in the app, only for display: the landmarks are in the coordinates of the cells.
#'
#' The app is interactive and needs the 'shiny' package. Close the browser tab, or press
#' "Cancel", to leave without a result (`NULL` is returned).
#'
#' @param source,target The cells of the source and of the target: data frames with columns `x`
#'   and `y` (or matrices with two columns), in the same units.
#' @param dx Pixel size of the displayed images, in the units of the coordinates. The default makes
#'   the largest extent about 250 pixels.
#' @param blur Width of the Gaussian kernel of the images, in pixels (see [rasterize()]).
#' @param ... Passed to [shiny::runApp()], for example `launch.browser = FALSE` or `port = 4321`.
#'
#' @return A `2 x 3` affine matrix `[L | T]` taking the `(x, y)` positions of the source to the
#'   target, `NULL` if you leave without one. Use it with [apply_affine()]. The matrix is also
#'   printed as R code, so that you can paste it into your script and not repeat the clicking.
#' @seealso [affine_from_landmarks()], [apply_affine()], [rasterize()], [lddmm()]
#' @examples
#' if (interactive()) {
#'   dir <- system.file("extdata", package = "RSTalign", mustWork = TRUE)
#'   read_cells <- function(pattern) {
#'     d <- read.csv(list.files(dir, pattern = pattern, full.names = TRUE))
#'     data.frame(x = d$center_x, y = d$center_y)
#'   }
#'   source_cells <- read_cells("S2R3[.]csv[.]gz$")
#'   target_cells <- read_cells("S2R2[.]csv[.]gz$")
#'   M0 <- landmark_affine(source_cells, target_cells)
#'   source_start <- apply_affine(source_cells, M0)
#' }
#' @export
landmark_affine <- function(source, target, dx = NULL, blur = 1.5, ...) {
  if (!requireNamespace("shiny", quietly = TRUE))
    stop("landmark_affine() needs the 'shiny' package: install.packages(\"shiny\")")
  src <- as.data.frame(as_xy_matrix(source, "source"))
  tgt <- as.data.frame(as_xy_matrix(target, "target"))
  if (is.null(dx)) dx <- default_pixel(src, tgt)
  if (!is.numeric(dx) || length(dx) != 1L || !is.finite(dx) || dx <= 0) stop("dx must be a positive number")
  if (!is.numeric(blur) || length(blur) != 1L || !is.finite(blur) || blur <= 0)
    stop("blur must be a positive number")

  app <- shiny::shinyApp(landmark_ui(dx, blur), landmark_server(src, tgt))
  M <- shiny::runApp(app, quiet = TRUE, ...)
  if (is.null(M)) {
    message("No affine matrix: the app was closed without 'Done'.")
  } else {
    message("Affine matrix (x, y) from the landmarks:\n", matrix_code(M))
  }
  M
}

# ---- the app -------------------------------------------------------------------------------------

landmark_ui <- function(dx, blur) {
  shiny::fluidPage(
    shiny::titlePanel("Landmarks for an initial affine alignment"),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        width = 3,
        shiny::tags$ol(
          shiny::tags$li("Click a recognizable point on the source (left)."),
          shiny::tags$li("Click the same point on the target (right)."),
          shiny::tags$li("Repeat. Three pairs or more give the affine map; spread them out."),
          shiny::tags$li("Check the overlay, add pairs where it is off, then press Done.")
        ),
        shiny::numericInput("dx", "Pixel size of the images", dx, min = 0),
        shiny::numericInput("blur", "Blur (pixels)", blur, min = 0, step = 0.5),
        shiny::actionButton("undo", "Undo last"),
        shiny::actionButton("clear", "Clear all"),
        shiny::hr(),
        shiny::actionButton("done", "Done", class = "btn-primary"),
        shiny::actionButton("cancel", "Cancel"),
        shiny::hr(),
        shiny::textOutput("status")
      ),
      shiny::mainPanel(
        width = 9,
        shiny::fluidRow(
          shiny::column(6, shiny::plotOutput("src_plot", click = "src_click", height = 400)),
          shiny::column(6, shiny::plotOutput("tgt_plot", click = "tgt_click", height = 400))
        ),
        shiny::fluidRow(
          shiny::column(6, shiny::plotOutput("overlay", height = 400)),
          shiny::column(6,
            shiny::h4("Affine matrix, as R code"),
            shiny::verbatimTextOutput("code"),
            shiny::h4("Landmarks"),
            shiny::tableOutput("pairs"))
        )
      )
    )
  )
}

# The server function. `finish` is called with the matrix (or NULL) to end the app; it is
# shiny::stopApp, and is a parameter so that the logic can be tested without a browser.
landmark_server <- function(src, tgt, finish = shiny::stopApp) {
  force(finish)
  function(input, output, session) {
    marks <- shiny::reactiveValues(source = empty_xy(), target = empty_xy(), pending = NULL)
    finished <- FALSE

    # ---- images
    pixel_ok <- shiny::reactive({
      shiny::req(is.numeric(input$dx), is.numeric(input$blur))
      shiny::req(input$dx > 0, input$blur > 0)
      TRUE
    })
    img_src <- shiny::reactive({
      pixel_ok()
      rasterize(src$x, src$y, dx = input$dx, blur = input$blur)
    })
    img_tgt <- shiny::reactive({
      pixel_ok()
      rasterize(tgt$x, tgt$y, dx = input$dx, blur = input$blur)
    })

    # ---- landmarks: a click on the source waits for the click on the target that completes the pair
    shiny::observeEvent(input$src_click, {
      marks$pending <- c(input$src_click$x, input$src_click$y)
    })
    shiny::observeEvent(input$tgt_click, {
      if (is.null(marks$pending)) {
        shiny::showNotification("Click a point on the source (left) first.", type = "warning")
        return()
      }
      marks$source <- rbind(marks$source, marks$pending)
      marks$target <- rbind(marks$target, c(input$tgt_click$x, input$tgt_click$y))
      marks$pending <- NULL
    })
    shiny::observeEvent(input$undo, {
      if (!is.null(marks$pending)) {
        marks$pending <- NULL
      } else if (nrow(marks$source)) {
        keep <- seq_len(nrow(marks$source) - 1L)
        marks$source <- marks$source[keep, , drop = FALSE]
        marks$target <- marks$target[keep, , drop = FALSE]
      }
    })
    shiny::observeEvent(input$clear, {
      marks$source <- empty_xy(); marks$target <- empty_xy(); marks$pending <- NULL
    })

    # ---- the fit
    fit <- shiny::reactive({
      if (nrow(marks$source) < 3L) return(NULL)
      tryCatch(affine_from_landmarks(marks$source, marks$target), error = function(e) NULL)
    })
    moved <- shiny::reactive({  # the source moved by the fitted map, rasterized like the others
      M <- fit()
      if (is.null(M)) return(img_src())
      pixel_ok()
      p <- apply_affine(src, M)
      rasterize(p$x, p$y, dx = input$dx, blur = input$blur)
    })
    errors <- shiny::reactive({  # distance of each moved source landmark to its target landmark
      M <- fit()
      if (is.null(M)) return(rep(NA_real_, nrow(marks$source)))
      sqrt(rowSums((apply_affine(marks$source, M) - marks$target)^2))
    })

    # ---- ending
    shiny::observeEvent(input$done, {
      M <- fit()
      if (is.null(M)) {
        shiny::showNotification("Add at least 3 pairs of landmarks, not all on a line, first.",
                                type = "error")
        return()
      }
      finished <<- TRUE
      finish(M)
    })
    shiny::observeEvent(input$cancel, {
      finished <<- TRUE
      finish(NULL)
    })
    session$onSessionEnded(function() if (!finished) finish(NULL))

    # ---- what is shown
    output$status <- shiny::renderText({
      n <- nrow(marks$source)
      if (!is.null(marks$pending)) {
        paste0("Pair ", n + 1L, ": now click the matching point on the target (right).")
      } else {
        msg <- paste0(n, if (n == 1L) " pair." else " pairs.")
        if (n < 3L) {
          paste(msg, "Click a point on the source to add pair", n + 1L, "(3 are needed).")
        } else if (is.null(fit())) {
          paste(msg, "The landmarks lie on a line: add one off it.")
        } else {
          paste0(msg, " RMS landmark error after the fit: ", signif(sqrt(mean(errors()^2)), 3),
                 " (in the units of the coordinates).")
        }
      }
    })
    output$code <- shiny::renderText({
      M <- fit()
      if (is.null(M)) "(needs 3 pairs of landmarks)" else matrix_code(M)
    })
    output$pairs <- shiny::renderTable({
      n <- nrow(marks$source)
      if (!n) return(NULL)
      data.frame(pair = seq_len(n), source_x = marks$source[, 1], source_y = marks$source[, 2],
                 target_x = marks$target[, 1], target_y = marks$target[, 2], error = errors())
    }, digits = 1, na = "")
    output$src_plot <- shiny::renderPlot({
      draw_image(img_src(), "Source: click a landmark")
      draw_marks(marks$source, marks$pending)
    })
    output$tgt_plot <- shiny::renderPlot({
      draw_image(img_tgt(), "Target: click the matching point")
      draw_marks(marks$target)
    })
    output$overlay <- shiny::renderPlot({
      draw_overlay(moved(), img_tgt(), if (is.null(fit())) "Overlay: coordinates as they are (no fit yet)"
                                       else "Overlay: source moved by the fitted map")
    })
  }
}

# ---- helpers -------------------------------------------------------------------------------------

empty_xy <- function() matrix(numeric(), 0L, 2L)

# a pixel size that gives about 250 pixels along the longest extent
default_pixel <- function(src, tgt) {
  ext <- max(diff(range(src$x)), diff(range(src$y)), diff(range(tgt$x)), diff(range(tgt$y)))
  if (!is.finite(ext) || ext <= 0) stop("the cells span no area")
  signif(ext / 250, 2)
}

# the matrix as R code that rebuilds it exactly enough to repeat the alignment
matrix_code <- function(M, name = "M0") {
  rows <- apply(M, 1L, function(r) paste(sprintf("%.10g", r), collapse = ", "))
  paste0(name, " <- rbind(c(", rows[1L], "),\n", strrep(" ", nchar(name) + 10L), "c(", rows[2L], "))")
}

# values of a density image to [0, 1], clipping the brightest 0.5%
scale_image <- function(M) {
  q <- stats::quantile(M, 0.995, names = FALSE)
  if (!is.finite(q) || q <= 0) q <- max(M, 1e-12)
  pmin(M / q, 1)
}

# an empty plot over the extent of the images (y up, equal scales)
image_frame <- function(x, y, main) {
  graphics::plot(NA, xlim = x, ylim = y, asp = 1, xlab = "x", ylab = "y", main = main)
}

# draw a colour matrix (rows = y increasing, columns = x increasing) on the pixel grid of r
draw_colours <- function(r, cols) {
  dx <- r$x[2L] - r$x[1L]; dy <- r$y[2L] - r$y[1L]
  graphics::rasterImage(grDevices::as.raster(cols[nrow(cols):1L, , drop = FALSE]),
                        min(r$x) - dx / 2, min(r$y) - dy / 2, max(r$x) + dx / 2, max(r$y) + dy / 2,
                        interpolate = FALSE)
}

pixel_extent <- function(r) {
  list(x = range(r$x) + c(-1, 1) * (r$x[2L] - r$x[1L]) / 2,
       y = range(r$y) + c(-1, 1) * (r$y[2L] - r$y[1L]) / 2)
}

draw_image <- function(r, main) {
  ext <- pixel_extent(r)
  image_frame(ext$x, ext$y, main)
  pal <- grDevices::colorRampPalette(c("white", "navy"))(64)
  s <- scale_image(r$M[1L, , ])
  draw_colours(r, matrix(pal[1L + round(63 * s)], nrow(s)))
}

# the image `m` (rows = r$y, columns = r$x), looked up at the pixels xs (columns) and ys (rows):
# the nearest pixel, 0 outside the image
lookup_image <- function(m, r, xs, ys) {
  i <- round((ys - r$y[1L]) / (r$y[2L] - r$y[1L])) + 1
  j <- round((xs - r$x[1L]) / (r$x[2L] - r$x[1L])) + 1
  out <- matrix(0, length(ys), length(xs))
  ok_i <- i >= 1 & i <= nrow(m); ok_j <- j >= 1 & j <= ncol(m)
  out[ok_i, ok_j] <- m[i[ok_i], j[ok_j]]
  out
}

# the moved source (magenta) and the target (green) on black, white where they agree. Both are
# looked up on one grid that covers both, so that neither is cut off.
draw_overlay <- function(a, b, main) {
  span_x <- diff(range(a$x, b$x)); span_y <- diff(range(a$y, b$y))
  step <- max(b$x[2L] - b$x[1L], sqrt(span_x * span_y / 4e6))  # at most ~4 million pixels
  r <- list(x = seq(min(a$x, b$x), max(a$x, b$x), by = step),
            y = seq(min(a$y, b$y), max(a$y, b$y), by = step))
  s <- lookup_image(scale_image(a$M[1L, , ]), a, r$x, r$y)
  t <- lookup_image(scale_image(b$M[1L, , ]), b, r$x, r$y)
  ext <- pixel_extent(r)
  image_frame(ext$x, ext$y, main)
  draw_colours(r, matrix(grDevices::rgb(s, t, s), nrow(s)))
}

# landmarks as numbered red crosses; the source point waiting for its partner as an orange ring
draw_marks <- function(pts, pending = NULL) {
  if (nrow(pts)) {
    graphics::points(pts[, 1L], pts[, 2L], pch = 3, col = "red", lwd = 2, cex = 1.6)
    graphics::text(pts[, 1L], pts[, 2L], labels = seq_len(nrow(pts)), pos = 3, col = "red",
                   font = 2, cex = 1.2)
  }
  if (!is.null(pending))
    graphics::points(pending[1L], pending[2L], pch = 1, col = "darkorange", lwd = 3, cex = 2.2)
}
