skip_if_not_installed("shiny")

# a source cloud, and a target that is the same cells moved by a known affine map
set.seed(10)
src <- data.frame(x = c(rnorm(600, 300, 120), runif(200, 0, 700)),
                  y = c(rnorm(600, 200, 70), runif(200, 0, 400)))
M_true <- rbind(c(0.85, -0.35, 80), c(0.35, 0.85, -60))
tgt <- apply_affine(src, M_true)
landmarks <- cbind(x = c(100, 500, 300, 250, 400), y = c(100, 120, 330, 200, 60))  # in the source
landmarks_target <- apply_affine(landmarks, M_true)

# a server that records how the app ends
new_server <- function() {
  ended <- new.env()
  ended$called <- FALSE
  finish <- function(value) { ended$called <- TRUE; ended$value <- value }
  list(server = landmark_server(src, tgt, finish = finish), ended = ended)
}
click_pair <- function(session, k) {
  session$setInputs(src_click = list(x = landmarks[k, 1], y = landmarks[k, 2]))
  session$setInputs(tgt_click = list(x = landmarks_target[k, 1], y = landmarks_target[k, 2]))
}

test_that("a click on the source waits for its partner on the target", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    session$setInputs(src_click = list(x = 100, y = 100))
    expect_equal(marks$pending, c(100, 100))
    expect_equal(nrow(marks$source), 0)
    session$setInputs(tgt_click = list(x = 150, y = 160))
    expect_null(marks$pending)
    expect_equal(marks$source, rbind(c(100, 100)))
    expect_equal(marks$target, rbind(c(150, 160)))
    session$setInputs(src_click = list(x = 5, y = 5))                    # a new source click replaces
    session$setInputs(src_click = list(x = 6, y = 7))                    # one that is still waiting
    expect_equal(marks$pending, c(6, 7))
  })
})

test_that("a click on the target without a source point adds nothing", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    session$setInputs(tgt_click = list(x = 150, y = 160))
    expect_equal(nrow(marks$target), 0)
  })
})

test_that("three pairs give the affine map, and more pairs keep it", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    click_pair(session, 1); click_pair(session, 2)
    expect_null(fit())                       # two pairs are not enough
    click_pair(session, 3)
    expect_equal(fit(), M_true)
    click_pair(session, 4); click_pair(session, 5)
    expect_equal(nrow(marks$source), 5)
    expect_equal(fit(), M_true)
    expect_true(all(errors() < 1e-8))
    # the moved source lies on the target
    expect_gt(cor(as.vector(moved()$M), as.vector(img_tgt()$M)), 0.999)
  })
})

test_that("undo and clear remove landmarks", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    click_pair(session, 1); click_pair(session, 2)
    session$setInputs(src_click = list(x = 1, y = 1))  # a pending point
    session$setInputs(undo = 1)                         # first undo drops the pending point
    expect_null(marks$pending)
    expect_equal(nrow(marks$source), 2)
    session$setInputs(undo = 2)                         # then the last pair
    expect_equal(nrow(marks$source), 1)
    expect_equal(nrow(marks$target), 1)
    click_pair(session, 3)
    session$setInputs(clear = 1)
    expect_equal(nrow(marks$source), 0)
    expect_equal(nrow(marks$target), 0)
    expect_null(marks$pending)
  })
})

test_that("landmarks on a line give no fit", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    for (k in 1:4) {
      session$setInputs(src_click = list(x = 50 * k, y = 100))
      session$setInputs(tgt_click = list(x = 60 * k, y = 90))
    }
    expect_null(fit())
    expect_match(output$status, "line")
  })
})

test_that("Done returns the matrix, only once there is one; Cancel returns NULL", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    click_pair(session, 1); click_pair(session, 2)
    session$setInputs(done = 1)
    expect_false(s$ended$called)             # two pairs: no result yet
    click_pair(session, 3)
    session$setInputs(done = 2)
    expect_true(s$ended$called)
    expect_equal(s$ended$value, M_true)
  })
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    click_pair(session, 1)
    session$setInputs(cancel = 1)
    expect_true(s$ended$called)
    expect_null(s$ended$value)
  })
})

test_that("the texts and the three plots are produced", {
  s <- new_server()
  shiny::testServer(s$server, {
    session$setInputs(dx = 20, blur = 1.5)
    expect_match(output$status, "0 pairs")
    expect_match(output$code, "needs 3 pairs")
    for (k in 1:3) click_pair(session, k)
    expect_match(output$status, "3 pairs.*RMS landmark error")
    expect_match(output$code, "^M0 <- rbind\\(c\\(")
    expect_match(output$pairs, "source_x")      # the table of landmarks
    for (plot in c("src_plot", "tgt_plot", "overlay")) {
      img <- output[[plot]]
      expect_match(img$src, "^data:image/png;base64,", info = plot)
    }
  })
})

test_that("the code printed for the matrix rebuilds it", {
  M <- rbind(c(0.123456789012, -1.5e-3, 1234.5678901234), c(2, 3e5, -7))
  M0 <- eval(parse(text = matrix_code(M)))
  expect_equal(M0, M, tolerance = 1e-9)
})

test_that("the default pixel size gives about 250 pixels", {
  expect_equal(default_pixel(src, tgt), signif(max(diff(range(src$x)), diff(range(src$y)),
                                                   diff(range(tgt$x)), diff(range(tgt$y))) / 250, 2))
  expect_error(default_pixel(data.frame(x = 1, y = 1), data.frame(x = 1, y = 1)), "no area")
})

test_that("landmark_affine checks its arguments before opening anything", {
  expect_error(landmark_affine(src, tgt, dx = -1), "dx")
  expect_error(landmark_affine(src, tgt, blur = 0), "blur")
  expect_error(landmark_affine(src[, "x", drop = FALSE], tgt), "x and y|two numeric")
})
