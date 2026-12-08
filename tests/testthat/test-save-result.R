.pngDim <- function(f) {
  b <- readBin(f, "raw", 24)
  c(width = readBin(b[17:20], "integer", size = 4, endian = "big"),
    height = readBin(b[21:24], "integer", size = 4, endian = "big"))
}

test_that("saveResult writes tables, models, and plots in the standard layout", {
  dir <- withr::local_tempdir()
  tbl <- data.frame(a = 1:2, b = c("x", "y"))
  gg  <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
         ggplot2::geom_point()

  base <- saveResult(dir, "myMod",
                     tables = list(coefficients = tbl),
                     models = list(m1 = lm(y ~ x, data.frame(x = 1:3, y = 1:3))),
                     plots  = list(m1__check = gg))

  expect_equal(base, file.path(dir, "myMod"))
  expect_true(file.exists(file.path(base, "tables", "coefficients.csv")))
  expect_true(file.exists(file.path(base, "tables", "coefficients.rds")))
  expect_true(file.exists(file.path(base, "models", "m1.rds")))
  expect_true(file.exists(file.path(base, "plots",  "m1__check.rds")))
  expect_true(file.exists(file.path(base, "plots",  "m1__check.png")))
  expect_equal(readRDS(file.path(base, "tables", "coefficients.rds")), tbl)
})

test_that("saveResult skips NULL plots without error", {
  dir <- withr::local_tempdir()
  base <- saveResult(dir, "myMod", plots = list(none = NULL))
  expect_false(file.exists(file.path(base, "plots", "none.rds")))
})

test_that("saveResult warns, naming the file, when a plot cannot be drawn", {
  dir <- withr::local_tempdir()
  bad <- ggplot2::ggplot(data.frame(x = 1:3), ggplot2::aes(x, noSuchColumn)) +
         ggplot2::geom_point()
  expect_warning(base <- saveResult(dir, "myMod", plots = list(broken = bad)), "broken\\.png")
  expect_true(file.exists(file.path(base, "plots", "broken.rds")))
})

test_that("saveResult honours a plot's saveSize attribute", {
  dir <- withr::local_tempdir()
  gg <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
        ggplot2::geom_point()
  attr(gg, "saveSize") <- c(4, 6)
  base <- saveResult(dir, "myMod", plots = list(sized = gg))
  expect_equal(unname(.pngDim(file.path(base, "plots", "sized.png"))), c(400, 600))
})

test_that("saveResult keeps 8 x 8 when there is no saveSize", {
  dir <- withr::local_tempdir()
  gg <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
        ggplot2::geom_point()
  base <- saveResult(dir, "myMod", plots = list(plain = gg))
  expect_equal(unname(.pngDim(file.path(base, "plots", "plain.png"))), c(800, 800))
})

test_that("saveResult warns and falls back to 8 x 8 on an invalid saveSize", {
  dir <- withr::local_tempdir()
  gg <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
        ggplot2::geom_point()
  attr(gg, "saveSize") <- c(4, -1)
  expect_warning(base <- saveResult(dir, "myMod", plots = list(bad = gg)),
                 "ignoring invalid saveSize for bad")
  expect_equal(unname(.pngDim(file.path(base, "plots", "bad.png"))), c(800, 800))
})
