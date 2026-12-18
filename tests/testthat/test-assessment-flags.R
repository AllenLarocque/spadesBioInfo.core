test_that("assessmentFlag has the schema", {
  f <- assessmentFlag(1L, "depthConfounded", "warn", "m", value = 0.2, threshold = 0.05)
  expect_identical(names(f), c("layer", "check", "stream", "subset", "severity", "value",
                               "threshold", "message"))
  expect_type(f$layer, "integer"); expect_type(f$value, "double")
  expect_true(is.na(f$stream)); expect_true(is.na(f$subset))
  expect_equal(nrow(assessmentFlag(1, "a", c("info", "warn"), "m")), 2L)
  expect_equal(nrow(assessmentFlag(1, "a", "info", character())), 0L)
})
test_that("assessmentFlag validates", {
  expect_error(assessmentFlag(1, "a", "fatal", "m"), "info, warn or refuse")
  expect_error(assessmentFlag(4, "a", "info", "m"))
})
test_that("bindFlags binds, ignores NULL, names missing columns", {
  a <- assessmentFlag(1, "a", "info", "m"); b <- assessmentFlag(2, "b", "warn", c("x", "y"))
  expect_equal(nrow(bindFlags(list(a, NULL), b)), nrow(a) + nrow(b))
  z <- bindFlags()
  expect_equal(nrow(z), 0L); expect_equal(ncol(z), 8L)
  expect_error(bindFlags(data.frame(layer = 1)), "check")
})

test_that("zero-row flag frames are typed; layer 0 errors", {
  z <- assessmentFlag(1, "a", "info", character())
  expect_identical(sapply(z, class), sapply(bindFlags(), class))
  expect_type(z$layer, "integer"); expect_type(z$value, "double"); expect_type(z$stream, "character")
  expect_error(assessmentFlag(0, "a", "info", "m"))
})
