# crossSource / readRunTables / emptyCoverage

df1 <- data.frame(id = c("a", "b"), v = c(1, 2))
src <- list(alpha = crossSource("modA", "tabA", keys = "id", values = "v"))
mk <- function(amp, tables, ...) makeCrossRun(file.path(withr::local_tempdir(.local_envir = parent.frame()), amp), amp, tables, ...)
read1 <- function(folders, sources = src) {
  amps <- names(folders)
  info <- stats::setNames(lapply(folders, readRunInfo), amps)
  readRunTables(folders, sources, "fam", info)
}
cov1 <- function(res, amp = 1) res$coverage[amp, ]

test_that("present rows stacked with amplicon", {
  f <- c(x = mk("x", list(modA = list(tabA = df1))), y = mk("y", list(modA = list(tabA = df1))))
  res <- read1(f)
  expect_named(res$rows, "alpha")
  expect_equal(names(res$rows$alpha)[1], "amplicon")
  expect_equal(res$rows$alpha$amplicon, c("x", "x", "y", "y"))
  expect_true(all(res$coverage$status == "present"))
  expect_named(res$coverage, c("family", "amplicon", "module", "table", "status", "detail"))
})

test_that("absent", {
  f <- c(x = mk("x", list(modA = list(other = df1))))
  expect_equal(cov1(read1(f))$status, "absent")
})

test_that("module missing from runInfo is stale", {
  f <- c(x = mk("x", list(modA = list(tabA = df1)), modules = "modZ"))
  res <- read1(f)
  expect_equal(cov1(res)$status, "stale")
  expect_null(res$rows$alpha)
})

test_that("file older than run_start is stale", {
  f <- c(x = mk("x", list(modA = list(tabA = df1))))
  Sys.setFileTime(file.path(f, "modA", "tables", "tabA.rds"), Sys.time() - 86400)
  expect_equal(cov1(read1(f))$status, "stale")
})

test_that("corrupt rds is unreadable", {
  f <- c(x = mk("x", list(modA = list(tabA = df1))))
  p <- file.path(f, "modA", "tables", "tabA.rds")
  writeLines("not an rds", p); Sys.setFileTime(p, Sys.time() - 60)
  r <- cov1(read1(f))
  expect_equal(r$status, "unreadable")
  expect_false(is.na(r$detail))
})

test_that("a non-data.frame rds is unreadable with a reason", {
  f <- c(x = mk("x", list(modA = list(tabA = 1:3))))
  r <- cov1(read1(f))
  expect_equal(r$status, "unreadable")
  expect_equal(r$detail, "not a data.frame")
})

test_that("extra columns are dropped, so differing extras still stack", {
  f <- c(x = mk("x", list(modA = list(tabA = data.frame(id = "a", v = 1, e1 = "p", amplicon = "zzz")))),
         y = mk("y", list(modA = list(tabA = data.frame(id = "b", v = 2, e2 = 5)))))
  res <- read1(f)
  expect_true(all(res$coverage$status == "present"))
  expect_equal(names(res$rows$alpha), c("amplicon", "stream", "id", "v"))
  expect_equal(res$rows$alpha$amplicon, c("x", "y"))
})

test_that("missing value column is schema_mismatch", {
  f <- c(x = mk("x", list(modA = list(tabA = data.frame(id = "a", w = 1)))))
  r <- cov1(read1(f))
  expect_equal(r$status, "schema_mismatch")
  expect_equal(r$detail, "missing column(s): v")
})

test_that("duplicate keys are schema_mismatch; unique = FALSE keeps them", {
  dup <- data.frame(id = c("k7", "k7"), v = 1:2)
  f <- c(x = mk("x", list(modA = list(tabA = dup))))
  r <- cov1(read1(f))
  expect_equal(r$status, "schema_mismatch")
  expect_equal(r$detail, "duplicate key: k7")
  src2 <- list(alpha = crossSource("modA", "tabA", "id", "v", unique = FALSE))
  res <- read1(f, src2)
  expect_equal(cov1(res)$status, "present")
  expect_equal(nrow(res$rows$alpha), 2L)
})

test_that("one coverage row per amplicon x source", {
  two <- c(src, list(beta = crossSource("modA", "tabB", "id", "v")))
  f <- c(x = mk("x", list(modA = list(tabA = df1))), y = mk("y", list(modA = list(tabA = df1))))
  res <- read1(f, two)
  expect_equal(nrow(res$coverage), 4L)
  expect_equal(sort(res$coverage$status), c("absent", "absent", "present", "present"))
})

test_that("emptyCoverage has the columns and no rows", {
  e <- emptyCoverage()
  expect_equal(nrow(e), 0L)
  expect_named(e, c("family", "amplicon", "module", "table", "status", "detail"))
})

test_that("extra columns named by a function survive readRunTables", {
  tab <- data.frame(sampleId = c("a", "b"), subset = "whole", Shannon = c(1, 2), Chao1 = c(3, 4), junk = 1)
  f <- c(x = mk("x", list(modA = list(tabA = tab))))
  s <- list(alpha = crossSource("modA", "tabA", keys = c("sampleId", "subset"), values = character(0),
                                extra = function(n) intersect(alphaMetricColumns(), n)))
  res <- read1(f, s)
  expect_setequal(names(res$rows$alpha), c("amplicon", "stream", "sampleId", "subset", "Shannon", "Chao1"))
})
