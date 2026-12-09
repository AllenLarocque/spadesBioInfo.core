# writeRunInfo / readRunInfo / checkRunFinished

mkRun <- function(amplicon = "ampA", stage = "full", dropCol = NULL, paramsAfterEnd = FALSE, paramsOffset = NULL) {
  d <- withr::local_tempdir(.local_envir = parent.frame())
  t0 <- as.POSIXct("2026-01-01 10:00:00", tz = "UTC")
  tEnd <- t0 + 7200
  writeRunInfo(d, "runInfo.csv", "r1", t0, tEnd, amplicon, stage, c("modA", "modB"))
  pf <- file.path(d, "parameters.csv")
  writeLines("module,param", pf)
  Sys.setFileTime(pf, if (!is.null(paramsOffset)) tEnd + paramsOffset
                      else if (paramsAfterEnd) tEnd + 3600 else t0 + 3600)
  if (!is.null(dropCol)) {
    x <- utils::read.csv(file.path(d, "runInfo.csv"), colClasses = "character")
    x[[dropCol]] <- NULL
    utils::write.csv(x, file.path(d, "runInfo.csv"), row.names = FALSE)
  }
  d
}

test_that("round-trips all nine columns", {
  d <- mkRun()
  x <- readRunInfo(d)
  expect_named(x, c("run_id", "run_start", "run_end", "amplicon", "stage", "git_commit",
                    "core_version", "viz_version", "modules"))
  expect_equal(x$run_id, "r1")
  expect_equal(x$run_start, as.POSIXct("2026-01-01 10:00:00", tz = "UTC"))
  expect_equal(x$run_end, as.POSIXct("2026-01-01 12:00:00", tz = "UTC"))
  expect_equal(x$modules[[1]], c("modA", "modB"))
  expect_equal(x$stage, "full")
  ver <- function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  expect_equal(x$core_version, ver("spadesBioInfo.core"))
  expect_equal(x$viz_version, ver("spadesBioInfo.viz"))
})

test_that("git failure gives NA", {
  d <- withr::local_tempdir()
  t0 <- Sys.time()
  testthat::local_mocked_bindings(
    system2 = function(...) structure("fatal: not a git repository", status = 128L),
    .package = "base")
  writeRunInfo(d, "runInfo.csv", "r1", t0, t0, "ampA", "full", "m")
  expect_true(is.na(readRunInfo(d)$git_commit))
})

test_that("accepts a finished run", {
  expect_true(checkRunFinished(mkRun(), "ampA"))
})

test_that("refuses a folder whose later run crashed", {
  expect_error(checkRunFinished(mkRun(paramsAfterEnd = TRUE), "ampA"), "newer than run_end")
})

test_that("one second of tolerance on parameters.csv, not more", {
  expect_true(checkRunFinished(mkRun(paramsOffset = 1), "ampA"))
  expect_error(checkRunFinished(mkRun(paramsOffset = 3), "ampA"), "newer than run_end")
})

test_that("refuses missing file, mismatch, wrong stage, missing column", {
  empty <- withr::local_tempdir()
  expect_error(checkRunFinished(empty, "ampA"), "no runInfo.csv in")
  expect_error(checkRunFinished(mkRun(), "ampB"), "expected 'ampB'")
  expect_error(checkRunFinished(mkRun(stage = "functional"), "ampA"), "not 'full'")
  expect_error(checkRunFinished(mkRun(dropCol = "git_commit"), "ampA"), "lacks column\\(s\\) git_commit")
})

test_that("refuses a missing parameters.csv", {
  d <- mkRun()
  unlink(file.path(d, "parameters.csv"))
  expect_error(checkRunFinished(d, "ampA"), "no parameters.csv")
})

test_that("an unparsable or time-less runInfo.csv is unreadable, not missing", {
  d <- mkRun()
  writeLines(character(), file.path(d, "runInfo.csv"))
  expect_error(readRunInfo(d), "runInfo.csv in .* is unreadable")
  expect_error(checkRunFinished(d, "ampA"), "is unreadable")
  d2 <- mkRun(dropCol = "run_start")
  expect_error(readRunInfo(d2), "is unreadable: no run_start column")
  d3 <- mkRun()
  x <- utils::read.csv(file.path(d3, "runInfo.csv"), colClasses = "character")
  x$run_start <- "garbage"
  utils::write.csv(x, file.path(d3, "runInfo.csv"), row.names = FALSE)
  expect_error(checkRunFinished(d3, "ampA"), "run_start is missing or invalid")
})
