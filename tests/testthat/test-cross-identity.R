# checkRunDesign / runProvenance, with a novel design (id plotId, group regime)

ds <- designSpec("richness", list(whole = ~ x),
                 roles = list(id = "plotId", group = list(column = "regime"), strata = "blk"))

meta <- function(ids, regime = "r1", blk = "b") {
  data.frame(plotId = ids, regime = regime, blk = blk, stringsAsFactors = FALSE)
}
mkRuns <- function(...) {
  ms <- list(...)
  root <- withr::local_tempdir(.local_envir = parent.frame())
  f <- vapply(seq_along(ms), function(i) {
    makeCrossRun(file.path(root, paste0("a", i)), paste0("a", i),
                 list(prepCoreMetadata = list(coreMetadata = ms[[i]])))
  }, character(1))
  stats::setNames(f, paste0("a", seq_along(ms)))
}

test_that("identical design returns shared id/group", {
  runs <- mkRuns(meta(c("a", "b", "c")), meta(c("a", "b", "c")))
  out <- checkRunDesign(runs, ds)
  expect_named(out, c("id", "group"))
  expect_equal(sort(out$id), c("a", "b", "c"))
  expect_equal(out$group, rep("r1", 3))
})

test_that("differing group stops naming 'regime'", {
  runs <- mkRuns(meta(c("a", "b")), meta(c("a", "b"), regime = c("r1", "r2")))
  expect_error(checkRunDesign(runs, ds), "design column 'regime' differs between runs for ids: b")
})

test_that("factor vs character equal values pass", {
  m1 <- meta(c("a", "b"), regime = c("r1", "r2")); m1$regime <- factor(m1$regime, levels = c("r1", "r2"))
  m2 <- meta(c("a", "b"), regime = c("r1", "r2")); m2$regime <- factor(m2$regime, levels = c("r2", "r1"))
  runs <- mkRuns(m1, m2)
  out <- checkRunDesign(runs, ds)
  expect_equal(nrow(out), 2L)
  expect_identical(out$group, c("r1", "r2"))
})

test_that("ids only in one run allowed", {
  runs <- mkRuns(meta(c("a", "b", "c")), meta(c("a", "b")))
  expect_equal(sort(checkRunDesign(runs, ds)$id), c("a", "b"))
})

test_that("provenance counts", {
  runs <- mkRuns(meta(letters[1:4]), meta(letters[1:4]), meta(letters[1:4]))
  info <- lapply(runs, readRunInfo)
  d <- letters[1:4]
  # "x" is in every run's alpha but not in metadata; "d" is missing from a3's alpha
  alpha <- list(a1 = list(all = c("a", "b", "c", "d", "x"), design = d),
                a2 = list(all = c("b", "c", "d", "x"), design = d),
                a3 = list(all = c("a", "b", "c", "x"), design = d))
  p <- runProvenance(runs, info, alpha)
  expect_named(p, c("amplicon", "folder", "run_id", "run_start", "run_end", "git_commit",
                    "core_version", "viz_version", "n_samples", "n_not_in_metadata", "n_shared"))
  expect_equal(p$n_samples, c(5L, 4L, 4L))
  expect_equal(p$n_not_in_metadata, c(1L, 1L, 1L))
  expect_equal(p$n_shared, c(2L, 2L, 2L))  # b, c only; x excluded, a and d not in every run
  expect_equal(p$amplicon, c("a1", "a2", "a3"))
})

test_that("duplicate ids within a run stop", {
  runs <- mkRuns(meta(c("a", "b")), meta(c("a", "b", "b")))
  expect_error(checkRunDesign(runs, ds), "duplicate ids in .*a2: b")
})

test_that("missing alpha in one run gives NA n_shared", {
  runs <- mkRuns(meta(letters[1:4]), meta(letters[1:4]))
  info <- lapply(runs, readRunInfo)
  alpha <- list(a1 = list(all = letters[1:3], design = letters[1:4]), a2 = NULL)
  p <- runProvenance(runs, info, alpha)
  expect_true(all(is.na(p$n_shared)))
  expect_equal(p$n_samples, c(3L, NA_integer_))
})

test_that("a run without coreMetadata.rds stops naming the folder", {
  runs <- mkRuns(meta(c("a", "b")), meta(c("a", "b")))
  unlink(file.path(runs[["a2"]], "prepCoreMetadata", "tables", "coreMetadata.rds"))
  expect_error(checkRunDesign(runs, ds), "no coreMetadata.rds in .*a2")
})
