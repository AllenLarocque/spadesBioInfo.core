# mapStreams(): a per-subset analysis over several streams.

msStreams <- function(labels = c("raw", "relative"), subsets = c("whole", "guildA")) {
  leaf <- function(l, s) newStream(l, l, c("s1", "s2"), taxa = if (s == "whole") NULL else "t1")
  sapply(labels, function(l) sapply(subsets, function(s) leaf(l, s), simplify = FALSE),
         simplify = FALSE)
}

test_that("tables lead with stream then subset; artifacts and plots are named by both", {
  fn <- function(stream, nm) list(
    tables = list(res = data.frame(x = 1:2, method = stream$method)),
    artifacts = list(model = paste(stream$label, nm)), plots = list(p = nm))
  out <- mapStreams(msStreams(), c("raw", "relative"), "all", fn)
  expect_named(out, c("tables", "artifacts", "plots", "skipped"))
  expect_named(out$tables$res, c("stream", "subset", "x", "method"))
  expect_identical(out$tables$res$stream, rep(c("raw", "relative"), each = 4L))
  expect_identical(out$tables$res$subset, rep(rep(c("whole", "guildA"), each = 2L), 2L))
  # the leaf handed to fn is the one of that stream
  expect_identical(out$tables$res$method, out$tables$res$stream)
  expect_identical(rownames(out$tables$res), as.character(1:8))
  expect_identical(names(out$artifacts), c("raw__whole__model", "raw__guildA__model",
                                           "relative__whole__model", "relative__guildA__model"))
  expect_identical(out$artifacts$relative__guildA__model, "relative guildA")
  expect_identical(names(out$plots), c("raw__whole__p", "raw__guildA__p",
                                       "relative__whole__p", "relative__guildA__p"))
  expect_identical(out$skipped, data.frame(stream = character(0), subset = character(0)))
})

test_that("labels and subsets are selected in the order asked for", {
  fn <- function(stream, nm) list(tables = list(res = data.frame(x = 1)))
  out <- mapStreams(msStreams(), "relative", c("guildA", "whole"), fn)
  expect_identical(out$tables$res$stream, c("relative", "relative"))
  expect_identical(out$tables$res$subset, c("guildA", "whole"))
})

test_that("a NULL result is skipped, recorded by stream and subset", {
  fn <- function(stream, nm)
    if (stream$label == "relative" && nm == "guildA") NULL else
      list(tables = list(res = data.frame(x = 1)))
  out <- mapStreams(msStreams(), c("raw", "relative"), "all", fn)
  expect_identical(out$skipped, data.frame(stream = "relative", subset = "guildA"))
  expect_equal(nrow(out$tables$res), 3L)
})

test_that("a table given by one stream only, and a 0-row table, are kept", {
  fn <- function(stream, nm) list(tables = c(
    list(empty = data.frame(x = integer(0))),
    if (stream$label == "raw") list(only = data.frame(y = 1))))
  out <- mapStreams(msStreams(), c("raw", "relative"), "all", fn)
  expect_identical(unique(out$tables$only$stream), "raw")
  expect_named(out$tables$empty, c("stream", "subset", "x"))
  expect_equal(nrow(out$tables$empty), 0L)
})

test_that("an unknown, repeated or empty label, or an unknown subset, stops before any work", {
  ran <- 0L
  fn <- function(stream, nm) { ran <<- ran + 1L; list(tables = list()) }
  expect_error(mapStreams(msStreams(), c("raw", "clr"), "all", fn), "stream.*clr.*raw, relative")
  expect_error(mapStreams(msStreams(), c("raw", "raw"), "all", fn), "stream.*more than once: raw")
  expect_error(mapStreams(msStreams(), NULL, "all", fn), "no stream")
  expect_error(mapStreams(msStreams(), "raw", "guildB", fn), "guildB")
  expect_identical(ran, 0L)
})

test_that("a table that already has a stream column stops", {
  fn <- function(stream, nm) list(tables = list(res = data.frame(stream = "x")))
  expect_error(mapStreams(msStreams(), "raw", "whole", fn), "'res' already has")
})
