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

test_that("a subset with too few reads in a stream is skipped with a message; other errors stop", {
  samples <- paste0("s", 1:4)
  # t1-t3 everywhere; "rare" only in s1; "shallow" only in s5, which is below the depth
  m <- rbind(t1 = c(30, 40, 50, 60, 5), t2 = c(50, 40, 30, 20, 0), t3 = c(20, 20, 20, 20, 0),
             rare = c(40, 0, 0, 0, 0), shallow = c(0, 0, 0, 0, 5))
  colnames(m) <- paste0("s", 1:5)
  tax <- matrix("x", 5, 1, dimnames = list(rownames(m), "Genus"))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(m, taxa_are_rows = TRUE), phyloseq::tax_table(tax))
  by <- function(method) sapply(c("whole", "rare", "shallow"), function(s)
    newStream(paste0(method, "@base"), method, samples, depth = 80, reps = 3L, seed = 1L,
              taxa = if (s != "whole") s), simplify = FALSE)
  repeated <- by("repeatedRarefaction"); single <- by("singleRarefaction")
  streams <- list("repeatedRarefaction@base" = repeated, "singleRarefaction@base" = single)

  expect_error(streamTable(single$shallow, ps), "none of the subset's taxa")
  expect_error(streamDistance(repeated$rare, ps, "bray"), "fewer than 2")

  size <- function(stream, nm)
    list(tables = list(res = data.frame(n = attr(streamDistance(stream, ps, "bray")$mean, "Size"))))
  msgs <- testthat::capture_messages(out <- mapStreams(streams, names(streams), "all", size))
  expect_length(grep("^Subset '(rare|shallow)' skipped: ", msgs), 4L)
  expect_identical(out$tables$res, data.frame(stream = names(streams), subset = "whole", n = 4L))
  expect_identical(out$skipped, data.frame(stream = rep(names(streams), each = 2L),
                                           subset = rep(c("rare", "shallow"), 2L)))
  # also when the table is built inside another call
  inside <- function(stream, nm) list(tables = list(n = data.frame(n = nrow(phyloseq::otu_table(streamTable(stream, ps))))))
  expect_message(out <- mapStreams(streams[2], names(streams)[2], "all", inside), "'shallow' skipped")
  expect_identical(out$skipped$subset, "shallow")
  expect_error(mapStreams(streams, names(streams), "all", function(stream, nm) stop("a real problem")),
               "a real problem")
})
