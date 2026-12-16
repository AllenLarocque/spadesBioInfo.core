# 6 samples x 30 taxa; s06 is shallow (40 reads) and is in no rarefaction stream at 50.
distPs <- function(tree = FALSE, rare = NULL) {
  withr::with_seed(11, {
    m <- matrix(stats::rpois(180, 12) * stats::rbinom(180, 1, 0.6), nrow = 30,
                dimnames = list(sprintf("t%02d", 1:30), sprintf("s%02d", 1:6)))
    m[, 6] <- c(rep(2L, 20), rep(0L, 10))
    if (!is.null(rare)) {          # the last two taxa: 4 reads in `rare`, plenty elsewhere
      m[29:30, ] <- 40L
      m[29:30, rare] <- 2L
    }
    tr <- ape::rtree(30, tip.label = sample(rownames(m)))
  })
  g <- data.frame(g = rep(c("a", "b"), 3), row.names = colnames(m))
  args <- list(phyloseq::otu_table(m, taxa_are_rows = TRUE), phyloseq::sample_data(g))
  do.call(phyloseq::phyloseq, c(args, if (tree) list(tr)))
}
samples <- sprintf("s%02d", 1:5)
rep8 <- function(label = "repeatedRarefaction@base", samples. = samples, depth = 50, reps = 8L,
                 seed = 1L, taxa = NULL)
  newStream(label, "repeatedRarefaction", samples., depth = depth, reps = reps, seed = seed, taxa = taxa)
mat <- function(d) as.matrix(d)
perDraw <- function(s, ps, metric, reps = 8)
  lapply(seq_len(reps), function(i) mat(computeDissimilarity(streamDraw(s, ps, i), metric)))
meanOf <- function(d) Reduce(`+`, d) / length(d)
rmsOf <- function(d) sqrt(meanOf(lapply(d, `^`, 2)))
quiet <- function(expr) suppressMessages(expr)

test_that("a draw is reproducible, at the depth, in the stream's order, and leaves the RNG alone", {
  ps <- distPs(); s <- rep8(samples. = rev(samples))
  set.seed(5); before <- .Random.seed
  d <- streamDraw(s, ps, 3)
  expect_identical(.Random.seed, before)
  expect_identical(d, streamDraw(s, ps, 3))
  expect_true(all(phyloseq::sample_sums(d) == 50))
  expect_identical(phyloseq::sample_names(d), rev(samples))
  expect_false(identical(phyloseq::otu_table(d), phyloseq::otu_table(streamDraw(s, ps, 4))))
})

test_that("a draw does not depend on the caller's kind of random numbers (workers use L'Ecuyer)", {
  ps <- distPs(); want <- streamDraw(rep8(), ps, 3)
  old <- RNGkind("L'Ecuyer-CMRG"); withr::defer(do.call(RNGkind, as.list(old)))
  expect_identical(streamDraw(rep8(), ps, 3), want)
  expect_identical(RNGkind()[1], "L'Ecuyer-CMRG")
})

test_that("a subset is cut after drawing the whole community", {
  ps <- distPs(); keep <- c("t09", "t02", "t05")
  whole <- as(phyloseq::otu_table(streamDraw(rep8(), ps, 2)), "matrix")
  sub <- as(phyloseq::otu_table(streamDraw(rep8(taxa = keep), ps, 2)), "matrix")
  expect_identical(sub, whole[sort(keep), ])
})

test_that("draws are unchanged by the table's orientation and by counts stored as doubles", {
  ps <- distPs(); psT <- phyloseq::t(ps)
  expect_identical(t(as(phyloseq::otu_table(streamDraw(rep8(), psT, 2)), "matrix")),
                   as(phyloseq::otu_table(streamDraw(rep8(), ps, 2)), "matrix"))
  dbl <- ps; phyloseq::otu_table(dbl)[] <- as(phyloseq::otu_table(ps), "matrix") * 1.0
  expect_identical(streamDistance(rep8(), dbl, "bray"), streamDistance(rep8(), ps, "bray"))
})

test_that("streamDraw stops for another method, a shallow sample and fractional counts", {
  ps <- distPs()
  expect_error(streamDraw(newStream("relative", "relative", samples), ps, 1), "relative.*no draws")
  expect_error(streamDraw(rep8(samples. = c(samples, "s06")), ps, 1), "repeatedRarefaction@base.*s06")
  rel <- phyloseq::transform_sample_counts(ps, function(x) x * 1.5)
  expect_error(streamDraw(rep8(), rel, 1), "repeatedRarefaction@base.*whole")
})

test_that("mean and rms equal the explicit averages over the draws, for every metric", {
  ps <- distPs(tree = TRUE)
  for (taxa in list(NULL, sprintf("t%02d", 1:15))) for (metric in c("bray", "jaccard", "hellinger", "unifrac")) {
    s <- rep8(taxa = taxa)
    d <- perDraw(s, ps, metric)
    out <- streamDistance(s, ps, metric)
    expect_s3_class(out$mean, "dist")
    expect_identical(attr(out$mean, "Labels"), samples)
    expect_equal(mat(out$mean), meanOf(d), ignore_attr = TRUE, info = metric)
    expect_equal(mat(out$rms), rmsOf(d), ignore_attr = TRUE, info = metric)
    expect_identical(out$dropped, character())
  }
})

test_that("adonis2 on rms gives the mean of the draws' sums of squares", {
  ps <- distPs(); s <- rep8(); g <- data.frame(g = c("a", "b", "a", "b", "a"))
  ss <- function(d) vegan::adonis2(d ~ g, data = g, permutations = 0)$SumOfSqs[1]
  each <- vapply(perDraw(s, ps, "bray"), function(d) ss(stats::as.dist(d)), 1)
  expect_equal(ss(streamDistance(s, ps, "bray")$rms), mean(each), tolerance = 1e-8)
})

test_that("a sample empty in any draw is dropped from both matrices, and nothing is NaN", {
  ps <- distPs(tree = TRUE, rare = "s02"); guild <- c("t29", "t30")
  s <- rep8(taxa = guild)
  empty <- vapply(1:8, function(i) phyloseq::sample_sums(streamDraw(s, ps, i))[["s02"]] == 0, NA)
  expect_true(any(empty) && !all(empty))       # the case under test
  kept <- setdiff(samples, "s02")
  for (metric in c("bray", "jaccard", "hellinger", "unifrac")) {
    expect_no_warning(out <- streamDistance(s, ps, metric))
    expect_identical(out$dropped, "s02")
    expect_identical(attr(out$mean, "Labels"), kept)
    expect_identical(attr(out$rms, "Labels"), kept)
    expect_true(all(is.finite(out$mean)) && all(is.finite(out$rms)))
    d <- lapply(1:8, function(i)
      mat(computeDissimilarity(phyloseq::prune_samples(kept, streamDraw(s, ps, i)), metric)))
    expect_equal(mat(out$mean), meanOf(d), ignore_attr = TRUE, info = metric)
    expect_equal(mat(out$rms), rmsOf(d), ignore_attr = TRUE, info = metric)
  }
})

test_that("fewer than two non-empty samples stops, naming the stream", {
  ps <- distPs()
  phyloseq::otu_table(ps)["t01", ] <- c(30L, 0L, 0L, 0L, 0L, 0L)
  expect_error(streamDistance(rep8(taxa = "t01"), ps, "bray"), "repeatedRarefaction@base.*fewer than 2")
  expect_error(streamDistance(newStream("relative", "relative", samples, taxa = "t01"), ps, "bray"),
               "relative.*fewer than 2")
})

test_that("table streams: mean and rms are the one distance of the finished table", {
  ps <- distPs(tree = TRUE)
  streams <- list(newStream("relative", "relative", samples),
                  newStream("presence@base", "presence", samples, depth = 50, seed = 1L),
                  newStream("singleRarefaction@base", "singleRarefaction", samples, depth = 50, seed = 1L))
  for (s in streams) for (metric in s$metrics) {
    out <- streamDistance(s, ps, metric)
    expect_identical(out$mean, out$rms)
    expect_equal(mat(out$mean), mat(computeDissimilarity(streamTable(s, ps), metric)),
                 ignore_attr = TRUE, info = paste(s$label, metric))
  }
  # a sample with no reads of the subset is dropped here too
  phyloseq::otu_table(ps)[c("t01", "t02"), ] <- c(3L, 4L)
  phyloseq::otu_table(ps)[c("t01", "t02"), "s03"] <- 0L
  expect_no_warning(out <- streamDistance(newStream("relative", "relative", samples, taxa = c("t01", "t02")), ps, "bray"))
  expect_identical(out$dropped, "s03")
  expect_identical(attr(out$mean, "Labels"), setdiff(samples, "s03"))
})

test_that("aitchison on a clr stream is the plain Euclidean distance", {
  ps <- distPs(); s <- newStream("clr", "clr", rev(samples))
  tab <- t(as(phyloseq::otu_table(streamTable(s, ps)), "matrix"))
  expect_lt(min(tab), -1)
  expect_no_warning(out <- streamDistance(s, ps, "aitchison"))
  expect_true(all(is.finite(out$mean)))
  expect_equal(mat(out$mean), mat(stats::dist(tab[rev(samples), ])), ignore_attr = TRUE)
  expect_identical(attr(out$mean, "Labels"), rev(samples))
})

test_that("an unsupported metric or method stops, naming the stream and what it supports", {
  ps <- distPs()
  expect_error(streamDistance(newStream("relative", "relative", samples), ps, "jaccard"),
               "relative.*jaccard.*bray, hellinger")
  expect_error(streamDistance(newStream("analyticRarefaction@base", "analyticRarefaction", samples,
                                        depth = 50), ps, "bray"), "analyticRarefaction@base.*no distances")
  expect_error(streamDistance(rep8(), ps, "unifrac"), "repeatedRarefaction@base.*tree")
  withTree <- function(f) { x <- distPs(tree = TRUE); x@phy_tree <- f(x@phy_tree); x }
  bad <- list(ape::unroot, function(t) { t$edge.length <- NULL; t },
              function(t) { t$edge.length[3] <- NA; t }, function(t) { t$edge.length[3] <- -0.1; t })
  for (f in bad) {
    expect_error(streamDistance(rep8(), withTree(f), "unifrac"), "repeatedRarefaction@base.*rooted.*branch lengths")
    expect_error(computeDissimilarity(withTree(f), "unifrac"), "computeDissimilarity.*rooted.*branch lengths")
  }
})

# Unweighted UniFrac straight from its definition: a branch belongs to a sample that has a tip under it.
directUnifrac <- function(m, tree) {
  under <- function(node) if (node <= length(tree$tip.label)) tree$tip.label[node] else
    unlist(lapply(tree$edge[tree$edge[, 1] == node, 2], under))
  has <- sapply(tree$edge[, 2], function(n) rowSums(m[, under(n), drop = FALSE]) > 0)   # samples x branches
  len <- tree$edge.length
  out <- outer(seq_len(nrow(m)), seq_len(nrow(m)), Vectorize(function(a, b)
    sum(len[xor(has[a, ], has[b, ])]) / sum(len[has[a, ] | has[b, ]])))
  dimnames(out) <- list(rownames(m), rownames(m))
  out
}

test_that("UniFrac is right on a tree whose nodes have more than two children", {
  ps <- distPs(tree = TRUE)
  tree <- phyloseq::phy_tree(ps)
  tree$edge.length[tree$edge[, 1] == 31] <- 1   # keep the root's two children, so it stays rooted
  ps@phy_tree <- ape::di2multi(tree, tol = 0.4)
  tree <- phyloseq::phy_tree(ps)
  children <- function(t) tabulate(t$edge[, 1])
  expect_true(ape::is.rooted(tree) && max(children(tree)) > 2)
  countsOf <- function(x) t(as(phyloseq::otu_table(x), "matrix"))
  expect_equal(mat(computeDissimilarity(ps, "unifrac")), directUnifrac(countsOf(ps), tree))
  expect_equal(mat(streamDistance(rep8(), ps, "unifrac")$mean),
               meanOf(lapply(1:8, function(i) directUnifrac(countsOf(streamDraw(rep8(), ps, i)), tree))))
  # a subset whose own root is such a node
  big <- which(children(tree) > 2 & seq_along(children(tree)) > 31)[1]
  guild <- ape::extract.clade(tree, big)
  expect_false(ape::is.rooted(guild))
  phyloseq::otu_table(ps)[guild$tip.label, samples] <- phyloseq::otu_table(ps)[guild$tip.label, samples] + 20L
  for (s in list(rep8(taxa = guild$tip.label, reps = 1L),
                 newStream("singleRarefaction@base", "singleRarefaction", samples, depth = 50, seed = 2L,
                           taxa = guild$tip.label))) {
    tab <- countsOf(if (s$kind == "recipe") streamDraw(s, ps, 1) else streamTable(s, ps))
    out <- streamDistance(s, ps, "unifrac")
    expect_identical(out$dropped, character())
    expect_equal(mat(out$mean), directUnifrac(tab[samples, ], ape::keep.tip(tree, colnames(tab))))
  }
})

test_that("streamDistance leaves the caller's random number state alone", {
  set.seed(5); before <- .Random.seed
  streamDistance(rep8(), distPs(), "bray")
  expect_identical(.Random.seed, before)
})

test_that("subsetDistance takes the samples in the order given", {
  out <- streamDistance(rep8(), distPs(), "bray")$mean
  sub <- subsetDistance(out, samples[c(4, 1, 2)])
  expect_s3_class(sub, "dist")
  expect_equal(mat(sub), mat(out)[c(4, 1, 2), c(4, 1, 2)], ignore_attr = TRUE)
  expect_identical(attr(sub, "Labels"), samples[c(4, 1, 2)])
  expect_error(subsetDistance(out, c("s01", "zzz")), "zzz")
})

# Counts calls to `fn` while the test runs. helper-core.R also sources R/ into the global
# environment, so count where this file's streamDistance() looks `fn` up.
countCalls <- function(fn, env = parent.frame()) {
  n <- new.env(); n$n <- 0L
  orig <- get(fn, envir = environment(streamDistance))
  swapFunction(fn, function(...) { n$n <- n$n + 1L; orig(...) }, env)
  n
}
swapFunction <- function(fn, new, env = parent.frame()) {
  home <- environment(streamDistance); orig <- get(fn, envir = home)
  rebind <- function(f) {
    locked <- bindingIsLocked(fn, home)
    if (locked) unlockBinding(fn, home)
    assign(fn, f, envir = home)
    if (locked) lockBinding(fn, home)
  }
  rebind(new); withr::defer(rebind(orig), envir = env)
}

test_that("the draws are cached by content: label and metric do not matter, the recipe does", {
  ps <- distPs(tree = TRUE); cp <- withr::local_tempdir(); n <- countCalls(".drawCounts")
  go <- function(s, metric = "bray", from = ps) {
    n$n <- 0L; out <- quiet(streamDistance(s, from, metric, cachePath = cp)); list(out = out, draws = n$n)
  }
  first <- go(rep8())
  expect_identical(first$draws, 8L)
  expect_identical(first$out, streamDistance(rep8(), ps, "bray"))
  again <- go(rep8(label = "repeatedRarefaction@other"))
  expect_identical(again$draws, 0L)
  expect_identical(again$out, first$out)
  for (metric in c("jaccard", "hellinger")) {
    r <- go(rep8(), metric)
    expect_identical(r$draws, 0L, info = metric)
    expect_equal(mat(r$out$mean), meanOf(perDraw(rep8(), ps, metric)), ignore_attr = TRUE)
  }
  # columns the distance never reads do not matter
  other <- ps; phyloseq::sample_data(other)$z <- 1
  expect_identical(go(rep8(), from = other)$draws, 0L)
  expect_identical(go(rep8(), "unifrac")$draws, 8L)
  expect_identical(go(rep8(), "unifrac")$draws, 0L)
  longer <- ps; tr <- phyloseq::phy_tree(ps); tr$edge.length <- tr$edge.length * seq_along(tr$edge.length)
  longer@phy_tree <- tr
  expect_identical(go(rep8(), "unifrac", longer)$draws, 8L)
  expect_identical(go(rep8(), "bray", longer)$draws, 0L)

  expect_identical(go(rep8(seed = 2L))$draws, 8L)
  expect_identical(go(rep8(depth = 40))$draws, 8L)
  expect_identical(go(rep8(reps = 5L))$draws, 5L)
  expect_identical(go(rep8(samples. = rev(samples)))$draws, 8L)
  expect_identical(go(rep8(samples. = samples[1:4]))$draws, 8L)
  expect_identical(go(rep8(taxa = sprintf("t%02d", 1:12)))$draws, 8L)
})

test_that("the same numbers under other names are not a hit", {   # Cache() ignores dimnames
  ps <- distPs(); cp <- withr::local_tempdir()
  renamed <- ps; phyloseq::sample_names(renamed) <- c("s02", "s01", sprintf("s%02d", 3:6))
  s2 <- c("s02", "s01", "s03", "s04", "s05")
  rel <- function(x) newStream("relative", "relative", x)
  for (mk in list(function(x) rep8(samples. = x), rel)) {
    quiet(streamDistance(mk(samples), ps, "bray", cachePath = cp))
    out <- quiet(streamDistance(mk(s2), renamed, "bray", cachePath = cp))
    expect_identical(attr(out$mean, "Labels"), s2)
  }
})

test_that("a table stream's distance is cached by its finished table", {
  ps <- distPs(); cp <- withr::local_tempdir(); n <- countCalls(".distanceMatrix")
  s <- function(pc) newStream("clr", "clr", samples, params = list(pseudocount = pc))
  a <- quiet(streamDistance(s(1), ps, "aitchison", cachePath = cp))
  b <- quiet(streamDistance(s(1), ps, "aitchison", cachePath = cp))
  expect_identical(a, b)
  expect_identical(a, streamDistance(s(1), ps, "aitchison"))
  fromCache <- function(expr) any(grepl("Loaded!", testthat::capture_messages(expr)))
  expect_true(fromCache(streamDistance(s(1), ps, "aitchison", cachePath = cp)))
  expect_false(fromCache(streamDistance(s(0.5), ps, "aitchison", cachePath = cp)))
})

test_that("a changed helper recomputes, for draws and for a finished table", {
  ps <- distPs(tree = TRUE); cp <- withr::local_tempdir()
  single <- newStream("singleRarefaction@base", "singleRarefaction", samples, depth = 50, seed = 1L)
  for (s in list(rep8(), single)) {
    go <- function(metric) quiet(streamDistance(s, ps, metric, cachePath = cp))$mean
    jac <- go("jaccard"); uni <- go("unifrac")
    local({
      swapFunction(".sharedToDistance", function(b) {
        s <- as.matrix(Matrix::tcrossprod(b)); s[] <- 0.5; s
      })
      expect_true(all(go("jaccard") == 0.5))
      expect_true(all(go("unifrac") == 0.5))
    })
    expect_identical(go("jaccard"), jac)
    expect_identical(go("unifrac"), uni)
  }
})
