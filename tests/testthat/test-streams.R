mkPs <- function(n = 12, p = 30, seed = 1L) {
  withr::with_seed(seed, {
    m <- matrix(stats::rpois(n * p, 8) * sample(1:4, n * p, TRUE), nrow = p,
                dimnames = list(sprintf("t%02d", seq_len(p)), sprintf("s%02d", seq_len(n))))
  })
  phyloseq::phyloseq(phyloseq::otu_table(m, taxa_are_rows = TRUE),
                     phyloseq::sample_data(data.frame(g = rep(c("a", "b"), length.out = n),
                                                      row.names = colnames(m))))
}
countsOf <- function(ps) as(phyloseq::otu_table(ps), "matrix")

test_that("streamMethods covers the spec table and the exploratory and stored methods", {
  m <- streamMethods()
  expect_true(all(c("raw", "rawDepth", "relative", "presence", "clr", "singleRarefaction", "analyticRarefaction",
                    "repeatedRarefaction", "asymptotic", "coverageRarefaction", "SRS", "VST") %in% names(m)))
  expect_identical(m$repeatedRarefaction$serves, c("distance", "draws"))
  expect_identical(m$repeatedRarefaction$kind, "recipe")
  expect_identical(m$SRS$kind, "table")
  expect_true(m$asymptotic$exploratory && !m$singleRarefaction$exploratory)
  expect_true(all(vapply(m, function(x) x$depths %in% c("none", "base", "each"), logical(1))))
  expect_identical(m$clr$metrics, "aitchison")
})

test_that("newStream takes kind, properties and metrics from the method table", {
  s <- newStream("singleRarefaction@base", "singleRarefaction", c("s01", "s02"), depth = 100, seed = 1L)
  expect_s3_class(s, "normStream")
  expect_identical(s$kind, "table")
  expect_true(all(c("integerCounts", "equalDepth") %in% s$properties))
  expect_error(newStream("relative", "bogus", "s01"), "bogus")
  expect_error(newStream("clr", "relative", "s01"), "clr.*relative")
})

test_that("relative sums to 1 and clr is centred per sample", {
  ps <- mkPs(); ids <- phyloseq::sample_names(ps)
  rel <- streamTable(newStream("relative", "relative", ids), ps)
  expect_equal(unname(colSums(countsOf(rel))), rep(1, length(ids)))
  clr <- streamTable(newStream("clr", "clr", ids), ps)
  expect_true(all(abs(colMeans(countsOf(clr))) < 1e-8))
})

test_that("raw returns the counts, pruned to the stream's samples in ps order", {
  ps <- mkPs(); ids <- phyloseq::sample_names(ps)
  out <- streamTable(newStream("raw", "raw", rev(ids)[1:5]), ps)
  expect_identical(phyloseq::sample_names(out), ids[ids %in% ids[8:12]])
  expect_identical(unname(countsOf(out)), unname(countsOf(ps)[, ids[8:12]]))
})

test_that("singleRarefaction over the samples at the depth equals today's whole-table call", {
  ps <- mkPs(); depth <- floor(stats::median(phyloseq::sample_sums(ps)))
  ids <- phyloseq::sample_names(ps)[phyloseq::sample_sums(ps) >= depth]
  skip_if_not(file.exists(old <- file.path("..", "..", "..", "modules", "normalize", "R",
                                           "normalizeSingleRarefaction.R")))
  e <- new.env(); sys.source(old, envir = e)
  want <- e$normalizeSingleRarefaction(ps, list(rarefyDepth = depth, rngSeed = 7L))
  got <- streamTable(newStream("singleRarefaction@base", "singleRarefaction", ids, depth = depth, seed = 7L), ps)
  expect_identical(countsOf(got), countsOf(want))
  expect_true(all(phyloseq::sample_sums(got) == depth))
})

test_that("a subset is the whole draw pruned to it", {
  ps <- mkPs(); depth <- min(phyloseq::sample_sums(ps)); ids <- phyloseq::sample_names(ps)
  whole <- streamTable(newStream("singleRarefaction@base", "singleRarefaction", ids, depth = depth, seed = 3L), ps)
  keep <- phyloseq::taxa_names(ps)[c(2, 5, 9, 11)]
  sub <- streamTable(newStream("singleRarefaction@base", "singleRarefaction", ids, depth = depth, seed = 3L,
                               taxa = keep), ps)
  expect_identical(countsOf(sub), countsOf(whole)[keep, , drop = FALSE])
})

test_that("presence is 0/1 of one rarefaction", {
  ps <- mkPs(); depth <- min(phyloseq::sample_sums(ps)); ids <- phyloseq::sample_names(ps)
  pr <- streamTable(newStream("presence@base", "presence", ids, depth = depth, seed = 3L), ps)
  expect_true(all(countsOf(pr) %in% c(0, 1)))
})

test_that("recipes stop, naming the stream", {
  ps <- mkPs(); ids <- phyloseq::sample_names(ps)
  for (m in c("analyticRarefaction", "repeatedRarefaction", "asymptotic", "coverageRarefaction"))
    expect_error(streamTable(newStream(paste0(m, "@base"), m, ids, depth = 10, seed = 1L), ps),
                 paste0(m, "@base.*no single table"))
})

test_that("missing sample or taxon ids stop; stored tables are cut to the taxa", {
  ps <- mkPs(); ids <- phyloseq::sample_names(ps)
  expect_error(streamTable(newStream("raw", "raw", c(ids, "zzz")), ps), "zzz")
  expect_error(streamTable(newStream("raw", "raw", ids, taxa = c("t01", "nope")), ps), "nope")
  tab <- ps
  s <- newStream("VST", "VST", ids, taxa = c("t01", "t02"), table = tab)
  expect_identical(phyloseq::taxa_names(streamTable(s, ps)), c("t01", "t02"))
  expect_error(streamTable(newStream("SRS@base", "SRS", ids, depth = 5), ps), "table")
})

test_that("a default stream for 300 samples is small", {
  ids <- sprintf("sample_%03d", 1:300)
  s <- newStream("singleRarefaction@base", "singleRarefaction", ids, depth = 5000, seed = 42L)
  expect_lt(as.numeric(object.size(s)), 100 * 1024)
})

test_that("one rarefaction is the same on a parallel worker and leaves the random state alone", {
  ps <- mkPs(); depth <- min(phyloseq::sample_sums(ps)) + 5
  old <- RNGkind(); withr::defer(do.call(RNGkind, as.list(old)))
  set.seed(1)
  want <- countsOf(rarefyOnce(ps, depth, 7L))
  RNGkind("L'Ecuyer-CMRG"); set.seed(99)      # the generator of a parallel worker
  before <- .Random.seed
  expect_identical(countsOf(rarefyOnce(ps, depth, 7L)), want)
  expect_identical(.Random.seed, before)
  # a session that has drawn nothing yet
  rm(".Random.seed", envir = globalenv())
  expect_identical(countsOf(rarefyOnce(ps, depth, 7L)), want)
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})
