# compareAlpha

mkAl <- function(ids = list(ampA = letters[1:4], ampB = letters[2:5]), vals = NULL, subs = "whole") {
  one <- function(a) {
    i <- ids[[a]]
    do.call(rbind, lapply(subs, function(s) data.frame(
      amplicon = a, sampleId = i, subset = s,
      Shannon = if (is.null(vals)) seq_along(i) * 1.5 + (a == "ampB") else vals[[a]],
      hill_q1 = seq_along(i) * 2, breakaway_se = 1, hill_q1_lo = 0, Observed_oracle = 3,
      stringsAsFactors = FALSE)))
  }
  list(alpha = rbind(one("ampA"), one("ampB")))
}
dsg <- data.frame(id = letters[1:6], group = rep(c("g1", "g2"), 3), stringsAsFactors = FALSE)
prA <- function(...) {
  p <- list(amplicons = c("ampA", "ampB"), subsets = "shared", alphaIds = c("b", "c", "d"),
            design = dsg, hillSize = list(ampA = 100, ampB = 200))
  a <- list(...)
  for (n in names(a)) p[n] <- list(a[[n]])
  p
}

test_that("only shared joinable ids", {
  d <- compareAlpha(mkAl(), NULL, prA())$tables$alphaAcross
  expect_setequal(d$id, c("b", "c", "d"))
  expect_equal(d$group[d$id == "b"][1], "g2")
})

test_that("pooled and within-group rho with n", {
  n <- 12
  ids <- paste0("s", 1:n)
  dd <- data.frame(id = ids, group = rep(c("g1", "g2"), each = 6), stringsAsFactors = FALSE)
  v <- list(ampA = 1:n, ampB = (1:n)^2)
  rw <- list(alpha = rbind(
    data.frame(amplicon = "ampA", sampleId = ids, subset = "whole", Shannon = v$ampA),
    data.frame(amplicon = "ampB", sampleId = ids, subset = "whole", Shannon = v$ampB)))
  out <- compareAlpha(rw, NULL, prA(alphaIds = ids, design = dd))$tables$alphaAcrossCorrelation
  p <- out[out$scope == "pooled", ]
  expect_equal(p$rho, 1); expect_equal(p$n, 12L); expect_true(is.na(p$group))
  w <- out[out$scope == "within_group", ]
  expect_equal(sort(w$group), c("g1", "g2")); expect_equal(w$n, c(6L, 6L))
  expect_equal(out$metric, rep("Shannon", 3)); expect_equal(out$amplicon_a, rep("ampA", 3))
})

test_that("4 pairs gives NA with reason", {
  ids <- paste0("s", 1:4)
  rw <- list(alpha = rbind(
    data.frame(amplicon = "ampA", sampleId = ids, subset = "whole", Shannon = 1:4),
    data.frame(amplicon = "ampB", sampleId = ids, subset = "whole", Shannon = 4:1)))
  out <- compareAlpha(rw, NULL, prA(alphaIds = ids))$tables$alphaAcrossCorrelation
  p <- out[out$scope == "pooled", ]
  expect_true(is.na(p$rho)); expect_equal(p$n, 4L); expect_equal(p$reason, "fewer than 5 pairs")
})

test_that("constant gives reason constant", {
  ids <- paste0("s", 1:6)
  rw <- list(alpha = rbind(
    data.frame(amplicon = "ampA", sampleId = ids, subset = "whole", Shannon = 2),
    data.frame(amplicon = "ampB", sampleId = ids, subset = "whole", Shannon = 1:6)))
  out <- compareAlpha(rw, NULL, prA(alphaIds = ids))$tables$alphaAcrossCorrelation
  p <- out[out$scope == "pooled", ]
  expect_true(is.na(p$rho)); expect_equal(p$reason, "constant"); expect_equal(p$n, 6L)
})

test_that("breakaway_se and oracle columns are not metrics", {
  d <- compareAlpha(mkAl(), NULL, prA())$tables$alphaAcross
  expect_setequal(d$metric, c("Shannon", "hill_q1"))
})

test_that("pair label rows", {
  rw <- mkAl(subs = c("whole", "core"))
  out <- compareAlpha(rw, NULL, prA(subsetPairs = list(c(ampA = "whole", ampB = "core"))))
  cr <- out$tables$alphaAcrossCorrelation
  expect_true("ampA:whole|ampB:core" %in% cr$subset)
  expect_setequal(setdiff(cr$subset, "ampA:whole|ampB:core"), c("core", "whole"))
  expect_error(compareAlpha(rw, NULL, prA(subsetPairs = list(c(ampA = "whole", ampB = "zzz")))),
               "not found")
})

test_that("no ids gives no_matched_cores and typed empty tables", {
  out <- compareAlpha(mkAl(), NULL, prA(alphaIds = character()))
  expect_equal(out$coverage$status, "no_matched_cores")
  expect_equal(nrow(out$tables$alphaAcross), 0L)
  expect_equal(nrow(out$tables$alphaAcrossCorrelation), 0L)
  expect_true(all(c("hill_size", "value") %in% names(out$tables$alphaAcross)))
})

test_that("hill_size per amplicon, NA for non-Hill metrics", {
  d <- compareAlpha(mkAl(), NULL, prA())$tables$alphaAcross
  h <- d[d$metric == "hill_q1", ]
  expect_equal(unique(h$hill_size[h$amplicon == "ampA"]), 100)
  expect_equal(unique(h$hill_size[h$amplicon == "ampB"]), 200)
  expect_true(all(is.na(d$hill_size[d$metric == "Shannon"])))
})

test_that("phylo rows stay selected and correlated when one amplicon has no alpha table", {
  mkPh <- function(a) data.frame(amplicon = a, sampleId = c("b", "c", "d", "e", "f"),
                                 subset = "whole", faith_pd = c(1, 3, 2, 5, 4),
                                 stringsAsFactors = FALSE)
  al <- mkAl()$alpha
  rw <- list(alpha = al[al$amplicon == "ampA", ], phylo = rbind(mkPh("ampA"), mkPh("ampB")))
  out <- compareAlpha(rw, NULL, prA(alphaIds = c("b", "c", "d", "e", "f"), design = rbind(
    dsg, data.frame(id = "g", group = "g1")))
  )$tables
  ph <- out$alphaAcross[out$alphaAcross$metric == "faith_pd", ]
  expect_true(nrow(ph) > 0 && all(ph$selected))
  cr <- out$alphaAcrossCorrelation
  expect_equal(cr$rho[cr$metric == "faith_pd" & cr$scope == "pooled"], 1)
})

test_that("a bad subset pair stops even with no matched ids", {
  rw <- mkAl()
  expect_error(compareAlpha(rw, NULL, prA(alphaIds = character(),
                 subsetPairs = list(c(ampA = "whole", ampB = "zzz")))), "ampB:zzz not found")
  expect_error(compareAlpha(list(), NULL, prA(alphaIds = character(),
                 subsetPairs = list(c(ampA = "whole", ampB = "whole")))), "not found")
})

test_that("hill size missing for an amplicon gives NA", {
  d <- compareAlpha(mkAl(), NULL, prA(hillSize = list(ampA = 100)))$tables$alphaAcross
  expect_true(all(is.na(d$hill_size[d$amplicon == "ampB"])))
})
