decayFixture <- function(drop = NULL, third = FALSE) {
  ga <- expand.grid(x = 0:5, y = 0:5)
  co <- rbind(
    data.frame(sampleId = paste0("a", 1:36), site = "a", x_m = ga$x * 8, y_m = ga$y * 8),
    data.frame(sampleId = paste0("b", 1:36), site = "b", x_m = ga$x * 10, y_m = ga$y * 10))
  if (third)
    co <- rbind(co, data.frame(sampleId = c("c1", "c2"), site = "c",
                               x_m = c(0, 9), y_m = 0))
  pairs <- withinSiteDistances(co)
  ids <- co$sampleId
  m <- matrix(1, length(ids), length(ids), dimnames = list(ids, ids))
  m[cbind(pairs$idA, pairs$idB)] <- 1 - exp(-pairs$distance / 30)
  m[cbind(pairs$idB, pairs$idA)] <- m[cbind(pairs$idA, pairs$idB)]
  diag(m) <- 0
  if (!is.null(drop)) m <- m[setdiff(ids, drop), setdiff(ids, drop)]
  cls <- spatialDistanceClasses(pairs, shared = TRUE)
  list(diss = stats::as.dist(m), pairs = pairs, cls = cls)
}

test_that("planted gradient, unequal spacing", {
  f <- decayFixture()
  r <- distanceDecayBySite(f$diss, f$pairs, f$cls, shortBand = c(0, 8.5))
  b <- r$bySite
  expect_true(all(b$decay_slope > 0))
  ratio <- b$decay_slope[b$site == "a"] / b$decay_slope[b$site == "b"]
  expect_gt(ratio, 0.9); expect_lt(ratio, 1.1)
  expect_true(all(b$mantel_r > 0.9))
  expect_true(all(c("site", "class_lower", "class_upper", "mean_log_distance",
                    "mean_dissimilarity", "pairs") %in% names(r$byClass)))
})

test_that("short band and minPairs", {
  f <- decayFixture()
  r <- distanceDecayBySite(f$diss, f$pairs, f$cls, shortBand = c(0, 8.5))
  a <- r$bySite[r$bySite$site == "a", ]
  expect_equal(a$short_pairs, 60)
  expect_equal(a$short_range_dissimilarity, 1 - exp(-8 / 30))
  expect_equal(a$n_pairs, 630)
  r2 <- distanceDecayBySite(f$diss, f$pairs, f$cls, shortBand = c(0, 8.5), minPairs = 61)
  a2 <- r2$bySite[r2$bySite$site == "a", ]
  expect_true(is.na(a2$short_range_dissimilarity))
  expect_equal(a2$short_pairs, 60)
})

test_that("ids missing from diss are counted", {
  f <- decayFixture(drop = "a1")
  r <- distanceDecayBySite(f$diss, f$pairs, f$cls, shortBand = c(0, 8.5))
  expect_equal(r$bySite$pairs_no_data[r$bySite$site == "a"], 35)
  expect_equal(r$bySite$pairs_no_data[r$bySite$site == "b"], 0)
})

test_that("excluded site gets NA summaries", {
  f <- decayFixture(third = TRUE)
  r <- distanceDecayBySite(f$diss, f$pairs, f$cls, shortBand = c(0, 8.5))
  b <- r$bySite
  expect_true(b$excluded[b$site == "c"])
  expect_true(is.na(b$decay_slope[b$site == "c"]))
  expect_true(is.na(b$short_range_dissimilarity[b$site == "c"]))
  expect_false(any(b$excluded[b$site != "c"]))
  expect_true(all(b$decay_slope[b$site != "c"] > 0))
})

test_that("siteLevelTable stops when a column varies within a site", {
  meta <- data.frame(site = c("a", "a", "b"), g = c("x", "x", "y"), h = c(1, 2, 3))
  expect_equal(siteLevelTable(meta, "site", "g"),
               data.frame(site = c("a", "b"), g = c("x", "y")))
  expect_error(siteLevelTable(meta, "site", c("g", "h")), "varies within site")
})

test_that("decaySiteTest coerces and drops visibly", {
  set.seed(1)
  group <- rep(c("A", "B", "C"), 3)
  strata <- rep(1:3, each = 3)
  summ <- c(0, 1, 2)[match(group, c("A", "B", "C"))] + stats::rnorm(9, sd = 0.2)
  sites <- paste0("s", 1:9)
  bySite <- data.frame(site = sites, summary = summ)
  st <- data.frame(site = sites, group = group, strata = strata)
  r <- decaySiteTest(bySite, st, "summary", "group", "strata")
  expect_equal(r$result$df, 2)
  expect_lt(r$result$p, 0.01)
  expect_equal(r$result$formula, "summary ~ group + strata")
  d <- data.frame(summary = summ, group = factor(group), strata = strata)
  pNum <- stats::anova(stats::lm(summary ~ strata, d),
                       stats::lm(summary ~ group + strata, d))$`Pr(>F)`[2]
  expect_false(isTRUE(all.equal(pNum, r$result$p)))
  r0 <- decaySiteTest(bySite, st, "summary", "group")
  expect_equal(r0$result$formula, "summary ~ group")
  # single-site level
  st2 <- st[1:7, ]; st2$group <- c("A", "B", "A", "B", "A", "B", "C")
  r2 <- decaySiteTest(bySite, st2, "summary", "group")
  expect_true("s7" %in% r2$dropped$site)
  expect_equal(r2$result$df, 1)
  # NA summary
  b3 <- bySite; b3$summary[1] <- NA
  r3 <- decaySiteTest(b3, st, "summary", "group")
  expect_true("s1" %in% r3$dropped$site)
  expect_equal(r3$result$n_sites, 8)
})

test_that("decaySiteTest continuous term and too few levels", {
  sites <- paste0("s", 1:6)
  bySite <- data.frame(site = sites, summary = c(1, 2, 2.5, 4, 5.2, 6))
  st <- data.frame(site = sites, dose = 1:6, blk = rep(1:2, 3))
  r <- decaySiteTest(bySite, st, "summary", "dose", "blk", continuous = TRUE)
  expect_equal(r$result$df, 1)
  expect_lt(r$result$p, 0.01)
  st$g <- rep("A", 6)
  r1 <- decaySiteTest(bySite, st, "summary", "g")
  expect_equal(nrow(r1$result), 0)
  expect_gt(nrow(r1$dropped), 0)
})

test_that("decaySiteTest records sites missing from the site table", {
  sites <- paste0("s", 1:6)
  bySite <- data.frame(site = sites, summary = c(1, 2, 2.5, 4, 5.2, 6))
  st <- data.frame(site = sites[1:5], g = c("A", "B", "A", "B", "A"))
  r <- decaySiteTest(bySite, st, "summary", "g")
  expect_equal(r$dropped$reason[r$dropped$site == "s6"], "no site-level row")
  expect_equal(r$result$n_sites, 5)
})

test_that("decaySiteTest stops on a non-numeric continuous term", {
  sites <- paste0("s", 1:6)
  bySite <- data.frame(site = sites, summary = c(1, 2, 2.5, 4, 5.2, 6))
  st <- data.frame(site = sites, dose = as.character(1:6))
  expect_error(decaySiteTest(bySite, st, "summary", "dose", continuous = TRUE), "dose")
})
