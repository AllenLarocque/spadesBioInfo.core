mkCoords <- function(x, y, site, ids = paste0("s", seq_along(x))) {
  data.frame(sampleId = ids, site = as.character(site), x_m = x, y_m = y,
             stringsAsFactors = FALSE)
}
gridTwoSites <- function() {
  g <- expand.grid(x = 0:4, y = 0:4)
  g <- rbind(g, g)
  mkCoords(g$x, g$y, rep(1:2, each = 25))
}

test_that("hand case matches the brief value", {
  co <- mkCoords(c(0, 10, 20, 0, 10, 30), 0, c(1, 1, 1, 2, 2, 2))
  r <- setNames(c(1, 2, 6, 5, 5, 8), co$sampleId)
  set.seed(1)
  out <- moranResidualTest(r, co, nPerm = 4999)
  expect_equal(out$summary$I, -0.3458333333, tolerance = 1e-9)
  expect_lt(abs(out$summary$expected - (-0.5)), 0.02)
  expect_equal(out$summary$n, 6)
})

test_that("coincident cores give a finite I", {
  co <- mkCoords(c(0, 10, 20, 0, 10, 30, 0), 0, c(1, 1, 1, 2, 2, 2, 1))
  r <- setNames(c(1, 2, 6, 5, 5, 8, 3), co$sampleId)
  set.seed(1)
  out <- moranResidualTest(r, co, nPerm = 49)
  expect_true(is.finite(out$summary$I))
})

test_that("constant residuals give NA and a message; icc is near 1", {
  co <- mkCoords(c(0, 10, 20, 0, 10, 30), 0, c(1, 1, 1, 2, 2, 2))
  r <- setNames(c(1, 1, 1, 9, 9, 9), co$sampleId)
  expect_message(out <- moranResidualTest(r, co, nPerm = 19), "constant within")
  expect_true(is.na(out$summary$I))
  expect_gt(residualIcc(r, co$site), 0.99)
})

test_that("planted gradient is detected, noise is not", {
  co <- gridTwoSites()
  set.seed(1)
  r <- setNames(co$x_m + rnorm(50, sd = 0.1), co$sampleId)
  out <- moranResidualTest(r, co, nPerm = 199)
  expect_gt(out$summary$I, 0.15)
  expect_lte(out$summary$p, 0.01)
  expect_true(all(c("class_lower", "class_upper", "I", "expected", "pairs") %in%
                    names(out$correlogram)))
  expect_equal(sort(out$bySite$site), c("1", "2"))
  set.seed(2)
  r2 <- setNames(rnorm(50), co$sampleId)
  expect_gt(moranResidualTest(r2, co, nPerm = 199)$summary$p, 0.05)
})

test_that("singleton site leaves n and has NA I", {
  co <- gridTwoSites()
  co <- rbind(co, mkCoords(2, 2, 3, ids = "lone"))
  set.seed(1)
  r <- setNames(c(co$x_m[1:50] + rnorm(50, sd = 0.1), 4), co$sampleId)
  out <- moranResidualTest(r, co, nPerm = 19)
  expect_equal(out$summary$n, 50)
  expect_true(is.na(out$bySite$I[out$bySite$site == "3"]))
})

test_that("ids without coordinates are dropped and named", {
  co <- gridTwoSites()
  set.seed(1)
  r <- setNames(rnorm(50), co$sampleId)
  r <- c(r, zz = 1)
  out <- moranResidualTest(r, co, nPerm = 19)
  expect_equal(out$summary$dropped, "zz")
})

test_that("distance classes: shared range, exclusion, cap, numeric edges", {
  pr <- rbind(
    data.frame(idA = "a", idB = as.character(1:10), site = "A", distance = 1:10),
    data.frame(idA = "b", idB = as.character(1:18), site = "B", distance = 3:20),
    data.frame(idA = "c", idB = c("1", "2"), site = "C", distance = c(4, 6)))
  cl <- spatialDistanceClasses(pr, shared = TRUE)
  expect_equal(cl$lower, 3)
  expect_equal(cl$upper, 10)
  expect_equal(cl$sites_excluded, "C")
  expect_equal(sort(cl$sites_used), c("A", "B"))
  expect_equal(spatialDistanceClasses(pr, shared = TRUE, maxDistance = 8)$upper, 8)
  expect_equal(spatialDistanceClasses(pr, shared = TRUE, classes = c(3, 5, 10))$edges,
               c(3, 5, 10))
  disjoint <- rbind(pr[pr$site == "A", ], transform(pr[pr$site == "B", ], distance = distance + 20))
  expect_error(spatialDistanceClasses(disjoint, shared = TRUE), "range")
})

test_that("icc matches hand values", {
  expect_equal(residualIcc(c(0, 2, 10, 12), c(1, 1, 2, 2)), 98 / 102)
  # 3 sites of 2: means 1, 6, 14; grand mean 7
  r <- c(0, 2, 4, 8, 10, 18); s <- rep(1:3, each = 2)
  ssb <- 2 * ((1 - 7)^2 + (6 - 7)^2 + (14 - 7)^2)   # 172
  ssw <- 2 + 8 + 32                                  # 42
  msb <- ssb / (3 - 1 - 1)                           # siteDf = 1
  msw <- ssw / (6 - 3)                               # 14
  n0 <- (6 - 12 / 6) / (3 - 1)                       # 2
  expect_equal(residualIcc(r, s, siteDf = 1), (msb - msw) / (msb + (n0 - 1) * msw))
  expect_equal(residualIcc(r, s, siteDf = 1), 158 / 186)
})

test_that("correlogram: explicit bad classes stop, auto with too few edges messages", {
  co <- gridTwoSites()
  set.seed(1)
  r <- setNames(rnorm(50), co$sampleId)
  expect_error(moranResidualTest(r, co, nPerm = 9, classes = c(100, 200)), "fewer than 2")
  co1 <- mkCoords(c(0, 1, 0, 1), 0, c(1, 1, 2, 2))
  r1 <- setNames(c(1, 2, 3, 5), co1$sampleId)
  expect_message(out <- moranResidualTest(r1, co1, nPerm = 9), "fewer than 2")
  expect_equal(nrow(out$correlogram), 0)
  expect_true(is.finite(out$summary$I))
})

test_that("icc returns NA with a message when degrees of freedom run out", {
  r <- c(0, 2, 4, 8, 10, 18); s <- rep(1:3, each = 2)
  expect_message(v <- residualIcc(r, s, siteDf = 2), "between-site df")
  expect_true(is.na(v))
  expect_message(v <- residualIcc(r, s, siteDf = 3), "between-site df")
  expect_true(is.na(v))
  expect_message(v <- residualIcc(c(1, 2, 3), c(1, 1, 1)), "df")
  expect_true(is.na(v))
  expect_message(v <- residualIcc(c(1, 2, 3), c(1, 2, 3)), "within-site df")
  expect_true(is.na(v))
})

test_that("a non-finite residual is dropped and named", {
  co <- gridTwoSites()
  set.seed(1)
  r <- setNames(rnorm(50), co$sampleId)
  r[3] <- NA
  out <- moranResidualTest(r, co, nPerm = 19)
  expect_equal(out$summary$dropped, "s3")
  expect_true(is.finite(out$summary$I))
})

test_that("all-zero-distance sites and no-pair data are handled", {
  co <- mkCoords(rep(0, 6), 0, c(1, 1, 1, 2, 2, 2))
  r <- setNames(c(1, 2, 6, 5, 5, 8), co$sampleId)
  expect_message(out <- moranResidualTest(r, co, nPerm = 19), "correlogram left empty")
  expect_equal(nrow(out$correlogram), 0)
  expect_error(moranResidualTest(r, co, nPerm = 19, classes = c(1, 5)),
               class = "spatialTooFewEdges")
  co1 <- mkCoords(c(0, 0, 0), 0, 1:3)
  expect_message(out <- moranResidualTest(setNames(c(1, 2, 3), co1$sampleId), co1,
                                          nPerm = 19), "no site has two or more")
  expect_true(is.na(out$summary$I))
})

test_that("a site with only zero distances is excluded from the classes", {
  pr <- rbind(
    data.frame(idA = "a", idB = as.character(1:10), site = "A", distance = 1:10),
    data.frame(idA = "z", idB = c("1", "2", "3"), site = "Z", distance = 0))
  cl <- spatialDistanceClasses(pr, shared = TRUE)
  expect_equal(cl$sites_excluded, "Z")
  expect_equal(cl$sites_used, "A")
  # and the decay summary marks it excluded
  ids <- c("a", as.character(1:10), "z")
  m <- matrix(0.5, length(ids), length(ids), dimnames = list(ids, ids)); diag(m) <- 0
  b <- distanceDecayBySite(stats::as.dist(m), pr, cl, shortBand = c(0, 5))$bySite
  expect_true(b$excluded[b$site == "Z"])
  expect_false(b$excluded[b$site == "A"])
})

test_that("correlogram numbers match a hand calculation", {
  co <- mkCoords(c(0, 10, 20, 0, 10, 30), 0, c(1, 1, 1, 2, 2, 2))
  r <- c(1, 2, 6, 5, 5, 8)
  site <- c(1, 1, 1, 2, 2, 2)
  set.seed(1)
  out <- moranResidualTest(setNames(r, co$sampleId), co, nPerm = 2000,
                           classes = c(10, 15, 30))
  cg <- out$correlogram
  expect_equal(cg$class_upper, c(15, 30))
  expect_equal(cg$pairs, c(3, 3))
  # class [15, 30]: pairs (s1,s3) 20, (s5,s6) 20, (s4,s6) 30
  z <- r - ave(r, site)
  pairsIdx <- rbind(c(1, 3), c(5, 6), c(4, 6))
  B <- matrix(0, 6, 6); B[pairsIdx] <- 1; B[pairsIdx[, 2:1]] <- 1
  Ihand <- (6 / sum(B)) * sum(z * (B %*% z)) / sum(z^2)
  expect_equal(Ihand, -1)
  expect_equal(cg$I[2], Ihand, tolerance = 1e-9)
  # exact permutation mean over the 6 x 6 within-site permutations
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  ex <- mean(unlist(lapply(perms, function(p1) lapply(perms, function(p2) {
    zp <- z[c(p1, 3 + p2)]
    (6 / sum(B)) * sum(zp * (B %*% zp)) / sum(z^2)
  }))))
  expect_lt(abs(cg$expected[2] - ex), 0.1)
})

test_that("residuals constant within sites up to rounding give NA", {
  g <- expand.grid(x = 0:2, y = 0:2)
  co <- mkCoords(rep(g$x * 10, 4), rep(g$y * 10, 4), rep(1:4, each = 9))
  # 0.1 + 0.2 - 0.3 is about 5.6e-17, not 0: the spread left after centring
  y <- rep(c(0.3, 2.1, 3.9, 8.7), each = 9) + rep(c(0, 0.1 + 0.2 - 0.3), length.out = 36)
  r <- setNames(stats::residuals(stats::lm(y ~ 1)), co$sampleId)
  expect_message(out <- moranResidualTest(r, co, nPerm = 19), "constant within")
  expect_true(is.na(out$summary$I))
  expect_true(all(is.na(out$bySite$I)))
  expect_equal(nrow(out$correlogram), 0)
})

test_that("residuals of a site-mean model on site-constant data give NA", {
  g <- expand.grid(x = 0:2, y = 0:2)
  co <- mkCoords(rep(g$x * 10, 4), rep(g$y * 10, 4), rep(1:4, each = 9))
  site <- factor(rep(1:4, each = 9))
  y <- rep(c(0.3, 2.1, 3.9, 8.7), each = 9)
  # every residual is rounding noise, so the relative check alone cannot see it
  r <- setNames(stats::residuals(stats::lm(y ~ site)), co$sampleId)
  expect_message(out <- moranResidualTest(r, co, nPerm = 19), "constant within")
  expect_true(is.na(out$summary$I))
  expect_true(all(is.na(out$bySite$I)))
})
