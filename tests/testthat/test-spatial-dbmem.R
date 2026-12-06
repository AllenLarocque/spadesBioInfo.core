# Fixtures: one 6 x 6 grid site, and two sites of 30 irregular points.
gridSite <- function() {
  g <- expand.grid(x = 0:5, y = 0:5)
  data.frame(sampleId = paste0("g", 1:36), site = "g", x_m = g$x * 10, y_m = g$y * 10)
}
twoSites <- function(seed = 1) {
  set.seed(seed)
  data.frame(sampleId = c(paste0("a", 1:30), paste0("b", 1:30)),
             site = rep(c("A", "B"), each = 30),
             x_m = stats::runif(60, 0, 60), y_m = stats::runif(60, 0, 60))
}
# Community of 30 taxa, driven by `driver` (length 60) or by nothing.
plantedComm <- function(driver) {
  loading <- stats::runif(30, -1, 1)
  lambda <- exp(2 + 1.5 * driver %o% loading)
  m <- matrix(stats::rpois(length(lambda), lambda), nrow(lambda))
  rownames(m) <- names(driver); m
}
# Weights built here, independently of the package.
testWeights <- function(xy) {
  d <- as.matrix(stats::dist(xy))
  t <- max(vegan::spantree(stats::dist(xy))$dist)
  W <- (1 - (d / (4 * t))^2) * (d <= t); diag(W) <- 0
  list(W = W, d = d, t = t)
}

test_that("dbmem properties", {
  co <- gridSite()
  r <- dbmem(co)
  v <- r$vectors; n <- nrow(co)
  expect_equal(rownames(v), co$sampleId)
  expect_equal(colnames(v), make.names(paste0("g_MEM", seq_len(ncol(v)))))
  expect_true(ncol(v) > 0)
  expect_true(all(abs(colMeans(v)) < 1e-10))
  expect_true(max(abs(crossprod(v) - n * diag(ncol(v)))) < 1e-8)
  W <- testWeights(cbind(co$x_m, co$y_m))$W
  moranDirect <- apply(v, 2, function(z) n / sum(W) * sum(z * (W %*% z)) / sum(z^2))
  expect_true(max(abs(moranDirect - r$eigen$moran)) < 1e-8)
  expect_true(all(diff(r$eigen$moran) <= 1e-10))
  expect_true(all(r$eigen$moran > 0))
  expect_equal(r$eigen$vector, colnames(v))
  expect_equal(nrow(r$skipped), 0)
})

test_that("truncated PCoA", {
  co <- gridSite()
  r <- dbmem(co)
  tw <- testWeights(cbind(co$x_m, co$y_m))
  n <- nrow(co)
  dt <- tw$d; dt[dt > tw$t] <- 4 * tw$t
  H <- diag(n) - 1 / n
  G <- -0.5 * H %*% dt^2 %*% H
  e <- eigen(G, symmetric = TRUE)
  P <- e$vectors[, e$values > 1e-8]
  v <- r$vectors / sqrt(n)
  # Every kept vector is a positive-eigenvalue PCoA axis of the truncated matrix.
  expect_true(max(abs(v - P %*% crossprod(P, v))) < 1e-8)
  # They are exactly the PCoA axes with positive Moran's I (eigenvalue > 8 t^2).
  Q <- e$vectors[, e$values > 8 * tw$t^2 + 1e-8]
  expect_equal(ncol(Q), ncol(v))
  expect_true(max(abs(Q - v %*% crossprod(v, Q))) < 1e-8)
})

test_that("coincident cores get weight 1", {
  w <- .dbmemWeights(rbind(c(0, 0), c(0, 0), c(1, 0), c(4, 0)))
  expect_equal(w$t, 3)
  expect_equal(w$W[1, 2], 1)
  expect_equal(w$W[2, 1], 1)
  expect_equal(diag(w$W), rep(0, 4))
  expect_equal(w$W[3, 4], 1 - (3 / 12)^2)
  expect_equal(w$W[1, 4], 0)
  r <- dbmem(data.frame(sampleId = paste0("p", 1:4), site = "s",
                        x_m = c(0, 0, 1, 4), y_m = 0))
  expect_equal(nrow(r$skipped), 0)
})

test_that("block diagonal across sites", {
  co <- twoSites()
  r <- dbmem(co)
  v <- r$vectors
  for (j in colnames(v)) {
    s <- r$eigen$site[r$eigen$vector == j]
    expect_true(all(v[co$site != s, j] == 0))
  }
  X <- stats::model.matrix(~ site, co)
  expect_true(max(abs(crossprod(X, v))) < 1e-8)
  expect_setequal(unique(r$eigen$site), c("A", "B"))
})

test_that("small site is skipped with a reason", {
  co <- rbind(gridSite(),
              data.frame(sampleId = c("s1", "s2"), site = "s", x_m = c(0, 5), y_m = 0))
  r <- dbmem(co)
  expect_equal(r$skipped$site, "s")
  expect_equal(r$skipped$reason, "fewer than 3 distinct positions")
  expect_true(all(r$vectors[c("s1", "s2"), ] == 0))
  expect_false("s" %in% r$eigen$site)
})

plantedCase <- function() {
  co <- twoSites(1)
  r <- dbmem(co)
  driver <- r$vectors[, 1]
  comm <- plantedComm(driver)
  list(co = co, mem = r$vectors, first = colnames(r$vectors)[1],
       diss = vegan::vegdist(comm), site = co$site)
}

test_that("planted recovery", {
  set.seed(1)
  p <- plantedCase()
  expect_equal(p$first, "A_MEM1")
  sel <- selectDbmem(p$diss, p$mem, p$site, nPerm = 99)
  expect_true(p$first %in% sel)
  expect_identical(selectDbmem(p$diss, p$mem[, 0], p$site, nPerm = 99), character(0))
})

test_that("variation partitioning", {
  set.seed(1)
  p <- plantedCase()
  sel <- selectDbmem(p$diss, p$mem, p$site, nPerm = 99)
  env <- data.frame(cov = stats::rnorm(60), row.names = rownames(p$mem))
  vp <- spatialVarPart(p$diss, env, p$mem, sel, p$site, nPerm = 99)
  expect_named(vp, c("fraction", "adj_r2", "p"))
  expect_setequal(vp$fraction, c("env_only [a]", "space_only [b]", "site_only [c]",
                                 "env_space [d]", "space_site [e]", "env_site [f]",
                                 "env_space_site [g]", "residual [h]",
                                 "space_given_site", "env_given_site_space"))
  sg <- vp[vp$fraction == "space_given_site", ]
  expect_gt(sg$adj_r2, 0.05)
  expect_lte(sg$p, 0.05)
  expect_true(is.na(vp$p[vp$fraction == "site_only [c]"]))
  eg <- vp[vp$fraction == "env_given_site_space", ]
  expect_equal(eg$adj_r2, vp$adj_r2[vp$fraction == "env_only [a]"])
  expect_false(is.na(eg$p))

  noEnv <- spatialVarPart(p$diss, NULL, p$mem, sel, p$site, nPerm = 99)
  expect_false(any(grepl("^env", noEnv$fraction)))
  expect_setequal(noEnv$fraction, c("space_only [a]", "site_only [b]", "space_site [c]",
                                    "residual [d]", "space_given_site"))

  noSel <- spatialVarPart(p$diss, env, p$mem, character(0), p$site, nPerm = 99)
  expect_false(any(grepl("^space_(only|site)|env_space", noSel$fraction)))
  expect_setequal(noSel$fraction, c("env_only [a]", "site_only [b]", "env_site [c]",
                                    "residual [d]", "space_given_site",
                                    "env_given_site_space"))
  sg0 <- noSel[noSel$fraction == "space_given_site", ]
  expect_equal(sg0$adj_r2, 0)
  expect_lte(sg0$p, 0.05)

  one <- spatialVarPart(p$diss, NULL, p$mem, character(0), p$site, nPerm = 99)
  expect_setequal(one$fraction, c("site_only", "space_given_site"))
  expect_true(is.na(one$p[one$fraction == "site_only"]))
})

test_that("noise: the global space test holds its size", {
  co <- twoSites(1)
  mem <- dbmem(co)$vectors
  pv <- vapply(1:20, function(s) {
    set.seed(100 + s)
    comm <- plantedComm(stats::setNames(rep(0, 60), co$sampleId))
    diss <- vegan::vegdist(comm)
    sel <- selectDbmem(diss, mem, co$site, nPerm = 99)
    vp <- spatialVarPart(diss, NULL, mem, sel, co$site, nPerm = 99)
    vp$p[vp$fraction == "space_given_site"]
  }, numeric(1))
  expect_lte(sum(pv <= 0.05), 3)
})

test_that("siteMantel", {
  anchors <- matrix(c(0, 0, 100, 0, 5000, 0, 5100, 0, 0, 9000, 100, 9000), ncol = 2,
                    byrow = TRUE, dimnames = list(paste0("S", 1:6), c("x", "y")))
  anchors[, 1] <- anchors[, 1] + c(0, 30, 0, 70, 0, 20)
  siteDiss <- stats::dist(anchors)
  r <- siteMantel(siteDiss, anchors, c(1, 1, 2, 2, 3, 3), nPerm = 99)
  expect_named(r, c("r", "p", "n_sites", "caveat", "skipped_reason"))
  expect_gt(r$r, 0.9)
  expect_equal(r$n_sites, 6)
  expect_match(r$caveat, "re-tests")
  expect_true(is.na(r$skipped_reason))

  own <- siteMantel(siteDiss, anchors, 1:6, nPerm = 99)
  expect_true(is.na(own$r)); expect_true(is.na(own$p))
  expect_false(is.na(own$skipped_reason))
  expect_true(is.na(siteMantel(siteDiss, anchors, rep(1, 6), nPerm = 99)$r))

  bad <- anchors; rownames(bad)[1] <- "X"
  expect_error(siteMantel(siteDiss, bad, c(1, 1, 2, 2, 3, 3)), "labels")
})

test_that("dbmem stops when vector names clash between sites", {
  g <- expand.grid(x = 0:3, y = 0:3)
  co <- data.frame(sampleId = paste0("p", 1:32), site = rep(c("1", "X1"), each = 16),
                   x_m = g$x * 10, y_m = g$y * 10)
  expect_error(dbmem(co), "clash.*'1'.*'X1'")
})

test_that("dbmem does not depend on grid rotation", {
  g <- gridSite()
  turned <- function(deg) {
    a <- deg * pi / 180
    transform(g, x_m = g$x_m * cos(a) - g$y_m * sin(a),
              y_m = g$x_m * sin(a) + g$y_m * cos(a))
  }
  e0 <- dbmem(turned(0))$eigen
  for (deg in c(17, 61)) {
    e <- dbmem(turned(deg))$eigen
    expect_equal(nrow(e), nrow(e0))
    expect_equal(e$eigenvalue, e0$eigenvalue, tolerance = 1e-8)
  }
})
