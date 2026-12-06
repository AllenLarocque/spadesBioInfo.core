lay <- function(...) modifyList(list(layout = "grid", ncol = 9, nrow = 9, spacing_m = 10,
  spacing_y_m = NA, edge_w_m = 10, edge_e_m = 10, edge_n_m = 10, edge_s_m = 10,
  numbering = "snake", start_corner = "top-left", bearing_cols_deg = 90, bearing_rows_deg = 180,
  bearing_ref = "true", declination_deg = 0, missing_points = "", centre_point = 41,
  centre_labels = "PC"), list(...))
xy <- function(l, p) unname(as.matrix(gridCoordinates(l, p)[, c("x_m", "y_m")]))
tol <- 1e-9

test_that("snake 9x9 coordinates", {
  expect_equal(xy(lay(), c(1, 9, 10, 41, 81)),
    rbind(c(-40, 40), c(40, 40), c(40, 30), c(0, 0), c(40, -40)), tolerance = tol)
})

test_that("rowwise numbering", {
  expect_equal(xy(lay(numbering = "rowwise"), 10), rbind(c(-40, 30)), tolerance = tol)
})

test_that("start corner", {
  expect_equal(xy(lay(start_corner = "top-right"), 1), rbind(c(40, 40)), tolerance = tol)
  expect_equal(xy(lay(start_corner = "bottom-left"), 1), rbind(c(-40, -40)), tolerance = tol)
})

test_that("12x6 grid", {
  l <- lay(ncol = 12, nrow = 6, centre_point = NA, centre_labels = "")
  expect_equal(xy(l, c(12, 13)), rbind(c(55, 25), c(55, 15)), tolerance = tol)
})

test_that("uneven edges 7x13", {
  l <- lay(ncol = 7, nrow = 13, spacing_m = 8, edge_w_m = 4, edge_e_m = 8, edge_n_m = 6,
           edge_s_m = 8, centre_point = 46)
  expect_equal(xy(l, c(1, 46)), rbind(c(-26, 49), c(-2, 1)), tolerance = tol)
})

test_that("bearings", {
  expect_equal(xy(lay(bearing_cols_deg = 0, bearing_rows_deg = 90), 1),
    rbind(c(-40, -40)), tolerance = tol)
  mag <- lay(bearing_ref = "magnetic", declination_deg = 15, bearing_cols_deg = 75,
             bearing_rows_deg = 165)
  expect_equal(xy(mag, c(1, 30, 81)), xy(lay(), c(1, 30, 81)), tolerance = tol)
})

test_that("skewed bearings keep spacing along each axis", {
  p <- xy(lay(bearing_rows_deg = 170), c(1, 73, 9))
  expect_equal(sqrt(sum((p[1, ] - p[2, ])^2)), 80, tolerance = tol)
  expect_equal(sqrt(sum((p[1, ] - p[3, ])^2)), 80, tolerance = tol)
})

test_that("labels and text points", {
  expect_equal(gridCoordinates(lay(), c(" 7", "PC"))$grid_point, c(7L, 41L))
})

test_that("invalid points stop", {
  expect_error(gridCoordinates(lay(), 82), "outside")
  expect_error(gridCoordinates(lay(missing_points = "59;60"), 59), "missing")
  expect_error(gridCoordinates(lay(centre_point = NA), "PC"), "centre")
  expect_error(gridCoordinates(lay(), "73_1"), "73_1")
  expect_error(gridCoordinates(lay(numbering = "spiral"), 1), "spiral")
  expect_error(gridCoordinates(lay(start_corner = "middle"), 1), "middle")
  expect_error(gridCoordinates(lay(bearing_ref = "grid"), 1), "grid")
})

test_that("withinSiteDistances", {
  co <- data.frame(sampleId = c("a1", "a2", "a3", "b1"), site = c("a", "a", "a", "b"),
                   x_m = c(0, 3, 0, 7), y_m = c(0, 4, 10, 7))
  d <- withinSiteDistances(co)
  expect_equal(nrow(d), 3)
  # distances are rounded to 1e-6 m
  expect_equal(d$distance, c(5, 10, round(sqrt(45), 6)), tolerance = tol)
  expect_equal(d$idA, c("a1", "a1", "a2"))
  expect_equal(d$idB, c("a2", "a3", "a3"))
  expect_false("b" %in% d$site)
  same <- data.frame(sampleId = c("s1", "s2"), site = "a", x_m = 1, y_m = 1)
  d0 <- withinSiteDistances(same)
  expect_equal(nrow(d0), 1)
  expect_equal(d0$distance, 0)
})

test_that("jaccard is presence-absence", {
  m <- matrix(c(5, 0, 1, 1, 1, 0), nrow = 3, dimnames = list(paste0("t", 1:3), c("s1", "s2")))
  ps <- phyloseq::phyloseq(phyloseq::otu_table(m, taxa_are_rows = TRUE))
  expect_equal(as.numeric(computeDissimilarity(ps, "jaccard")), 2 / 3, tolerance = tol)
})

test_that("unifrac needs a tree", {
  m <- matrix(c(5, 0, 1, 2, 1, 1, 0, 4, 3, 0, 2, 2), nrow = 4,
              dimnames = list(paste0("t", 1:4), paste0("s", 1:3)))
  ps0 <- phyloseq::phyloseq(phyloseq::otu_table(m, taxa_are_rows = TRUE))
  expect_error(computeDissimilarity(ps0, "unifrac"), "phy_tree")
  set.seed(1)
  tr <- ape::rtree(4, tip.label = paste0("t", 1:4))
  ps <- phyloseq::merge_phyloseq(ps0, phyloseq::phy_tree(tr))
  d <- computeDissimilarity(ps, "unifrac")
  expect_s3_class(d, "dist")
  expect_equal(attr(d, "Size"), 3)
})

test_that("missing layout fields stop naming the field", {
  expect_error(gridCoordinates(lay(bearing_ref = "magnetic", declination_deg = NA), 1),
               "declination_deg")
  expect_error(gridCoordinates(lay(ncol = NA), 1), "ncol")
  expect_error(gridCoordinates(lay(nrow = 2.5), 1), "nrow")
  expect_error(gridCoordinates(lay(edge_e_m = NA), 1), "edge_e_m")
  # true bearings do not need a declination; spacing_y_m NA is legal
  expect_no_error(gridCoordinates(lay(declination_deg = NA), 1))
})

# A 9 x 9 grid at 10 m turned to `bearing`; coordinates carry ~1e-15 m noise.
rotatedSite <- function(bearing, site) {
  g <- gridCoordinates(lay(bearing_cols_deg = bearing, bearing_rows_deg = bearing + 90), 1:81)
  data.frame(sampleId = paste0(site, "_", g$grid_point), site = site,
             x_m = g$x_m, y_m = g$y_m, stringsAsFactors = FALSE)
}

test_that("rotated grids give exact nominal distances", {
  pr <- withinSiteDistances(rotatedSite(37, "a"))
  near <- pr$distance[abs(pr$distance - 10) < 1e-6]
  expect_length(near, 144)
  expect_true(all(near == 10))
})

test_that("shared distance classes over rotated sites start at the spacing", {
  co <- rbind(rotatedSite(37, "a"), rotatedSite(127, "b"), rotatedSite(200, "c"))
  cl <- spatialDistanceClasses(withinSiteDistances(co), shared = TRUE)
  expect_identical(cl$lower, 10)
  expect_length(cl$sites_excluded, 0)
})
