# compareCommunity

ordRow <- function(a, method, distance = "bray", s = "whole", F = 2) data.frame(
  amplicon = a, subset = s, method = method, distance = distance, permanova_F = F,
  permanova_R2 = 0.1, permanova_p = 0.01, betadisper_F = 1, betadisper_p = 0.5,
  stringsAsFactors = FALSE)
daRow <- function(a, taxon, q, err = NA_character_, N = 10L, s = "whole", rank = "Genus") data.frame(
  amplicon = a, subset = s, engine = "maaslin", model = "m1", rank = rank, structure = "st",
  coef_type = "fixed", coef_name = "trt", taxon = taxon, qval = q, N = N, error = err,
  stringsAsFactors = FALSE)
prC <- function(...) modifyList(list(amplicons = c("ampA", "ampB"), subsets = "shared",
                                     daQThreshold = c(ampA = 0.05, ampB = 0.05)), list(...))
getC <- function(rows, p = prC()) compareCommunity(rows, NULL, p)$tables$communityAcross

test_that("permanova counted once per distance with sorted method label", {
  o <- rbind(ordRow("ampA", "pcoa", F = 2), ordRow("ampA", "nmds", F = 3),
             ordRow("ampB", "pcoa"), ordRow("ampB", "nmds"))
  a <- getC(list(ordination = o))
  b <- getC(list(ordination = o[rev(seq_len(nrow(o))), ]))
  pa <- a[a$analysis == "permanova" & a$amplicon == "ampA", ]
  expect_equal(nrow(pa), 3L); expect_equal(unique(pa$method), "nmds,pcoa")
  expect_equal(pa$value[pa$statistic == "F"], 3)
  expect_equal(sum(a$analysis == "betadisper"), 4L)
  key <- function(d) { d <- d[order(d$amplicon, d$analysis, d$statistic), ]; rownames(d) <- NULL; d }
  expect_equal(key(a), key(b))
  expect_true(all(is.na(a$term_or_rank)))
})

test_that("rda rows", {
  r <- data.frame(amplicon = c("ampA", "ampB"), subset = "whole", method = "rda",
                  transform_or_distance = "hellinger", r2 = 0.3, adj_r2 = 0.2,
                  overall_p_restricted = 0.04, stringsAsFactors = FALSE)
  d <- getC(list(rda = r))
  expect_equal(nrow(d), 6L); expect_setequal(d$statistic, c("r2", "adj_r2", "p"))
  expect_equal(unique(d$distance), "hellinger")
})

hitsOf <- function(d, a = "ampA") d$value[d$analysis == "da_hits" & d$amplicon == a][
  order(d$statistic[d$analysis == "da_hits" & d$amplicon == a])]

test_that("DA hits count distinct taxa", {
  da <- rbind(daRow("ampA", c("t1", "t1", "t2", "t3"), c(0.01, 0.02, 0.5, 0.04)),
              daRow("ampB", "t1", 0.9))
  d <- getC(list(da = da))
  expect_equal(hitsOf(d), c(2, 3))  # hits, tested
  expect_equal(unique(d$n[d$analysis == "da_hits"]), 10L)
  expect_equal(unique(d$term_or_rank[d$analysis == "da_hits" & d$amplicon == "ampA"]), "Genus")
  expect_equal(unique(d$method[d$analysis == "da_hits"])[1], "maaslin/m1/st/fixed/trt")
})

test_that("error rows excluded with error NA meaning fine", {
  da <- rbind(daRow("ampA", c("t1", "t2", "t3"), c(0.01, 0.01, 0.01), c(NA, "", "boom")),
              daRow("ampB", "t1", 0.9))
  expect_equal(hitsOf(getC(list(da = da))), c(2, 2))
})

test_that("all-error stratum gives tested 0 hits 0", {
  da <- rbind(daRow("ampA", c("t1", "t2"), 0.01, "boom"), daRow("ampB", "t1", 0.9))
  expect_equal(hitsOf(getC(list(da = da))), c(0, 0))
})

test_that("all-NA q stratum gives tested 0 hits 0", {
  da <- rbind(daRow("ampA", c("t1", "t2"), NA_real_), daRow("ampB", "t1", 0.9))
  expect_equal(hitsOf(getC(list(da = da))), c(0, 0))
})

test_that("absent stratum has no rows", {
  da <- rbind(daRow("ampA", "t1", 0.01), daRow("ampB", "t1", 0.9),
              daRow("ampA", "t1", 0.01, rank = "Family"))
  d <- getC(list(da = da))
  expect_equal(sum(d$amplicon == "ampB" & d$term_or_rank == "Family", na.rm = TRUE), 0L)
  expect_equal(sum(d$amplicon == "ampA" & d$term_or_rank == "Family", na.rm = TRUE), 2L)
})

test_that("per-amplicon threshold", {
  da <- rbind(daRow("ampA", "t1", 0.07), daRow("ampB", "t1", 0.07))
  d <- getC(list(da = da), prC(daQThreshold = c(ampA = 0.05, ampB = 0.1)))
  expect_equal(hitsOf(d, "ampA"), c(0, 1)); expect_equal(hitsOf(d, "ampB"), c(1, 1))
})

test_that("NA threshold gives coverage note", {
  da <- rbind(daRow("ampA", "t1", 0.01), daRow("ampB", "t1", 0.01))
  out <- compareCommunity(list(da = da), NULL, prC(daQThreshold = c(ampA = NA_real_, ampB = 0.05)))
  expect_equal(sum(out$tables$communityAcross$amplicon == "ampA"), 0L)
  expect_true("no qCutoff recorded" %in% out$coverage$detail)
  expect_equal(out$coverage$status[out$coverage$detail %in% "no qCutoff recorded"], "present")
  expect_equal(out$coverage$amplicon[out$coverage$detail == "no qCutoff recorded"], "ampA")
})

test_that("threshold missing for an amplicon gives the note without error", {
  da <- rbind(daRow("ampA", "t1", 0.01), daRow("ampB", "t1", 0.01))
  out <- compareCommunity(list(da = da), NULL, prC(daQThreshold = c(ampA = 0.05)))
  expect_equal(out$coverage$amplicon[out$coverage$detail %in% "no qCutoff recorded"], "ampB")
  expect_equal(sum(out$tables$communityAcross$amplicon == "ampB"), 0L)
})
