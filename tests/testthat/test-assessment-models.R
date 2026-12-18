mkd <- function(seed = 1) {
  set.seed(seed)
  g <- factor(rep(c("a", "b"), each = 30))
  logDepth <- rnorm(60, mean = ifelse(g == "a", 0, 2))
  data.frame(g = g, logDepth = logDepth, y = ifelse(g == "a", 0, 3) + rnorm(60, sd = 0.5))
}
test_that("group-confounded depth explains little after the group", {
  d <- mkd()
  expect_gt(summary(lm(y ~ logDepth, d))$r.squared, 0.3)
  r <- assessLm(d, "y", "logDepth", nuisance = "g")
  expect_lt(r$r2_partial, 0.05)
  full <- lm(y ~ g + logDepth, d); red <- lm(y ~ g, d)
  expect_equal(r$r2_partial, (sum(resid(red)^2) - sum(resid(full)^2)) / sum(resid(red)^2))
  expect_named(r, c("n", "df", "estimate", "conf_low", "conf_high", "r2_partial", "F",
                    "p_value", "note"))
})
test_that("tested group stops", {
  expect_error(assessLm(mkd(), "y", "g", group = "g"),
               "is the group role: layers 1 and 2 never test it")
})
test_that("unit nested in group", {
  set.seed(2)
  g <- factor(rep(c("a", "b"), each = 24)); unit <- factor(rep(1:8, each = 6))
  base <- data.frame(g = g, unit = unit)
  base$y <- ifelse(g == "a", 0, 2) + rnorm(48, sd = 1)
  expect_lt(assessLm(base, "y", "unit", "g")$F, 2)
  ue <- rnorm(8, sd = 3)
  base$y <- base$y + ue[as.integer(unit)]
  expect_gt(assessLm(base, "y", "unit", "g")$F, 5)
})
test_that("empty group level and single-level nuisance still fit; aliased noted", {
  d <- mkd(); d$g <- factor(d$g, levels = c("a", "b", "c"))
  expect_false(is.na(assessLm(d, "y", "logDepth", "g")$F))
  d$one <- "x"
  expect_false(is.na(assessLm(d, "y", "logDepth", c("g", "one"))$F))
  d$u <- d$g
  r <- assessLm(d, "y", "u", "g")
  expect_equal(r$note, "aliased with the nuisance terms"); expect_true(is.na(r$F))
})
test_that("assessPermanova matches adonis2 with strata and seed", {
  set.seed(3)
  n <- 40
  d <- data.frame(g = factor(rep(c("a", "b"), each = 20)), x = rnorm(n),
                  blk = factor(rep(1:4, 10)))
  m <- matrix(rnorm(n * 5), n); dd <- dist(m + d$x)
  r <- assessPermanova(dd, d, "x", "g", strata = "blk", permutations = 199, seed = 7)
  set.seed(7)
  ref <- vegan::adonis2(dd ~ g + x, data = d, by = "terms",
                        permutations = permute::how(nperm = 199, blocks = d$blk))
  expect_equal(r$r2, ref["x", "R2"]); expect_equal(r$F, ref["x", "F"])
  expect_equal(r$p_value, ref["x", "Pr(>F)"])
  s <- .Random.seed; assessPermanova(dd, d, "x", "g"); expect_identical(s, .Random.seed)
  d$u <- d$g
  rr <- assessPermanova(dd, d, "u", "g", permutations = 19)
  expect_equal(rr$note, "aliased with the nuisance terms")
  expect_error(assessPermanova(dd, d, "g", group = "g"), "is the group role")
})

test_that("droplevels matters: empty tested level and single-used-level nuisance", {
  d <- mkd()
  d$u <- factor(rep(c("p", "q"), 30), levels = c("p", "q", "empty"))
  r <- assessLm(d, "y", "u", "g")
  expect_equal(r$df, 1)                      # 2 used levels, not 3
  d$n1 <- factor("only", levels = c("only", "never"))
  expect_equal(assessLm(d, "y", "logDepth", c("g", "n1"))$df, 1)
  set.seed(1); dd <- dist(matrix(rnorm(60 * 3), 60))
  expect_equal(assessPermanova(dd, d, "u", "g", permutations = 9)$df, 1)
})
test_that("group guard: NA group, group as nuisance, interaction message", {
  d <- mkd()
  expect_no_error(assessLm(d, "y", "g", group = NA_character_))
  expect_no_error(assessLm(d, "y", "logDepth", nuisance = "g", group = "g"))
  expect_error(assessLm(d, "y", "g:logDepth", group = "g"), "not in data")
  expect_error(assessLm(d, "y", "I(logDepth^2)"), "plain column names")
})
test_that("NA rows are dropped and counted; strata checks", {
  d <- mkd(); d$y[1] <- NA; d$g[2] <- NA
  expect_equal(assessLm(d, "y", "logDepth", "g")$n, 58L)
  set.seed(4)
  e <- data.frame(g = factor(rep(c("a", "b"), each = 20)), x = rnorm(40),
                  blk = factor(rep(1:4, 10)))
  dd <- dist(matrix(rnorm(200), 40)); e$x[3] <- NA; e$blk[5] <- NA
  expect_equal(assessPermanova(dd, e, "x", "g", strata = "blk", permutations = 9)$n, 38L)
  expect_error(assessPermanova(dd, e, "x", "g", strata = "nope"), "not a column")
  expect_error(assessPermanova(dd, e, "blk", "g", strata = "blk"), "tested term")
})
