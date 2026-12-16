# compareResponse / flagNumericallyIdentical

mkCoef <- function(amp, est = c(1, 2), se = c(0.1, 0.2), formula = "y ~ x", n = 20L, sub = "whole") {
  list(coef = data.frame(amplicon = amp, subset = sub, response = "r1", structure = "s1",
                         term = c("(Intercept)", "x"), estimate = est, std_error = se,
                         conf_low = est - 1, conf_high = est + 1, p_value = 0.5, model_id = "m1",
                         formula = formula, family = "gaussian", sample_source = "ss",
                         stringsAsFactors = FALSE),
       glance = data.frame(amplicon = amp, subset = sub, model_id = "m1", n_obs = n, converged = TRUE,
                           stringsAsFactors = FALSE))
}
two <- function(a, b) list(coefficients = rbind(a$coef, b$coef), glance = rbind(a$glance, b$glance))
prm <- function() list(amplicons = c("ampA", "ampB"), subsets = "shared")

test_that("identical metadata response flagged in both", {
  r <- two(mkCoef("ampA"), mkCoef("ampB"))
  d <- compareResponse(r, NULL, prm())$tables$responseEffectsAcross
  expect_equal(nrow(d), 4L); expect_true(all(d$numerically_identical)); expect_true(all(d$selected))
  expect_equal(names(d), c("stream", "subset", "selected", "response", "structure", "term", "amplicon", "estimate",
                           "conf_low", "conf_high", "p_value", "converged", "n_obs", "numerically_identical"))
})

test_that("1e-6 relative difference not flagged", {
  r <- two(mkCoef("ampA"), mkCoef("ampB", est = c(1, 2) * (1 + 1e-6)))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("estimates 1e-12 and 2e-12 not flagged", {
  r <- two(mkCoef("ampA", est = c(1e-12, 2)), mkCoef("ampB", est = c(2e-12, 2)))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("both zero flagged", {
  r <- two(mkCoef("ampA", est = c(0, 2), se = c(0, 0.2)), mkCoef("ampB", est = c(0, 2), se = c(0, 0.2)))
  expect_true(all(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("different n_obs, formula or std_error not flagged", {
  r <- two(mkCoef("ampA"), mkCoef("ampB", n = 21L))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
  r <- two(mkCoef("ampA"), mkCoef("ampB", formula = "y ~ z"))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
  r <- two(mkCoef("ampA"), mkCoef("ampB", se = c(0.1, 0.3)))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("a stratum in one amplicon only is FALSE", {
  a <- mkCoef("ampA"); b <- mkCoef("ampB"); b2 <- mkCoef("ampB", sub = "g1")
  r <- list(coefficients = rbind(a$coef, b$coef, b2$coef), glance = rbind(a$glance, b$glance, b2$glance))
  f <- flagNumericallyIdentical(r$coefficients, r$glance)
  expect_equal(f, r$coefficients$subset == "whole")
})

test_that("converged and n_obs from glance; empty is typed", {
  r <- two(mkCoef("ampA", n = 20L), mkCoef("ampB", n = 30L))
  d <- compareResponse(r, NULL, prm())$tables$responseEffectsAcross
  expect_equal(d$n_obs[d$amplicon == "ampB"], c(30L, 30L)); expect_true(all(d$converged))
  e <- compareResponse(list(), NULL, prm())$tables$responseEffectsAcross
  expect_equal(nrow(e), 0L)
  expect_equal(unname(vapply(e, class, "")),
               c("character", "character", "logical", "character", "character", "character", "character",
                 "numeric", "numeric", "numeric", "numeric", "logical", "integer", "logical"))
})

test_that("different family or sample_source not flagged", {
  a <- mkCoef("ampA"); b <- mkCoef("ampB"); b$coef$family <- "poisson"
  r <- two(a, b)
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
  b <- mkCoef("ampB"); b$coef$sample_source <- "other"
  r <- two(a, b)
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("terms match by name under shuffled order; differing term sets not flagged", {
  a <- mkCoef("ampA"); b <- mkCoef("ampB")
  b$coef <- b$coef[2:1, ]
  r <- two(a, b)
  expect_true(all(flagNumericallyIdentical(r$coefficients, r$glance)))
  b <- mkCoef("ampB"); b$coef$term[2] <- "z"
  r <- two(a, b)
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
})

test_that("non-shared subset is selected = FALSE", {
  a <- mkCoef("ampA"); a2 <- mkCoef("ampA", sub = "g1"); b <- mkCoef("ampB")
  r <- list(coefficients = rbind(a$coef, a2$coef, b$coef), glance = rbind(a$glance, a2$glance, b$glance))
  d <- compareResponse(r, NULL, prm())$tables$responseEffectsAcross
  expect_false(any(d$selected[d$subset == "g1"]))
  expect_true(all(d$selected[d$subset == "whole"]))
})

test_that("a coefficient with no glance row is not flagged", {
  r <- two(mkCoef("ampA"), mkCoef("ampB"))
  r$glance <- r$glance[r$glance$amplicon == "ampA", ]
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance)))
  d <- compareResponse(r, NULL, prm())$tables$responseEffectsAcross
  expect_true(all(is.na(d$n_obs[d$amplicon == "ampB"])))
})

test_that("a stratum missing from a listed amplicon is not flagged identical", {
  r <- two(mkCoef("ampA"), mkCoef("ampB"))
  expect_true(all(flagNumericallyIdentical(r$coefficients, r$glance)))
  expect_false(any(flagNumericallyIdentical(r$coefficients, r$glance,
                                            amplicons = c("ampA", "ampB", "ampC"))))
  d <- compareResponse(r, NULL, list(amplicons = c("ampA", "ampB", "ampC"), subsets = "shared"))
  expect_false(any(d$tables$responseEffectsAcross$numerically_identical))
})
