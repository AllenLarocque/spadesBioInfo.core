# crossFamilyRegistry / selectSubsets / validateSubsetPairs

test_that("registry has the four families and literal sources", {
  reg <- crossFamilyRegistry()
  expect_named(reg, c("assembly", "alpha", "response", "community"))
  expect_true(all(vapply(reg, function(f) f$kind == "compare" && is.function(f$compare), logical(1))))
  expect_named(reg$assembly$sources, c("nst", "snm", "fava", "icamp", "icampSignal"))
  expect_named(reg$alpha$sources, c("alpha", "phylo"))
  expect_named(reg$response$sources, c("coefficients", "glance"))
  expect_named(reg$community$sources, c("ordination", "rda", "da"))
  nst <- reg$assembly$sources$nst
  expect_equal(nst$module, "communityAssemblyNST"); expect_equal(nst$table, "nstResults")
  expect_equal(nst$keys, c("stream", "subset", "metric_space", "comparison", "group", "group2", "index"))
  expect_equal(nst$values, c("value", "boot_p"))
  expect_equal(reg$assembly$sources$icamp$values, c("importance", "ci_lower", "ci_upper"))
  expect_equal(reg$assembly$sources$icampSignal$keys, c("stream", "subset"))
  expect_equal(reg$response$sources$coefficients$keys[1:2], c("stream", "cohort"))
  expect_equal(reg$response$sources$glance$keys, c("stream", "cohort", "subset", "model_id"))
  expect_equal(reg$response$sources$glance$values, c("n_obs", "converged"))
  expect_false(reg$community$sources$da$unique)
  expect_equal(reg$community$sources$da$keys,
               c("stream", "subset", "engine", "model", "rank", "structure", "coef_type", "coef_name", "taxon"))
  expect_equal(reg$alpha$sources$alpha$values, character(0))
  expect_true("Shannon" %in% reg$alpha$sources$alpha$extra(c("Shannon", "zzz")))
  expect_false("zzz" %in% reg$alpha$sources$alpha$extra(c("Shannon", "zzz")))
})

rowsAB <- data.frame(amplicon = c("ampA", "ampA", "ampB"), subset = c("whole", "g1", "whole"))

test_that("selectSubsets shared and named", {
  expect_equal(selectSubsets(rowsAB, "shared", c("ampA", "ampB")), "whole")
  expect_equal(selectSubsets(rowsAB, "whole", c("ampA", "ampB")), "whole")
  expect_error(selectSubsets(rowsAB, c("whole", "g1"), c("ampA", "ampB")), "subset 'g1' missing in ampB")
  expect_equal(selectSubsets(rowsAB[0, ], "shared", c("ampA", "ampB")), character(0))
})

test_that("validateSubsetPairs label and stops", {
  av <- list(ampA = c("whole", "g1"), ampB = c("whole", "g2"))
  out <- validateSubsetPairs(list(c(ampB = "g2", ampA = "g1")), c("ampA", "ampB"), av)
  expect_equal(out$label, c("ampA:g1|ampB:g2", "ampA:g1|ampB:g2"))
  expect_equal(out$amplicon, c("ampA", "ampB"))
  expect_equal(out$subset, c("g1", "g2"))
  expect_error(validateSubsetPairs(list(c(ampA = "g1", ampB = "g1")), c("ampA", "ampB"), av),
               "subsetPairs: ampB:g1 not found")
  expect_error(validateSubsetPairs(list(c(ampA = "g1")), c("ampA", "ampB"), av), "subsetPairs")
})

test_that("named subsets are checked only against amplicons that have rows", {
  r <- data.frame(amplicon = "ampA", subset = c("whole", "g1"), stringsAsFactors = FALSE)
  ch <- .chooseSubsets("x", r, list(amplicons = c("ampA", "ampB"), subsets = "whole"))
  expect_equal(ch$selected, "whole")
  expect_error(.chooseSubsets("x", r, list(amplicons = c("ampA", "ampB"), subsets = "zzz")),
               "missing in ampA")
})

test_that("validateSubsetPairs names amplicon:subset for repeated or unknown amplicons", {
  av <- list(ampA = "g1", ampB = "g1")
  expect_error(validateSubsetPairs(list(c(ampA = "g1", ampA = "g2", ampB = "g1")),
                                   c("ampA", "ampB"), av), "subsetPairs: ampA:g2 not found")
  expect_error(validateSubsetPairs(list(c(ampA = "g1", ampB = "g1", ampC = "g9")),
                                   c("ampA", "ampB"), av), "subsetPairs: ampC:g9 not found")
})
