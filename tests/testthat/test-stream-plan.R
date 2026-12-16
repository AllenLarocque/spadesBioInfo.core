depths <- data.frame(label = c("base", "keep95", "keep85", "keep75"), depth = c(2000, 3400, 9500, NA))

test_that("auto plan expands depths and check draws, and keeps only modules in the run", {
  p <- resolveStreamPlan("auto", c("calcAlphaDiversity", "communityAssemblyNST", "filterFeatures"), depths, 2L)
  expect_identical(p$calcAlphaDiversity,
                   c("analyticRarefaction@base", "analyticRarefaction@keep95", "analyticRarefaction@keep85", "rawDepth",
                     "asymptotic", "coverageRarefaction"))
  expect_identical(p$communityAssemblyNST,
                   c("singleRarefaction@base", "singleRarefaction@base-r1", "singleRarefaction@base-r2"))
  expect_named(p, c("calcAlphaDiversity", "communityAssemblyNST"))
  expect_identical(resolveStreamPlan("auto", "communityAssemblyNST", depths, 0L)$communityAssemblyNST,
                   "singleRarefaction@base")
})

test_that("a stream that does not meet its module's needs stops, naming module and label", {
  expect_error(resolveStreamPlan(list(communityAssemblySNM = "relative"), "communityAssemblySNM", depths),
               "communityAssemblySNM.*relative.*(draws|integerCounts)")
  expect_error(resolveStreamPlan(list(differentialAbundance = "analyticRarefaction@base"),
                                 "differentialAbundance", depths),
               "differentialAbundance.*analyticRarefaction@base.*table")
})

test_that("depth labels are checked", {
  expect_error(resolveStreamPlan(list(constrainedOrdination = "repeatedRarefaction@keep50"),
                                 "constrainedOrdination", depths),
               "keep50.*base, keep95, keep85")
  expect_message(resolveStreamPlan(list(constrainedOrdination = c("repeatedRarefaction@base", "repeatedRarefaction@keep75")),
                                   "constrainedOrdination", depths), "keep75")
  expect_error(resolveStreamPlan(list(constrainedOrdination = "repeatedRarefaction@keep75"),
                                 "constrainedOrdination", depths), "constrainedOrdination.*no stream")
  expect_error(resolveStreamPlan(list(constrainedOrdination = "repeatedRarefaction"), "constrainedOrdination", depths),
               "constrainedOrdination.*repeatedRarefaction.*@<depth>")
  expect_error(resolveStreamPlan(list(constrainedOrdination = "relative@base"), "constrainedOrdination", depths),
               "constrainedOrdination.*relative@base.*no depth")
})

test_that("unknown methods, duplicates and unlisted modules", {
  expect_error(resolveStreamPlan(list(constrainedOrdination = "bogus@base"), "constrainedOrdination", depths),
               "constrainedOrdination.*bogus@base.*unknown method")
  expect_error(resolveStreamPlan(list(constrainedOrdination = c("relative", "relative")), "constrainedOrdination", depths),
               "constrainedOrdination.*relative.*twice")
  expect_message(resolveStreamPlan(list(myModule = "raw"), "myModule", depths), "myModule.*not checked")
})

test_that("an override replaces one module's entry; the rest keep their defaults", {
  p <- resolveStreamPlan(list(constrainedOrdination = c("repeatedRarefaction@base", "clr")),
                         c("constrainedOrdination", "spatialStructure"), depths)
  expect_identical(p$constrainedOrdination, c("repeatedRarefaction@base", "clr"))
  expect_identical(p$spatialStructure, c("repeatedRarefaction@base", "relative"))
  expect_identical(leadStream(p, "constrainedOrdination"), "repeatedRarefaction@base")
})

test_that("every default label meets its module's needs; the depth covariate is named", {
  p <- resolveStreamPlan("auto", names(defaultStreamPlan()), depths, 1L)
  expect_setequal(names(p), names(defaultStreamPlan()))
  expect_setequal(names(streamNeeds()), names(defaultStreamPlan()))
  expect_identical(depthCovariate(), "logRawDepth")
})

test_that("single-draw methods run at the base depth only, and only singleRarefaction has check draws", {
  depths <- data.frame(label = c("base", "keep95"), depth = c(2000, 3400))
  one <- function(module, label) resolveStreamPlan(setNames(list(label), module), module, depths)
  expect_identical(one("communityAssemblyNST", "singleRarefaction@base-r1")$communityAssemblyNST,
                   "singleRarefaction@base-r1")
  expect_error(one("communityAssemblyNST", "singleRarefaction@keep95"), "keep95.*base depth only")
  expect_error(one("constrainedOrdination", "presence@keep95"), "keep95.*base depth only")
  expect_error(one("calcAlphaDiversity", "analyticRarefaction@base-r1"), "only 'singleRarefaction'")
})

test_that("the lead stream is the first that is not exploratory", {
  p <- list(m = c("asymptotic", "analyticRarefaction@base", "rawDepth"), x = c("coverageRarefaction", "asymptotic"))
  expect_identical(leadStream(p, "m"), "analyticRarefaction@base")
  expect_identical(leadStream(p, "x"), "coverageRarefaction")   # all exploratory: the first
  expect_error(leadStream(p, "noSuchModule"), "noSuchModule")
})

test_that("an entry that names no stream stops without blaming the depths alone", {
  expect_error(resolveStreamPlan(list(communityAssemblyNST = "singleRarefaction@base-r*"), "communityAssemblyNST",
                                 depths, drawChecks = 0L), "communityAssemblyNST.*no stream left.*drawChecks")
  expect_error(resolveStreamPlan(list(communityAssemblyNST = NULL), "communityAssemblyNST", depths),
               "communityAssemblyNST.*no stream left.*labels")
})
