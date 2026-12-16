# Cross-amplicon comparison by stream: a stream is compared only with the same stream label.

ampAB <- list(amplicons = c("ampA", "ampB"), subsets = "shared")
shared2 <- c("relative", "repeatedRarefaction@base")

# One table per amplicon and stream from `one(amplicon, stream)`.
byStream <- function(streams, one) do.call(rbind, lapply(names(streams), function(a)
  do.call(rbind, lapply(streams[[a]], function(s) cbind(stream = s, one(a, s))))))

test_that("selectStreams: labels of every amplicon, no check draws, in the first amplicon's order", {
  r <- data.frame(amplicon = c("ampA", "ampA", "ampA", "ampA", "ampB", "ampB", "ampB"),
                  stream = c("relative", "clr", "singleRarefaction@base-r1", "a@base",
                             "a@base", "relative", "singleRarefaction@base-r1"))
  expect_identical(selectStreams(r, c("ampA", "ampB")), c("relative", "a@base"))
  expect_identical(selectStreams(r[0, ], c("ampA", "ampB")), character())
})

test_that("selectStreams treats NA, or no stream column, as one shared label", {
  r <- data.frame(amplicon = c("ampA", "ampB", "ampB"), stream = c(NA, NA, "relative"))
  expect_identical(selectStreams(r, c("ampA", "ampB")), NA_character_)
  expect_identical(selectStreams(r["amplicon"], c("ampA", "ampB")), NA_character_)
  expect_identical(selectStreams(r[c(1, 3), ], c("ampA", "ampB")), character())
})

# ---- reading -------------------------------------------------------------------------------------

respTab <- function(...) data.frame(subset = "whole", response = "r1", structure = "s1", term = "x",
  estimate = 1, std_error = 1, conf_low = 0, conf_high = 2, p_value = 0.5, model_id = "m1",
  formula = "f", family = "g", sample_source = "ss", ..., stringsAsFactors = FALSE)
readCoef <- function(tab, env = parent.frame()) {
  f <- c(x = makeCrossRun(file.path(withr::local_tempdir(.local_envir = env), "x"), "x",
                          list(fitResponseModels = list(coefficients = tab))))
  readRunTables(f, crossFamilyRegistry()$response$sources["coefficients"], "response",
                list(x = readRunInfo(f[["x"]])))
}

test_that("a table without stream and cohort is read as stream NA, cohort all", {
  x <- readCoef(respTab())
  expect_identical(x$coverage$status, "present")
  expect_identical(names(x$rows$coefficients)[1:2], c("amplicon", "stream"))
  expect_identical(x$rows$coefficients$stream, NA_character_)
  expect_identical(x$rows$coefficients$cohort, "all")
})

test_that("stream and cohort are keys", {
  four <- respTab(stream = c("a@base", "a@base", "b", NA), cohort = c("all", "fixed", "all", NA))
  expect_identical(readCoef(four)$coverage$status, "present")
  r <- readCoef(four[c(1, 1), ])
  expect_identical(r$coverage$status, "schema_mismatch")
  expect_match(r$coverage$detail, "a@base/all/whole/r1", fixed = TRUE)
  expect_identical(readCoef(four[c(4, 4), ])$coverage$status, "schema_mismatch")
  expect_identical(readCoef(respTab()[c(1, 1), ])$coverage$detail, "duplicate key: whole/r1/s1/x")
})

# ---- comparing -----------------------------------------------------------------------------------

favaRow <- function(a, s) data.frame(amplicon = a, subset = "whole", comparison = "group",
                                     group = "g1", group2 = NA_character_, fava = 0.5, boot_p = NA_real_)
ordRowS <- function(a, s) data.frame(amplicon = a, subset = "whole", method = "pcoa", distance = "bray",
  permanova_F = 2, permanova_R2 = 0.1, permanova_p = 0.01, betadisper_F = 1, betadisper_p = 0.5)

test_that("only the shared streams are compared, and every table leads with stream", {
  o <- byStream(list(ampA = c(shared2, "clr"), ampB = rev(shared2)), ordRowS)
  out <- compareCommunity(list(ordination = o), NULL, ampAB)
  d <- out$tables$communityAcross
  expect_identical(names(d)[1], "stream")
  expect_identical(unique(d$stream), shared2)
  expect_equal(nrow(d), 2L * 2L * 5L)
  expect_true(all(d$selected))
  # the stream left out is on record
  expect_equal(nrow(out$coverage), 1L)
  expect_identical(out$coverage$status, "present"); expect_true(is.na(out$coverage$amplicon))
  expect_identical(out$coverage$table, "unconstrainedOrdinationComparison")
  expect_identical(out$coverage$detail, "not compared: ampA: clr")
})

test_that("check draws are never compared", {
  x <- byStream(list(ampA = paste0("singleRarefaction@base", c("", "-r1")),
                     ampB = paste0("singleRarefaction@base", c("", "-r1"))), favaRow)
  x <- x[!(x$amplicon == "ampB" & x$stream == "singleRarefaction@base-r1"), ]
  out <- compareAssembly(list(fava = x), NULL, ampAB)
  expect_identical(out$tables$assemblyAcross$stream, rep("singleRarefaction@base", 2))
  expect_equal(nrow(out$coverage), 0L)
})

test_that("streams are matched per source", {
  snm <- byStream(list(ampA = "repeatedRarefaction@base", ampB = "repeatedRarefaction@base"),
    function(a, s) data.frame(amplicon = a, subset = "whole", source = "all", metric = "m",
                              comparison = "group", group = "g1", group2 = NA_character_, value = 1,
                              boot_p = NA_real_))
  out <- compareAssembly(list(snm = snm, fava = byStream(list(ampA = "raw", ampB = "relative"), favaRow)),
                         NULL, ampAB)
  expect_identical(unique(out$tables$assemblyAcross$engine), "snm")
  cv <- out$coverage
  expect_identical(cv$status, "no_shared_stream")
  expect_identical(cv$module, "communityAssemblyFAVA"); expect_identical(cv$table, "favaResults")
  expect_true(is.na(cv$amplicon))
  expect_identical(cv$detail, "ampA: raw; ampB: relative")
})

test_that("one run with and one without streams share none", {
  out <- compareAssembly(list(fava = byStream(list(ampA = NA_character_, ampB = "raw"), favaRow)),
                         NULL, ampAB)
  expect_identical(out$coverage$status, "no_shared_stream")
  expect_identical(out$coverage$detail, "ampA: no label; ampB: raw")
  expect_equal(nrow(out$tables$assemblyAcross), 0L)
  expect_identical(names(out$tables$assemblyAcross), names(compareAssembly(list(), NULL, ampAB)$tables$assemblyAcross))
})

test_that("a source only one run has keeps its rows", {
  # ampB has the family (icamp) but no FAVA table
  ic <- byStream(list(ampA = "singleRarefaction@base", ampB = "singleRarefaction@base"), function(a, s)
    data.frame(amplicon = a, subset = "whole", group = "g1", group2 = "g1", process = "drift",
               importance = 0.3, ci_lower = 0.2, ci_upper = 0.4))
  out <- compareAssembly(list(icamp = ic, fava = byStream(list(ampA = "raw"), favaRow)), NULL, ampAB)
  d <- out$tables$assemblyAcross
  expect_identical(d$amplicon[d$engine == "fava"], "ampA")
  expect_true(all(d$selected))
  expect_equal(nrow(out$coverage), 0L)
})

test_that("the iCAMP signal joins within a stream", {
  st <- list(ampA = c("u", "v"), ampB = c("u", "v"))
  ic <- byStream(st, function(a, s) data.frame(amplicon = a, subset = "whole", group = "g1",
    group2 = "g1", process = "drift", importance = 0.3, ci_lower = 0.2, ci_upper = 0.4))
  sg <- byStream(st, function(a, s) data.frame(amplicon = a, subset = "whole", fallback = FALSE,
    n_bins = 5L, ra_sig_adj = if (s == "u") 0.1 else 0.9, mean_r = 0, r_cumulative_ds = 0,
    p_cumulative_ds = 0, n_samples = if (s == "u") 10L else 20L))
  d <- compareAssembly(list(icamp = ic, icampSignal = sg), NULL, ampAB)$tables$assemblyAcross
  expect_identical(d$stream, rep(c("u", "v"), each = 2))
  expect_equal(d$signal_ra_sig_adj, c(0.1, 0.1, 0.9, 0.9)); expect_identical(d$n, c(10L, 10L, 20L, 20L))
})

test_that("DA hits are counted within a stream; a missing cutoff is recorded once per run", {
  da <- byStream(list(ampA = c("rawDepth", "s@base"), ampB = c("rawDepth", "s@base")), function(a, s)
    data.frame(amplicon = a, subset = "whole", engine = "e", model = "m", rank = "Genus",
               structure = "st", coef_type = "abundance", coef_name = "x", taxon = c("t1", "t2"),
               qval = if (s == "rawDepth") c(0.01, 0.5) else c(0.5, 0.01),
               N = if (s == "rawDepth") 12L else 10L, error = NA_character_))
  out <- compareCommunity(list(da = da), NULL, c(ampAB, list(daQThreshold = c(ampA = 0.05))))
  d <- out$tables$communityAcross
  expect_identical(d$stream, rep(c("rawDepth", "s@base"), each = 2))
  expect_equal(d$value[d$statistic == "hits"], c(1, 1)); expect_identical(d$n, c(12L, 12L, 10L, 10L))
  expect_equal(sum(out$coverage$detail %in% "no qCutoff recorded"), 1L)
})

test_that("subsets are chosen within a stream", {
  x <- byStream(list(ampA = c("u", "v"), ampB = c("u", "v")), favaRow)
  g <- x[!(x$amplicon == "ampB" & x$stream == "v"), ]; g$subset <- "g1"
  x <- rbind(x, g)
  sel <- function(p) { d <- compareAssembly(list(fava = x), NULL, p)$tables$assemblyAcross
    unique(d[d$selected, c("stream", "subset")]) }
  expect_setequal(do.call(paste, sel(ampAB)), c("u whole", "u g1", "v whole"))
  # a named subset must be in every run, but need not be in every stream
  expect_setequal(do.call(paste, sel(utils::modifyList(ampAB, list(subsets = "g1")))), "u g1")
  out <- compareAssembly(list(fava = x), NULL, utils::modifyList(ampAB, list(subsets = "g1")))
  expect_identical(out$coverage$status, "no_shared_subset")
  expect_match(out$coverage$detail, "^stream v - ampA: g1,whole; ampB: whole$")
  expect_error(compareAssembly(list(fava = x), NULL, utils::modifyList(ampAB, list(subsets = "zzz"))),
               "subset 'zzz' missing in ampA")
})

# ---- alpha ---------------------------------------------------------------------------------------

ids8 <- paste0("s", 1:8)
alphaDesign <- data.frame(id = ids8, group = rep(c("g1", "g2"), each = 4))
prAl <- c(ampAB, list(alphaIds = ids8, design = alphaDesign, hillSize = c(ampA = 100, ampB = 200)))

test_that("alpha pairs a stream with itself, on that stream's shared samples", {
  base <- "analyticRarefaction@base"; deep <- "analyticRarefaction@keep85"
  one <- function(a, s) {
    i <- if (s == deep) (if (a == "ampA") 1:7 else 2:8) else 1:8
    up <- a == "ampA" || s == base   # rho is 1 at base and -1 at the deeper depth
    data.frame(amplicon = a, sampleId = ids8[i], subset = "whole", hill_q1 = if (up) i else -i)
  }
  al <- byStream(list(ampA = c(base, deep, "asymptotic"), ampB = c(base, deep)), one)
  ph <- byStream(list(ampA = "rawDepth", ampB = "rawDepth"), function(a, s)
    data.frame(amplicon = a, sampleId = ids8, subset = "whole", faith_pd = 1:8))
  out <- compareAlpha(list(alpha = al, phylo = ph), NULL, prAl)
  d <- out$tables$alphaAcross; co <- out$tables$alphaAcrossCorrelation
  expect_identical(names(d)[1], "stream"); expect_identical(names(co)[1], "stream")
  expect_identical(unique(d$stream), c(base, deep, "rawDepth"))
  p <- co[co$scope == "pooled", ]
  expect_identical(p$stream, c(base, deep, "rawDepth"))
  expect_equal(p$rho, c(1, -1, 1)); expect_identical(p$n, c(8L, 6L, 8L))
  expect_setequal(d$id[d$stream == deep], ids8[2:7])
  expect_identical(out$coverage$detail, "not compared: ampA: asymptotic")
  # the run's one Hill size is its base depth, so it says nothing about another stream
  expect_setequal(d$hill_size[d$stream == base], c(100, 200))
  expect_true(all(is.na(d$hill_size[d$stream != base])))
})

test_that("phylo rows on a stream alpha does not have use their own shared samples", {
  ph <- byStream(list(ampA = "rawDepth", ampB = "rawDepth"), function(a, s) {
    i <- if (a == "ampA") 1:7 else 2:8
    data.frame(amplicon = a, sampleId = ids8[i], subset = "whole", faith_pd = i) })
  al <- byStream(list(ampA = "analyticRarefaction@base", ampB = "analyticRarefaction@base"), function(a, s)
    data.frame(amplicon = a, sampleId = ids8, subset = "whole", hill_q1 = 1:8))
  d <- compareAlpha(list(alpha = al, phylo = ph), NULL, prAl)$tables$alphaAcross
  expect_setequal(d$id[d$metric == "faith_pd"], ids8[2:7])
  expect_setequal(d$id[d$metric == "hill_q1"], ids8)
})

test_that("extrapolated Hill numbers are in neither alpha table", {
  al <- byStream(list(ampA = "analyticRarefaction@base", ampB = "analyticRarefaction@base"), function(a, s)
    data.frame(amplicon = a, sampleId = ids8, subset = "whole", hill_q1 = c(1:7, 100), coverage = 0.9,
               Shannon = 1:8, hill_method = c(rep("interpolated", 7), if (a == "ampB") "extrapolated" else NA)))
  out <- compareAlpha(list(alpha = al), NULL, prAl)$tables
  d <- out$alphaAcross; co <- out$alphaAcrossCorrelation
  expect_identical(d$id[d$amplicon == "ampB" & d$metric == "hill_q1"], ids8[1:7])
  expect_identical(d$id[d$amplicon == "ampA" & d$metric == "hill_q1"], ids8)   # NA: not marked
  expect_identical(co$n[co$scope == "pooled" & co$metric == "hill_q1"], 7L)
  expect_identical(co$n[co$scope == "pooled" & co$metric == "Shannon"], 8L)    # Hill numbers only
  expect_setequal(d$metric, c("hill_q1", "Shannon"))
  expect_false(any(c("hill_method", "coverage") %in% names(d)))
})

test_that("readRunTables keeps hill_method", {
  f <- c(x = makeCrossRun(file.path(withr::local_tempdir(), "x"), "x", list(calcAlphaDiversity = list(
    alphaBySample = data.frame(sampleId = "a", subset = "whole", hill_q0 = 1, hill_method = "extrapolated")))))
  x <- readRunTables(f, crossFamilyRegistry()$alpha$sources["alpha"], "alpha", list(x = readRunInfo(f[["x"]])))
  expect_identical(x$rows$alpha$hill_method, "extrapolated")
})

# ---- responses -----------------------------------------------------------------------------------

coefRow <- function(a, s, response, cohort = "all", est = 1, sub = "whole") data.frame(
  amplicon = a, stream = s, cohort = cohort, subset = sub, response = response, structure = "s1",
  term = "x", estimate = est, std_error = 0.1, conf_low = 0, conf_high = 2, p_value = 0.5,
  model_id = paste(sub, response, sep = "__"), formula = "y ~ x", family = "gaussian",
  sample_source = "ss", stringsAsFactors = FALSE)
glanceOf <- function(cf, n = 20L) cbind(unique(cf[c("amplicon", "stream", "cohort", "subset", "model_id")]),
                                        n_obs = n, converged = TRUE)
newRun <- function(a, est) rbind(coefRow(a, "q@base", "hill_q0", est = est),
                                 coefRow(a, "q@base", "hill_q0", cohort = "fixed", est = 99),
                                 coefRow(a, NA, "soil", cohort = NA))

test_that("fixed-cohort rows are not compared and take no glance row of another cohort", {
  cf <- rbind(newRun("ampA", 1), newRun("ampB", 2))
  gl <- glanceOf(cf); gl$n_obs[gl$cohort %in% "fixed"] <- 7L
  gl <- gl[rev(seq_len(nrow(gl))), ]
  out <- compareResponse(list(coefficients = cf, glance = gl), NULL, ampAB)
  d <- out$tables$responseEffectsAcross
  expect_identical(names(d)[1], "stream")
  expect_equal(nrow(d), 4L); expect_identical(unique(d$n_obs), 20L)
  expect_false(99 %in% d$estimate)
  expect_identical(sum(duplicated(d[c("stream", "subset", "response", "structure", "term", "amplicon")])), 0L)
  # rows without a stream are compared with each other
  expect_identical(d$stream[d$response == "soil"], c(NA_character_, NA_character_))
  expect_identical(d$numerically_identical, d$response == "soil")
  expect_true(all(d$selected)); expect_equal(nrow(out$coverage), 0L)
})

test_that("a response's streams that only one run has are on record by response", {
  cf <- rbind(newRun("ampA", 1), coefRow("ampA", "q@keep95", "hill_q0"), coefRow("ampA", "q@keep95", "hill_q1"),
              coefRow("ampA", "q@base", "hill_q1"), newRun("ampB", 2), coefRow("ampB", "q@base", "hill_q1"))
  out <- compareResponse(list(coefficients = cf, glance = glanceOf(cf)), NULL, ampAB)
  expect_identical(out$coverage$status, "present")
  expect_identical(out$coverage$detail, "not compared: hill_q0, hill_q1 (ampA: q@keep95)")
})

test_that("glance rows join within a stream", {
  cf <- rbind(coefRow("ampA", "u", "h"), coefRow("ampA", "v", "h"), coefRow("ampB", "u", "h"), coefRow("ampB", "v", "h"))
  gl <- glanceOf(cf); gl$n_obs <- c(1L, 2L, 3L, 4L)
  d <- compareResponse(list(coefficients = cf, glance = gl), NULL, ampAB)$tables$responseEffectsAcross
  expect_identical(d$n_obs[order(d$amplicon, d$stream)], 1:4)
  expect_identical(flagNumericallyIdentical(cf, gl), rep(FALSE, 4))
  gl$n_obs <- c(1L, 2L, 1L, 4L)   # equal in stream u only
  expect_identical(flagNumericallyIdentical(cf, gl), c(TRUE, FALSE, TRUE, FALSE))
})

test_that("an old run and a new one share only the responses that have no stream", {
  old <- rbind(coefRow("ampA", NA, "hill_q0"), coefRow("ampA", NA, "soil"))
  cf <- rbind(old, newRun("ampB", 2))
  out <- compareResponse(list(coefficients = cf, glance = glanceOf(cf)), NULL, ampAB)
  expect_identical(out$tables$responseEffectsAcross$response, c("soil", "soil"))
  expect_identical(out$coverage$status, "no_shared_stream")
  expect_identical(out$coverage$detail, "hill_q0 (ampA: no label; ampB: q@base)")
})

test_that("runs without streams give the earlier results with a leading stream NA", {
  # The expected rows are those of core 0.1.59 on the same input.
  al <- rbind(data.frame(amplicon = "ampA", sampleId = ids8, subset = "whole", hill_q1 = 1:8),
              data.frame(amplicon = "ampB", sampleId = ids8, subset = "whole", hill_q1 = (8:1)^2))
  out <- compareAlpha(list(alpha = al), NULL, prAl)$tables
  expect_identical(out$alphaAcross, data.frame(
    stream = NA_character_, id = rep(ids8, 2), group = rep(rep(c("g1", "g2"), each = 4), 2),
    subset = "whole", selected = TRUE, metric = "hill_q1", amplicon = rep(c("ampA", "ampB"), each = 8),
    value = c(1:8, (8:1)^2), hill_size = rep(c(100, 200), each = 8)))
  expect_equal(out$alphaAcrossCorrelation, data.frame(
    stream = NA_character_, subset = "whole", metric = "hill_q1", amplicon_a = "ampA", amplicon_b = "ampB",
    scope = c("pooled", "within_group", "within_group"), group = c(NA, "g1", "g2"), rho = c(-1, NA, NA),
    n = c(8L, 4L, 4L), reason = c(NA, "fewer than 5 pairs", "fewer than 5 pairs")))

  cf <- rbind(coefRow("ampA", NA, "h"), coefRow("ampB", NA, "h", est = 3))
  gl <- glanceOf(cf)
  drop <- function(x) x[setdiff(names(x), c("stream", "cohort"))]
  d <- compareResponse(list(coefficients = drop(cf), glance = drop(gl)), NULL, ampAB)
  expect_identical(d$tables$responseEffectsAcross, data.frame(
    stream = NA_character_, subset = "whole", selected = TRUE, response = "h", structure = "s1", term = "x",
    amplicon = c("ampA", "ampB"), estimate = c(1, 3), conf_low = 0, conf_high = 2, p_value = 0.5,
    converged = TRUE, n_obs = 20L, numerically_identical = FALSE))
  expect_identical(d$coverage, emptyCoverage())

  f <- rbind(favaRow("ampA"), favaRow("ampB"))
  d <- compareAssembly(list(fava = f), NULL, ampAB)$tables$assemblyAcross
  expect_identical(d[1:10], data.frame(
    stream = NA_character_, engine = "fava", metric = "fava", comparison = "group", group = "g1",
    group2 = NA_character_, subset = "whole", selected = TRUE, amplicon = c("ampA", "ampB"), value = 0.5))
  d <- compareCommunity(list(ordination = rbind(ordRowS("ampA"), ordRowS("ampB"))), NULL, ampAB)
  expect_identical(d$tables$communityAcross[1:5, ], data.frame(
    stream = NA_character_, subset = "whole", selected = TRUE,
    analysis = rep(c("permanova", "betadisper"), c(3, 2)), method = "pcoa", distance = "bray",
    term_or_rank = NA_character_, statistic = c("F", "R2", "p", "F", "p"), value = c(2, 0.1, 0.01, 1, 0.5),
    n = NA_integer_, amplicon = "ampA"))
})
