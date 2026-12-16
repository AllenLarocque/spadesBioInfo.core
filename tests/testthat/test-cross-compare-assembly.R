# compareAssembly

mkAsm <- function(subs = list(ampA = "whole", ampB = "whole"), sigA = 0.1, sigB = 0.2) {
  nst <- do.call(rbind, lapply(names(subs), function(a) data.frame(
    amplicon = a, subset = subs[[a]], metric_space = "bray", comparison = "g1_vs_g2", group = "g1",
    group2 = "g2", index = "NST", value = 0.5, boot_p = 0.1, stringsAsFactors = FALSE)))
  ic <- do.call(rbind, lapply(names(subs), function(a) data.frame(
    amplicon = a, subset = subs[[a]], group = "g1", group2 = "g1", process = "drift",
    importance = 0.3, ci_lower = 0.2, ci_upper = 0.4, stringsAsFactors = FALSE)))
  sig <- do.call(rbind, lapply(names(subs), function(a) data.frame(
    amplicon = a, subset = subs[[a]], fallback = FALSE, n_bins = 5L,
    ra_sig_adj = if (a == "ampA") sigA else sigB, mean_r = 0.1, r_cumulative_ds = 0.2,
    p_cumulative_ds = 0.01, n_samples = if (a == "ampA") 10L else 12L, stringsAsFactors = FALSE)))
  list(nst = nst, icamp = ic, icampSignal = sig)
}
prm <- function(...) modifyList(list(amplicons = c("ampA", "ampB"), subsets = "shared"), list(...))

test_that("long, one row per engine-key x amplicon", {
  out <- compareAssembly(mkAsm(), NULL, prm())
  d <- out$tables$assemblyAcross
  expect_equal(nrow(d), 4L)
  expect_equal(sort(unique(d$engine)), c("icamp", "nst"))
  nst <- d[d$engine == "nst", ]
  expect_equal(nst$metric, rep("bray NST", 2)); expect_equal(nst$p, c(0.1, 0.1))
  expect_true(all(is.na(nst$lower)) && all(is.na(nst$n)))
})

test_that("iCAMP joins signal by amplicon and subset", {
  d <- compareAssembly(mkAsm(), NULL, prm())$tables$assemblyAcross
  ic <- d[d$engine == "icamp", ]
  expect_equal(ic$signal_ra_sig_adj[match(c("ampA", "ampB"), ic$amplicon)], c(0.1, 0.2))
})

test_that("iCAMP p is NA and n is n_samples", {
  d <- compareAssembly(mkAsm(), NULL, prm())$tables$assemblyAcross
  ic <- d[d$engine == "icamp", ]
  expect_true(all(is.na(ic$p)) && all(is.na(ic$comparison)))
  expect_equal(ic$n[match(c("ampA", "ampB"), ic$amplicon)], c(10L, 12L))
  expect_equal(ic$metric, rep("drift", 2)); expect_equal(ic$lower, c(0.2, 0.2))
})

test_that("a stratum absent in one amplicon is not fabricated", {
  r <- mkAsm(); r$nst <- r$nst[r$nst$amplicon == "ampA", ]
  d <- compareAssembly(r, NULL, prm())$tables$assemblyAcross
  expect_equal(sum(d$engine == "nst"), 1L)
})

test_that("same-name subset not shared is selected = FALSE", {
  r <- mkAsm(); extra <- r$nst[r$nst$amplicon == "ampA", ]; extra$subset <- "g1"
  r$nst <- rbind(r$nst, extra)
  d <- compareAssembly(r, NULL, prm())$tables$assemblyAcross
  nst <- d[d$engine == "nst", ]
  expect_false(nst$selected[nst$subset == "g1"])
  expect_true(all(nst$selected[nst$subset == "whole"]))
})

test_that("no shared subset gives coverage", {
  out <- compareAssembly(mkAsm(list(ampA = "s1", ampB = "s2")), NULL, prm())
  cv <- out$coverage
  expect_equal(cv$status, "no_shared_subset")
  expect_true(is.na(cv$module) && is.na(cv$table) && is.na(cv$amplicon))
  expect_match(cv$detail, "ampA: s1")
  expect_true(all(!out$tables$assemblyAcross$selected))
})

test_that("empty input gives typed zero-row table", {
  for (rows in list(list(), list(nst = mkAsm()$nst[0, ]))) {
    out <- compareAssembly(rows, NULL, prm())
    expect_equal(nrow(out$tables$assemblyAcross), 0L)
    expect_equal(nrow(out$coverage), 0L)
    expect_equal(vapply(out$tables$assemblyAcross, class, ""),
                 c(stream = "character", engine = "character", metric = "character", comparison = "character",
                   group = "character", group2 = "character", subset = "character",
                   selected = "logical", amplicon = "character", value = "numeric",
                   lower = "numeric", upper = "numeric", p = "numeric", n = "integer",
                   signal_fallback = "logical", signal_ra_sig_adj = "numeric",
                   signal_r_cumulative_ds = "numeric", signal_p_cumulative_ds = "numeric"))
  }
})

test_that("iCAMP signal joins per subset within each amplicon", {
  r <- mkAsm(); ic <- r$icamp; sg <- r$icampSignal
  ic2 <- ic; ic2$subset <- "g1"; sg2 <- sg; sg2$subset <- "g1"
  sg$ra_sig_adj <- c(0.1, 0.2); sg2$ra_sig_adj <- c(0.7, 0.8)
  sg$n_samples <- c(10L, 12L); sg2$n_samples <- c(5L, 6L)
  r$icamp <- rbind(ic, ic2); r$icampSignal <- rbind(sg, sg2)
  d <- compareAssembly(r, NULL, prm())$tables$assemblyAcross
  d <- d[d$engine == "icamp", ]
  get <- function(a, s, col) d[[col]][d$amplicon == a & d$subset == s]
  expect_equal(get("ampA", "whole", "signal_ra_sig_adj"), 0.1)
  expect_equal(get("ampA", "g1", "signal_ra_sig_adj"), 0.7)
  expect_equal(get("ampB", "whole", "signal_ra_sig_adj"), 0.2)
  expect_equal(get("ampB", "g1", "signal_ra_sig_adj"), 0.8)
  expect_equal(get("ampB", "g1", "n"), 6L)
})

test_that("SNM and FAVA rows", {
  snm <- data.frame(amplicon = "ampA", subset = "whole", source = "src", metric = "mm",
                    comparison = "c1", group = "g1", group2 = "g2", value = 0.4, boot_p = 0.2,
                    stringsAsFactors = FALSE)
  fava <- data.frame(amplicon = "ampA", subset = "whole", comparison = "c1", group = "g1",
                     group2 = "g2", fava = 0.9, boot_p = 0.3, stringsAsFactors = FALSE)
  d <- compareAssembly(list(snm = snm, fava = fava), NULL, prm(amplicons = "ampA"))$tables$assemblyAcross
  s <- d[d$engine == "snm", ]; f <- d[d$engine == "fava", ]
  expect_equal(s$metric, "src mm"); expect_equal(s$value, 0.4); expect_equal(s$p, 0.2)
  expect_equal(f$metric, "fava"); expect_equal(f$value, 0.9); expect_equal(f$p, 0.3)
  expect_true(is.na(f$lower) && is.na(s$n))
})
