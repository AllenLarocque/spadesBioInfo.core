#' Distance-decay of dissimilarity within each site. `diss` is a labelled
#' `dist`, `pairs` is `withinSiteDistances()` output, `classes` is
#' `spatialDistanceClasses(shared = TRUE)` output. Pairs with an id missing from
#' `diss` are dropped and counted in `pairs_no_data`; sites excluded from the
#' classes get NA summaries and `excluded = TRUE`. `shortBand` (metres,
#' inclusive) is applied to positive pair distances; the short-range mean is NA
#' under `minPairs` pairs. `decay_slope` is the slope of the class mean
#' dissimilarity on the class mean log distance (the site's own, so unequal
#' spacings are not tilted); `mantel_r` is Pearson r over positive pairs. Zero
#' distances count in `n_pairs` only. Returns `bySite` and `byClass`.
#' @export
distanceDecayBySite <- function(diss, pairs, classes, shortBand, minPairs = 5) {
  dm <- as.matrix(diss)
  lab <- rownames(dm)
  pairs <- pairs[order(as.character(pairs$site)), , drop = FALSE]
  site <- as.character(pairs$site)
  hasData <- pairs$idA %in% lab & pairs$idB %in% lab
  pairs$diss <- NA_real_
  pairs$diss[hasData] <- dm[cbind(match(pairs$idA[hasData], lab),
                                  match(pairs$idB[hasData], lab))]
  hasData <- hasData & is.finite(pairs$diss)
  pairs$k <- findInterval(pairs$distance, classes$edges, rightmost.closed = TRUE)
  pairs$k[pairs$distance <= 0 | pairs$distance < classes$lower |
          pairs$distance > classes$upper] <- 0L

  noClass <- data.frame(site = character(), class_lower = numeric(),
                        class_upper = numeric(), mean_log_distance = numeric(),
                        mean_dissimilarity = numeric(), pairs = integer(),
                        stringsAsFactors = FALSE)
  byClass <- list()
  rows <- lapply(unique(site), function(s) {
    p <- pairs[site == s, , drop = FALSE]
    ok <- hasData[site == s]
    out <- data.frame(site = s, short_range_dissimilarity = NA_real_,
                      short_pairs = NA_integer_, decay_slope = NA_real_,
                      mantel_r = NA_real_, n_pairs = sum(ok),
                      pairs_no_data = sum(!ok),
                      excluded = s %in% classes$sites_excluded,
                      range_lower = NA_real_, range_upper = NA_real_,
                      stringsAsFactors = FALSE)
    if (out$excluded) return(out)
    q <- p[ok & p$distance > 0, , drop = FALSE]
    inBand <- q$distance >= shortBand[1] & q$distance <= shortBand[2]
    out$short_pairs <- sum(inBand)
    if (sum(inBand) >= minPairs) out$short_range_dissimilarity <- mean(q$diss[inBand])
    if (nrow(q) >= 3 && stats::sd(q$diss) > 0 && stats::sd(q$distance) > 0)
      out$mantel_r <- stats::cor(q$diss, q$distance)
    out$range_lower <- classes$lower; out$range_upper <- classes$upper
    qc <- q[q$k > 0, , drop = FALSE]
    if (nrow(qc)) {
      ks <- sort(unique(qc$k))
      bc <- do.call(rbind, lapply(ks, function(j) {
        z <- qc[qc$k == j, ]
        data.frame(site = s, class_lower = classes$edges[j],
                   class_upper = classes$edges[j + 1],
                   mean_log_distance = mean(log(z$distance)),
                   mean_dissimilarity = mean(z$diss), pairs = nrow(z),
                   stringsAsFactors = FALSE)
      }))
      byClass[[s]] <<- bc
      if (nrow(bc) >= 2 && stats::sd(bc$mean_log_distance) > 0)
        out$decay_slope <- unname(stats::coef(
          stats::lm(mean_dissimilarity ~ mean_log_distance, data = bc))[2])
    }
    out
  })
  bySite <- do.call(rbind, rows)
  rownames(bySite) <- NULL
  byClass <- if (length(byClass)) do.call(rbind, byClass) else noClass
  rownames(byClass) <- NULL
  list(bySite = bySite, byClass = byClass)
}

#' One row per site of site-level columns. `meta` already carries the site
#' column; stops naming the site and column when a column varies within a site.
#' @export
siteLevelTable <- function(meta, siteCol, cols) {
  site <- as.character(meta[[siteCol]])
  sites <- unique(site)
  out <- data.frame(site = sites, stringsAsFactors = FALSE)
  for (cn in cols) {
    v <- meta[[cn]]
    vals <- lapply(sites, function(s) unique(v[site == s]))
    bad <- which(lengths(vals) > 1)
    if (length(bad))
      stop("siteLevelTable: column '", cn, "' varies within site '", sites[bad[1]],
           "'", call. = FALSE)
    out[[cn]] <- v[match(sites, site)]
  }
  out
}

#' Site-level test of one summary column against `term` (optionally with
#' `strata`) with F tests of full vs reduced linear models on the same sites.
#' `term` and `strata` are factors unless `continuous = TRUE` (term stays
#' numeric, at least 3 sites). Sites with a missing value and factor levels
#' with fewer than `minSites` sites are removed and listed in `dropped`. When
#' too little remains `result` has zero rows and `dropped` says why.
#' @export
decaySiteTest <- function(bySite, siteTable, summary, term, strata = NULL,
                          continuous = FALSE, minSites = 2) {
  cols <- c("summary", "term", "strata")
  emptyRes <- data.frame(summary = character(), term = character(), df = numeric(),
                         F = numeric(), p = numeric(), n_sites = integer(),
                         formula = character(), stringsAsFactors = FALSE)
  dropped <- data.frame(site = character(), reason = character(),
                        stringsAsFactors = FALSE)
  addDrop <- function(sites, reason)
    if (length(sites))
      dropped <<- rbind(dropped, data.frame(site = as.character(sites),
                                            reason = reason, stringsAsFactors = FALSE))
  stopRun <- function(reason) {
    addDrop(d$site, reason)
    list(result = emptyRes, dropped = dropped)
  }
  d <- data.frame(site = as.character(siteTable$site),
                  term = siteTable[[term]],
                  strata = if (is.null(strata)) NA else siteTable[[strata]],
                  stringsAsFactors = FALSE)
  addDrop(setdiff(as.character(bySite$site), d$site), "no site-level row")
  d$summary <- bySite[[summary]][match(d$site, as.character(bySite$site))]
  need <- if (is.null(strata)) c("summary", "term") else cols
  bad <- !stats::complete.cases(d[, need, drop = FALSE])
  addDrop(d$site[bad], "missing summary, term or strata")
  d <- d[!bad, , drop = FALSE]
  if (continuous && !is.numeric(d$term))
    stop("decaySiteTest: term '", term, "' must be numeric when continuous = TRUE",
         call. = FALSE)
  if (!continuous) d$term <- factor(d$term)
  if (!is.null(strata)) d$strata <- factor(d$strata)
  if (!continuous) {
    n <- table(d$term)
    small <- names(n)[n < minSites]
    addDrop(d$site[d$term %in% small], paste0("level '", small, "' has fewer than ",
                                              minSites, " sites")[
      match(as.character(d$term[d$term %in% small]), small)])
    d <- d[!d$term %in% small, , drop = FALSE]
    d$term <- droplevels(d$term)
    if (!is.null(strata)) d$strata <- droplevels(d$strata)
    if (nlevels(d$term) < 2) return(stopRun("fewer than 2 term levels remain"))
  } else if (nrow(d) < 3) return(stopRun("fewer than 3 sites remain"))
  useStrata <- !is.null(strata) && nlevels(d$strata) >= 2
  rhs <- if (useStrata) paste(term, "+", strata) else term
  full <- stats::lm(if (useStrata) summary ~ term + strata else summary ~ term, d)
  red <- stats::lm(if (useStrata) summary ~ strata else summary ~ 1, d)
  a <- stats::anova(red, full)
  if (nrow(a) < 2 || !is.finite(a$Df[2]) || a$Df[2] < 1 ||
      !is.finite(a$`Pr(>F)`[2]))
    return(stopRun("the model cannot be tested on the remaining sites"))
  list(result = data.frame(summary = summary, term = term, df = a$Df[2],
                           F = a$F[2], p = a$`Pr(>F)`[2], n_sites = nrow(d),
                           formula = paste(summary, "~", rhs),
                           stringsAsFactors = FALSE),
       dropped = dropped)
}
