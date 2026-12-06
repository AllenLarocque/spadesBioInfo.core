#' Distance classes for within-site pair distances. `pairs` is the output of
#' `withinSiteDistances()`. Only positive distances define classes. With
#' `shared = TRUE` sites with fewer than `minSitePairs` positive distances are
#' excluded (as are sites with no positive distance, always) and the range is [largest site minimum, smallest site maximum].
#' Classes are left-closed [a, b), the last one closed. Returns `edges`,
#' `lower`, `upper`, `sites_used`, `sites_excluded`.
#' @export
spatialDistanceClasses <- function(pairs, classes = "auto", shared = FALSE,
                                   maxDistance = "auto", nClasses = 5,
                                   minSitePairs = 3) {
  pos <- pairs[is.finite(pairs$distance) & pairs$distance > 0, , drop = FALSE]
  allSites <- sort(unique(as.character(pairs$site)))
  sites <- allSites
  cnt <- table(factor(as.character(pos$site), levels = allSites))
  excluded <- sites[cnt == 0]
  sites <- setdiff(sites, excluded)
  if (shared) {
    low <- sites[cnt[sites] < minSitePairs]
    excluded <- sort(c(excluded, low))
    sites <- setdiff(sites, low)
    pos <- pos[as.character(pos$site) %in% sites, , drop = FALSE]
  }
  if (nrow(pos) == 0)
    stop(structure(class = c("spatialTooFewEdges", "error", "condition"), list(
      message = "spatialDistanceClasses: no positive distances to define classes",
      call = NULL)))
  d <- pos$distance
  if (shared) {
    mins <- tapply(d, as.character(pos$site), min)
    maxs <- tapply(d, as.character(pos$site), max)
    lower <- max(mins); upper <- min(maxs)
  } else {
    lower <- min(d); upper <- max(d)
  }
  if (is.numeric(maxDistance)) upper <- min(upper, maxDistance)
  noClasses <- function()
    stop(structure(class = c("spatialTooFewEdges", "error", "condition"), list(
      message = paste0("spatialDistanceClasses: fewer than 2 class edges remain in the range [",
                       format(lower), ", ", format(upper), "]"),
      call = NULL)))
  if (lower > upper) noClasses()
  if (is.numeric(classes)) {
    edges <- sort(unique(pmin(pmax(classes, lower), upper)))
  } else {
    inRange <- d[d >= lower & d <= upper]
    edges <- unique(stats::quantile(inRange, seq(0, 1, length.out = nClasses + 1),
                                    names = FALSE))
  }
  if (length(edges) < 2) noClasses()
  list(edges = edges, lower = edges[1], upper = edges[length(edges)],
       sites_used = sites, sites_excluded = excluded)
}

# Moran's I for centred values z with weights W (full matrix), n and sum(W) given.
# NA when z is constant: ss is rounding noise next to `ref` (the uncentred sum
# of squares, floored at 1 so all-noise residuals count too).
.moranI <- function(z, W, n, ss, ref = ss) {
  sw <- sum(W)
  if (sw == 0 || ss <= 1e-20 * ref) return(NA_real_)
  (n / sw) * sum(z * (W %*% z)) / ss
}

#' Residual Moran's I within sites. `resid` is a named numeric (names are
#' sample ids); `coords` has `sampleId`, `site`, `x_m`, `y_m`. Residuals are
#' centred within site, weights are inverse distance (floored at the site's
#' smallest positive distance) and row-standardised, and `expected` and p come
#' from `nPerm` within-site permutations. Returns `summary`, `bySite`,
#' `correlogram`. `summary$n` counts samples with at least one neighbour;
#' `bySite$n` is the site's sample count. Every correlogram class keeps the
#' global `n` and sum of squared centred residuals (the spdep `sp.correlogram`
#' convention); the permutation `expected` calibrates it. Numeric `classes`
#' that cannot form classes stop; with "auto", too few edges gives a message
#' and an empty correlogram.
#' @export
moranResidualTest <- function(resid, coords, nPerm = 999, classes = "auto") {
  ids <- names(resid)
  known <- ids %in% coords$sampleId & is.finite(resid)
  dropped <- ids[!known]
  resid <- resid[known]
  co <- coords[match(names(resid), coords$sampleId), , drop = FALSE]
  site <- as.character(co$site)
  N <- length(resid)
  grp <- split(seq_len(N), site)
  z <- as.numeric(resid)
  for (g in grp) z[g] <- z[g] - mean(z[g])

  pr <- withinSiteDistances(co)
  ia <- match(pr$idA, names(resid)); ib <- match(pr$idB, names(resid))
  dminSite <- vapply(split(pr$distance, pr$site), function(d) {
    p <- d[d > 0]; if (length(p)) min(p) else 1
  }, numeric(1))
  w <- 1 / pmax(pr$distance, dminSite[pr$site])
  W <- matrix(0, N, N)
  W[cbind(ia, ib)] <- w; W[cbind(ib, ia)] <- w
  hasNb <- rowSums(W) > 0
  W[hasNb, ] <- W[hasNb, , drop = FALSE] / rowSums(W)[hasNb]
  n <- sum(hasNb)
  ss <- sum(z^2)

  sumRow <- function(I, expected = NA_real_, p = NA_real_)
    data.frame(I = I, expected = expected, p = p, n = n,
               n_sites = sum(lengths(grp) > 1),
               dropped = paste(dropped, collapse = ";"), stringsAsFactors = FALSE)

  bySite <- do.call(rbind, lapply(names(grp), function(s) {
    g <- grp[[s]]
    Ws <- W[g, g, drop = FALSE]
    data.frame(site = s,
               I = if (length(g) < 2) NA_real_
                   else .moranI(z[g], Ws, sum(rowSums(Ws) > 0), sum(z[g]^2),
                                max(1, sum(resid[g]^2))),
               n = length(g), stringsAsFactors = FALSE)
  }))
  noCorr <- data.frame(class_lower = numeric(), class_upper = numeric(),
                       I = numeric(), expected = numeric(), pairs = integer())

  # Centred residuals that are only rounding noise count as constant.
  if (ss <= 1e-20 * max(1, sum(resid^2))) {
    message(if (all(lengths(grp) < 2)) "no site has two or more samples"
            else "residuals are constant within every site")
    return(list(summary = sumRow(NA_real_), bySite = bySite, correlogram = noCorr))
  }

  # Binary weight matrices per distance class.
  # Explicit numeric classes that fail propagate; with "auto" only the
  # too-few-edges case is caught, reported, and gives an empty correlogram.
  cls <- tryCatch(spatialDistanceClasses(pr, classes = classes),
                  spatialTooFewEdges = function(e) {
                    if (is.numeric(classes)) stop(e)
                    message(conditionMessage(e), "; correlogram left empty")
                    NULL
                  })
  Wk <- list(); kk <- integer()
  if (!is.null(cls)) {
    k <- findInterval(pr$distance, cls$edges, rightmost.closed = TRUE)
    k[pr$distance <= 0] <- 0L
    kk <- seq_len(length(cls$edges) - 1)
    Wk <- lapply(kk, function(j) {
      B <- matrix(0, N, N); s <- k == j
      B[cbind(ia[s], ib[s])] <- 1; B[cbind(ib[s], ia[s])] <- 1
      B
    })
  }

  Iobs <- .moranI(z, W, n, ss)
  Icobs <- vapply(Wk, function(B) .moranI(z, B, n, ss), numeric(1))
  Iperm <- numeric(nPerm)
  Icperm <- matrix(NA_real_, nPerm, length(Wk))
  for (b in seq_len(nPerm)) {
    idx <- seq_len(N)
    for (g in grp) idx[g] <- g[sample.int(length(g))]
    zp <- z[idx]
    Iperm[b] <- .moranI(zp, W, n, ss)
    for (j in seq_along(Wk)) Icperm[b, j] <- .moranI(zp, Wk[[j]], n, ss)
  }
  p <- (1 + sum(Iperm >= Iobs)) / (nPerm + 1)

  corr <- if (is.null(cls)) noCorr else
    data.frame(class_lower = cls$edges[kk], class_upper = cls$edges[kk + 1],
               I = Icobs, expected = colMeans(Icperm),
               pairs = vapply(Wk, function(B) as.integer(sum(B) / 2), integer(1)))
  list(summary = sumRow(Iobs, mean(Iperm), p), bySite = bySite, correlogram = corr)
}

#' Intraclass correlation of residuals among sites (one-way ANOVA estimator,
#' not truncated). `siteDf` is the number of model coefficients that are
#' constant within every site; they already absorbed between-site variance.
#' @export
residualIcc <- function(resid, site, siteDf = 0) {
  site <- as.character(site)
  ok <- is.finite(resid)
  resid <- resid[ok]; site <- site[ok]
  N <- length(resid)
  ni <- table(site)
  k <- length(ni)
  m <- tapply(resid, site, mean)
  ssb <- sum(ni * (m - mean(resid))^2)
  ssw <- sum((resid - m[site])^2)
  dfb <- k - 1 - siteDf
  if (k < 2 || dfb <= 0 || N - k <= 0) {
    message("residualIcc: no estimate; between-site df = ", k - 1 - siteDf,
            " (sites ", k, ", site df ", siteDf, "), within-site df = ", N - k)
    return(NA_real_)
  }
  msb <- ssb / dfb
  msw <- ssw / (N - k)
  n0 <- (N - sum(ni^2) / N) / (k - 1)
  unname((msb - msw) / (msb + (n0 - 1) * msw))
}
