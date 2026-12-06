# dbMEM weights for one site's positions (matrix, one row per core). `t` is
# the longest edge of the minimum spanning tree. Coincident cores get weight 1.
# Distances are rounded to 1e-6 m so `d <= t` is not split by rounding noise.
.dbmemWeights <- function(xy) {
  dd <- round(stats::dist(xy), 6)
  t <- max(vegan::spantree(dd)$dist)
  d <- unname(as.matrix(dd))
  W <- (1 - (d / (4 * t))^2) * (d <= t)
  diag(W) <- 0
  list(W = W, t = t)
}

#' Distance-based Moran's eigenvector maps (dbMEM), built within each site.
#' `coords` has `sampleId`, `site`, `x_m`, `y_m`. Per site the weights are
#' `1 - (d / 4t)^2` for pairs within `t` (longest minimum-spanning-tree edge),
#' doubly centred; eigenvectors with eigenvalue > 1e-8 (positive Moran's I) are
#' kept, scaled to mean 0 and sum of squares n, and are zero outside the site.
#' Returns `vectors` (rows `sampleId`), `eigen` (`vector`, `site`,
#' `eigenvalue`, `moran`) and `skipped` (`site`, `reason`).
#' @export
dbmem <- function(coords) {
  site <- as.character(coords$site)
  ids <- as.character(coords$sampleId)
  sites <- unique(site)
  cols <- list(); eig <- list()
  skipped <- data.frame(site = character(), reason = character(),
                        stringsAsFactors = FALSE)
  skip <- function(s, reason)
    skipped <<- rbind(skipped, data.frame(site = s, reason = reason,
                                          stringsAsFactors = FALSE))
  for (s in sites) {
    rows <- which(site == s)
    xy <- cbind(coords$x_m[rows], coords$y_m[rows])
    if (nrow(unique(round(xy, 6))) < 3) {
      skip(s, "fewer than 3 distinct positions"); next
    }
    n <- length(rows)
    w <- .dbmemWeights(xy)
    H <- diag(n) - 1 / n
    e <- eigen(H %*% w$W %*% H, symmetric = TRUE)
    keep <- which(e$values > 1e-8)
    if (!length(keep)) {
      skip(s, "no eigenvector with positive Moran's I"); next
    }
    v <- e$vectors[, keep, drop = FALSE]
    v <- sweep(v, 2, colMeans(v))
    v <- sweep(v, 2, sqrt(colSums(v^2) / n), "/")
    # Fix the sign so the first non-zero entry is positive.
    sgn <- apply(v, 2, function(z) sign(z[which(abs(z) > 1e-10)[1]]))
    v <- sweep(v, 2, sgn, "*")
    nm <- make.names(paste0(s, "_MEM", seq_along(keep)))
    full <- matrix(0, length(ids), length(keep))
    full[rows, ] <- v
    colnames(full) <- nm
    cols[[s]] <- full
    eig[[s]] <- data.frame(vector = nm, site = s, eigenvalue = e$values[keep],
                           moran = n / sum(w$W) * e$values[keep],
                           stringsAsFactors = FALSE)
  }
  vectors <- if (length(cols)) do.call(cbind, unname(cols)) else
    matrix(0, length(ids), 0)
  if (anyDuplicated(colnames(vectors))) {
    dup <- unique(colnames(vectors)[duplicated(colnames(vectors))])
    clash <- unique(unlist(lapply(eig, function(e) e$site[e$vector %in% dup])))
    stop("dbMEM vector names clash between sites: ",
         paste0("'", clash, "'", collapse = ", "), call. = FALSE)
  }
  rownames(vectors) <- ids
  eigenTab <- if (length(eig)) do.call(rbind, unname(eig)) else
    data.frame(vector = character(), site = character(), eigenvalue = numeric(),
               moran = numeric(), stringsAsFactors = FALSE)
  rownames(eigenTab) <- NULL
  list(vectors = vectors, eigen = eigenTab, skipped = skipped)
}

# Rows of `x` (rownames = sample ids) in the order of `labels(diss)`.
.alignRows <- function(x, diss, what) {
  lab <- labels(diss)
  miss <- setdiff(lab, rownames(x))
  if (length(miss))
    stop(what, ": ", length(miss), " id(s) in diss have no row, e.g. '",
         miss[1], "'", call. = FALSE)
  x[match(lab, rownames(x)), , drop = FALSE]
}

# `site` aligned with the rows of `mem`, returned in `labels(diss)` order.
.alignSite <- function(site, mem, diss) {
  if (length(site) != nrow(mem))
    stop("site must have one value per row of mem", call. = FALSE)
  factor(as.character(site)[match(labels(diss), rownames(mem))])
}

.bt <- function(x) if (length(x)) paste0("`", x, "`") else character(0)

#' Forward selection of dbMEM vectors with `vegan::ordiR2step`, conditioned on
#' site and permuted within site. `mem` has rows named by sample id and `site`
#' is aligned with its rows. Returns the selected column names (maybe empty).
#' @export
selectDbmem <- function(diss, mem, site, nPerm = 999, sqrtDist = TRUE) {
  if (ncol(mem) == 0) return(character(0))
  siteF <- .alignSite(site, mem, diss)
  mem <- .alignRows(mem, diss, "selectDbmem")
  df <- data.frame(site = siteF, mem, check.names = FALSE)
  # Formulas carry this frame as their environment, so vegan's refits find
  # `diss`, `df` and `sqrtDist` from inside the package.
  env <- environment()
  fLower <- stats::as.formula("diss ~ 1 + Condition(site)", env = env)
  fUpper <- stats::as.formula(
    paste("diss ~", paste(c(.bt(colnames(mem)), "Condition(site)"), collapse = " + ")),
    env = env)
  lower <- vegan::dbrda(fLower, data = df, sqrt.dist = sqrtDist)
  upper <- vegan::dbrda(fUpper, data = df, sqrt.dist = sqrtDist)
  res <- vegan::ordiR2step(lower, scope = stats::formula(upper), R2scope = TRUE,
                           permutations = permute::how(blocks = df$site, nperm = nPerm),
                           trace = FALSE)
  lab <- attr(stats::terms(res), "term.labels")
  gsub("`", "", lab[!grepl("^Condition\\(", lab)])
}

#' Variation partitioning of `diss` among environment (`env`, may be NULL),
#' within-site space (`mem[, memSelected]`, may be empty) and site, with
#' `vegan::varpart`. Rows of `env` and `mem` are named by sample id; `site` is
#' aligned with the rows of `mem`. Returns `fraction`, `adj_r2`, `p`. Only two
#' rows are tested: `space_given_site` (adjusted R2 of the selected vectors given
#' site; p from the global test of all `mem` columns given site, so selection
#' does not inflate it; adj_r2 is 0 when nothing is selected) and
#' `env_given_site_space` (environment given site and the selected vectors).
#' Permutations are within site.
#' @export
spatialVarPart <- function(diss, env, mem, memSelected, site, nPerm = 999,
                           sqrtDist = TRUE) {
  siteF <- .alignSite(site, mem, diss)
  mem <- .alignRows(mem, diss, "spatialVarPart")
  memSel <- mem[, memSelected, drop = FALSE]
  if (!is.null(env)) {
    env <- as.data.frame(.alignRows(as.data.frame(env), diss, "spatialVarPart"))
    clash <- intersect(names(env), c("site", colnames(mem)))
    if (length(clash))
      stop("spatialVarPart: env column '", clash[1], "' clashes with site or mem names",
           call. = FALSE)
  }
  siteDummies <- stats::model.matrix(~ siteF)[, -1, drop = FALSE]
  perm <- permute::how(blocks = siteF, nperm = nPerm)

  tabs <- list(env = env, space = if (ncol(memSel)) memSel, site = siteDummies)
  tabs <- tabs[!vapply(tabs, is.null, logical(1))]
  if (length(tabs) == 3) {
    vp <- vegan::varpart(diss, tabs$env, tabs$space, tabs$site, sqrt.dist = sqrtDist)
    fr <- c("env_only [a]", "space_only [b]", "site_only [c]", "env_space [d]",
            "space_site [e]", "env_site [f]", "env_space_site [g]", "residual [h]")
  } else if (length(tabs) == 2) {
    vp <- vegan::varpart(diss, tabs[[1]], tabs[[2]], sqrt.dist = sqrtDist)
    a <- names(tabs)[1]; b <- names(tabs)[2]
    fr <- c(paste0(a, "_only [a]"), paste0(b, "_only [b]"),
            paste0(a, "_", b, " [c]"), "residual [d]")
  }

  df <- data.frame(site = siteF, mem, check.names = FALSE)
  if (!is.null(env)) df <- cbind(df, env)
  envir <- environment()
  fit <- function(terms, cond)
    vegan::dbrda(stats::as.formula(
      paste("diss ~", paste(c(terms, paste0("Condition(", paste(cond, collapse = " + "), ")")),
                            collapse = " + ")), env = envir),
      data = df, sqrt.dist = sqrtDist)
  pOf <- function(m) vegan::anova.cca(m, permutations = perm)[["Pr(>F)"]][1]

  if (length(tabs) == 1) {
    out <- data.frame(fraction = "site_only",
                      adj_r2 = vegan::RsquareAdj(vegan::dbrda(
                        stats::as.formula("diss ~ site", env = envir), data = df,
                        sqrt.dist = sqrtDist))$adj.r.squared,
                      p = NA_real_, stringsAsFactors = FALSE)
  } else {
    out <- data.frame(fraction = fr, adj_r2 = vp$part$indfract$Adj.R.square,
                      p = NA_real_, stringsAsFactors = FALSE)
  }

  spaceR2 <- if (ncol(memSel))
    vegan::RsquareAdj(fit(.bt(colnames(memSel)), "site"))$adj.r.squared else 0
  spaceP <- if (ncol(mem)) pOf(fit(.bt(colnames(mem)), "site")) else NA_real_
  out <- rbind(out, data.frame(fraction = "space_given_site", adj_r2 = spaceR2,
                               p = spaceP, stringsAsFactors = FALSE))
  if (!is.null(env)) {
    envP <- pOf(fit(.bt(names(env)), c("site", .bt(colnames(memSel)))))
    out <- rbind(out, data.frame(fraction = "env_given_site_space",
                                 adj_r2 = out$adj_r2[out$fraction == "env_only [a]"],
                                 p = envP, stringsAsFactors = FALSE))
  }
  rownames(out) <- NULL
  out
}

#' Partial Mantel test of site-to-site dissimilarity against the distance
#' between site anchors, controlling for `siteGroup`. `siteDiss` labels must
#' equal `rownames(anchors)`; `siteGroup` is in the same order. With a constant
#' control (one group, or every site its own) `r` and `p` are NA and
#' `skipped_reason` says why.
#' @export
siteMantel <- function(siteDiss, anchors, siteGroup, nPerm = 999) {
  if (!identical(as.character(labels(siteDiss)), as.character(rownames(anchors))))
    stop("siteMantel: labels(siteDiss) differ from rownames(anchors)", call. = FALSE)
  if (length(siteGroup) != nrow(anchors))
    stop("siteMantel: siteGroup must have one value per site", call. = FALSE)
  caveat <- paste("Few sites in few clusters: the distance matrix is close to a block",
                  "indicator, so this largely re-tests block; partial Mantel tests are",
                  "prone to false positives under spatial autocorrelation.")
  g <- as.character(siteGroup)
  ctrl <- stats::as.dist(1 * outer(g, g, "!="))
  out <- data.frame(r = NA_real_, p = NA_real_, n_sites = nrow(anchors),
                    caveat = caveat, skipped_reason = NA_character_,
                    stringsAsFactors = FALSE)
  if (length(unique(as.vector(ctrl))) < 2) {
    out$skipped_reason <- "group control is constant (one group, or every site its own group)"
    return(out)
  }
  m <- vegan::mantel.partial(siteDiss, stats::dist(anchors), ctrl, permutations = nPerm)
  out$r <- unname(m$statistic); out$p <- unname(m$signif)
  out
}
