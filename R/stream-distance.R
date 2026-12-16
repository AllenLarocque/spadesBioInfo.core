# Rarefaction draws and the distances averaged over them (normalisation streams spec 5.2-5.4).

# The distances one cached pass over the draws computes together. UniFrac needs the tree, so it has
# its own pass over the same draws.
.drawMetricSets <- list(counts = c("bray", "jaccard", "hellinger"), unifrac = "unifrac")

# Counts as a plain samples x taxa matrix.
.sampleMatrix <- function(ps) {
  m <- methods::as(phyloseq::otu_table(ps), "matrix")
  if (phyloseq::taxa_are_rows(ps)) t(m) else m
}

# What the draws of a recipe are made from: integer counts of every taxon, the stream's samples in the
# stream's order, and the taxa each draw is cut to. Integer storage keeps the cache key the same
# however the source stores its counts.
.drawSource <- function(stream, ps, caller) {
  where <- paste0(caller, ": stream '", stream$label, "' ")
  if (stream$method != "repeatedRarefaction")
    stop(where, "has no draws; only 'repeatedRarefaction' does.", call. = FALSE)
  if (is.na(stream$depth) || is.na(stream$seed))
    stop(where, "needs a depth and a seed.", call. = FALSE)
  .checkStreamIds(stream, ps, caller)
  m <- .sampleMatrix(ps)[stream$samples, , drop = FALSE]
  if (any(m != round(m))) stop(where, "needs whole-number counts.", call. = FALSE)
  storage.mode(m) <- "integer"
  low <- rownames(m)[rowSums(m) < stream$depth]
  if (length(low))
    stop(where, "names samples with fewer than ", stream$depth, " reads: ",
         paste(utils::head(low, 5), collapse = ", "), ".", call. = FALSE)
  taxa <- colnames(m)
  list(counts = m, taxa = if (is.null(stream$taxa)) taxa else taxa[taxa %in% stream$taxa])
}

# One draw (samples x taxa): the whole community rarefied, then cut to `taxa`.
.drawCounts <- function(counts, taxa, depth, seed) {
  # rrarefy warns when a table has no singletons, which denoised tables often lack
  d <- withCallingHandlers(.withSeed(seed, vegan::rrarefy(counts, depth)), warning = function(w)
    if (grepl("observed counts", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
  if (length(taxa) < ncol(d)) d[, taxa, drop = FALSE] else d
}

#' Draw `i` of a `repeatedRarefaction` stream
#'
#' Rarefies the whole community of `stream$samples` (in the stream's order) to `stream$depth` with
#' seed `stream$seed + i`, then cuts it to `stream$taxa`. Draw `i` is the same wherever it is asked
#' for, and the same one [streamDistance()] averages. Taxa absent from the draw stay, with zero counts.
#' The caller's random number state is left unchanged.
#' @param stream a stream from [newStream()].
#' @param ps the source phyloseq (`ps_filtered`), with counts.
#' @param i draw number.
#' @return a phyloseq.
#' @export
streamDraw <- function(stream, ps, i) {
  src <- .drawSource(stream, ps, "streamDraw")
  d <- .drawCounts(src$counts, src$taxa, stream$depth, stream$seed + i)
  rows <- phyloseq::taxa_are_rows(ps)
  phyloseq::otu_table(ps) <- phyloseq::otu_table(if (rows) t(d) else d, taxa_are_rows = rows)
  ps
}

# The tree of `ps` for UniFrac. Distances depend on where the root is, so an unrooted tree stops
# (phyloseq would root it at a random tip). `where` opens the message.
.unifracTree <- function(ps, where) {
  tree <- phyloseq::phy_tree(ps, errorIfNULL = FALSE)
  len <- tree$edge.length
  if (is.null(tree) || !ape::is.rooted(tree) || is.null(len) || anyNA(len) || any(len < 0))
    stop(where, "'unifrac' needs a rooted phy_tree with branch lengths, none missing or negative.",
         call. = FALSE)
  tree
}

# Unweighted UniFrac between the rows of `m`; `tree` has exactly the taxa of `m`. Not
# phyloseq::UniFrac(): it assumes two children per node, so it is wrong on trees with larger
# nodes, which FastTree makes (on strictly binary trees the two agree). It also loops over the
# pairs, where one cross-product of samples x branches gives them all.
.unifracMatrix <- function(m, tree) {
  tree <- ape::reorder.phylo(tree, "postorder")
  nTip <- length(tree$tip.label)
  present <- matrix(FALSE, nrow(m), nTip + tree$Nnode, dimnames = list(rownames(m), NULL))
  present[, seq_len(nTip)] <- m[, tree$tip.label] > 0
  parent <- tree$edge[, 1]; child <- tree$edge[, 2]
  for (e in seq_along(child))
    present[, parent[e]] <- present[, parent[e]] | present[, child[e]]
  b <- Matrix::Matrix(present[, child, drop = FALSE], sparse = TRUE, doDiag = FALSE)
  .sharedToDistance(Matrix::colScale(b, sqrt(tree$edge.length)))
}

# Share of what two samples hold (taxa, or branch length) that is not common to both.
# `b`: sparse samples x features, 0 where absent, sqrt(weight) where present.
.sharedToDistance <- function(b) {
  shared <- as.matrix(Matrix::tcrossprod(b))
  total <- outer(diag(shared), diag(shared), "+")
  d <- pmax(total - 2 * shared, 0) / (total - shared)
  diag(d) <- 0
  d
}

# One distance between the rows of `m` (samples x taxa), as a plain samples x samples matrix.
# Jaccard and Hellinger give vegan's values from sparse cross-products, in far less time.
.distanceMatrix <- function(m, metric, tree = NULL) {
  if (metric == "unifrac") return(.unifracMatrix(m, tree))
  if (metric == "aitchison") return(as.matrix(stats::dist(m)))   # the table is already clr
  m <- m[, colSums(m) > 0, drop = FALSE]   # absent taxa change no distance and cost time
  switch(metric,
    bray = as.matrix(vegan::vegdist(m, method = "bray")),
    jaccard = .sharedToDistance(Matrix::Matrix((m > 0) * 1, sparse = TRUE, doDiag = FALSE)),
    hellinger = {
      h <- Matrix::Matrix(sqrt(m / rowSums(m)), sparse = TRUE, doDiag = FALSE)
      s <- as.matrix(Matrix::tcrossprod(h))
      d <- sqrt(pmax(outer(diag(s), diag(s), "+") - 2 * s, 0))
      diag(d) <- 0
      d
    },
    stop("streamDistance: no distance '", metric, "'.", call. = FALSE))
}

# The cached unit: mean and root mean square over the draws, for every metric of the set, with one
# draw in memory at a time. A sample empty in any draw leaves every average, so all the averages are
# over the same draws. Returns plain matrices named by metric; none when fewer than 2 samples are left.
.drawDistances <- function(counts, taxa, depth, reps, seed, metricSet, tree = NULL) {
  metrics <- .drawMetricSets[[metricSet]]
  kept <- rownames(counts)
  zero <- matrix(0, length(kept), length(kept), dimnames = list(kept, kept))
  sums <- squares <- stats::setNames(rep(list(zero), length(metrics)), metrics)
  for (i in seq_len(reps)) {
    d <- .drawCounts(counts, taxa, depth, seed + i)[kept, , drop = FALSE]
    kept <- kept[rowSums(d) > 0]
    if (length(kept) < 2L) return(list(mean = NULL, rms = NULL))
    d <- d[kept, , drop = FALSE]
    for (k in metrics) {
      x <- .distanceMatrix(d, k, tree)
      sums[[k]] <- sums[[k]][kept, kept] + x
      squares[[k]] <- squares[[k]][kept, kept] + x^2
    }
  }
  list(mean = lapply(sums, function(x) x / reps), rms = lapply(squares, function(x) sqrt(x / reps)))
}

# The tree for UniFrac with exactly `taxa` as tips. Checked before the cut: a subset's own root can be
# a node with several children, which ape calls unrooted.
.streamTree <- function(ps, taxa, where) {
  tree <- .unifracTree(ps, where)
  if (length(taxa) < length(tree$tip.label)) ape::keep.tip(tree, taxa) else tree
}

# The code of the helpers the cached functions call. Cache() keys only the cached function itself, so
# without this a corrected helper would be served its old distances. Text of arguments and body only:
# the same in every session, however the package was loaded.
.distanceCode <- function()
  lapply(list(.withSeed, .drawCounts, .distanceMatrix, .sharedToDistance, .unifracMatrix),
         function(f) deparse(utils::removeSource(f)))

.asDist <- function(m, metric) {
  d <- stats::as.dist(m)
  attr(d, "call") <- NULL
  attr(d, "method") <- metric
  d
}

#' The distance between samples on a stream
#'
#' For a table stream, the one distance of its finished table. For `repeatedRarefaction`, the average
#' over its `reps` draws: `mean` is the mean distance (ordination, distance decay) and `rms` the square
#' root of the mean squared distance (PERMANOVA, db-RDA: their sums of squares are then the means of
#' the per-draw ones). Bray, Jaccard and Hellinger are computed in one pass over the draws, whichever
#' is asked for; UniFrac has its own pass over the same draws.
#' @param stream a stream from [newStream()].
#' @param ps the source phyloseq (`ps_filtered`).
#' @param metric one of the stream's metrics (`streamMethods()[[method]]$metrics`): `"bray"`,
#'   `"jaccard"` (presence/absence), `"hellinger"` (Euclidean on Hellinger-transformed counts),
#'   `"unifrac"` (unweighted, needs a rooted tree) or `"aitchison"` (Euclidean on the `clr` table).
#' @param cachePath cache folder; `NULL` computes without caching. The key is content only: the counts
#'   (or finished table) with their sample and taxon names, the recipe, the
#'   code and, for UniFrac, the tree.
#' @return `list(mean, rms, dropped)`: two `dist` (the same one for a table stream), in the order of
#'   `stream$samples`, and the samples left out because they had no reads in the table or in any one of
#'   the draws.
#' @export
streamDistance <- function(stream, ps, metric, cachePath = NULL) {
  where <- paste0("streamDistance: stream '", stream$label, "' ")
  if (!length(stream$metrics)) stop(where, "has no distances.", call. = FALSE)
  if (!metric %in% stream$metrics)
    stop(where, "does not support '", metric, "'; it supports: ",
         paste(stream$metrics, collapse = ", "), ".", call. = FALSE)
  tooFew <- function() stop(where, "has fewer than 2 samples with reads in every table.", call. = FALSE)

  # .cacheExtra: Cache() does not see dimnames, nor the code of the helpers
  if (stream$kind == "recipe") {
    if (is.na(stream$reps) || stream$reps < 1) stop(where, "needs reps of 1 or more.", call. = FALSE)
    src <- .drawSource(stream, ps, "streamDistance")
    set <- if (metric == "unifrac") "unifrac" else "counts"
    tree <- if (set == "unifrac") .streamTree(ps, src$taxa, where)
    depth <- as.numeric(stream$depth); reps <- as.integer(stream$reps); seed <- as.integer(stream$seed)
    out <- if (is.null(cachePath)) {
      .drawDistances(src$counts, src$taxa, depth, reps, seed, set, tree)
    } else {
      dropCacheAttr(reproducible::Cache(
        .drawDistances, counts = src$counts, taxa = src$taxa, depth = depth, reps = reps, seed = seed,
        metricSet = set, tree = tree, .cacheExtra = list(dimnames(src$counts), .distanceCode()), cachePath = cachePath,
        userTags = c("streamDistance", costTags("core/streamDistance", taxa = ncol(src$counts),
                                                samples = nrow(src$counts), rarefyReps = reps,
                                                backend = set))))
    }
    if (is.null(out$mean)) tooFew()
    mean <- out$mean[[metric]]; rms <- out$rms[[metric]]
  } else {
    m <- .sampleMatrix(streamTable(stream, ps))
    m <- m[intersect(stream$samples, rownames(m)), , drop = FALSE]
    if (metric != "aitchison") m <- m[rowSums(m) > 0, , drop = FALSE]
    if (nrow(m) < 2L) tooFew()
    tree <- if (metric == "unifrac") .streamTree(ps, colnames(m), where)
    mean <- rms <- if (is.null(cachePath)) {
      .distanceMatrix(m, metric, tree)
    } else {
      dropCacheAttr(reproducible::Cache(.distanceMatrix, m = m, metric = metric, tree = tree,
                                        .cacheExtra = list(dimnames(m), .distanceCode()), cachePath = cachePath,
                                        userTags = "streamDistance"))
    }
  }
  list(mean = .asDist(mean, metric), rms = .asDist(rms, metric),
       dropped = setdiff(stream$samples, rownames(mean)))
}

#' The distances between some of the samples, in the order given
#'
#' Exact, because a distance depends only on its own two samples.
#' @param d a `dist` with sample labels.
#' @param samples sample names.
#' @return a `dist`.
#' @export
subsetDistance <- function(d, samples) {
  unknown <- setdiff(samples, attr(d, "Labels"))
  if (length(unknown))
    stop("subsetDistance: samples not in the distance: ", paste(utils::head(unknown, 5), collapse = ", "),
         ".", call. = FALSE)
  .asDist(as.matrix(d)[samples, samples, drop = FALSE], attr(d, "method"))
}
