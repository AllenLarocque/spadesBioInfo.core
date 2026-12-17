# Normalisation streams: a stream is a small recipe (no counts) saying how to
# normalise `ps_filtered`. See docs/superpowers/specs/2026-12-02-normalization-streams-design.md.

.streamMethod <- function(kind, serves, properties = character(), metrics = character(),
                          depths = "none", exploratory = FALSE)
  list(kind = kind, serves = serves, properties = properties, metrics = metrics,
       depths = depths, exploratory = exploratory)

#' The stream method table: for each method its `kind` (`"table"` or `"recipe"`),
#' what it `serves` (`table`, `alpha`, `distance`, `draws`), the `properties` its
#' output guarantees, the distance `metrics` it supports, whether it takes a depth
#' (`depths`: `"none"`, `"base"` or `"each"`) and whether it is `exploratory`.
#' @export
streamMethods <- function() {
  drawMetrics <- c("bray", "jaccard", "unifrac", "hellinger")
  list(
    raw = .streamMethod("table", "table", "integerCounts"),
    rawDepth = .streamMethod("table", c("table", "alpha"), "integerCounts"),
    relative = .streamMethod("table", c("table", "distance"), "compositional", c("bray", "hellinger")),
    presence = .streamMethod("table", c("table", "distance"), c("presence", "equalDepth"),
                             c("jaccard", "unifrac"), "base"),
    clr = .streamMethod("table", c("table", "distance"), "compositional", "aitchison"),
    singleRarefaction = .streamMethod("table", c("table", "alpha", "distance"),
                                      c("integerCounts", "equalDepth"), drawMetrics, "base"),
    analyticRarefaction = .streamMethod("recipe", "alpha", depths = "each"),
    repeatedRarefaction = .streamMethod("recipe", c("distance", "draws"),
                                        c("integerCounts", "equalDepth"), drawMetrics, "each"),
    asymptotic = .streamMethod("recipe", "alpha", exploratory = TRUE),
    coverageRarefaction = .streamMethod("recipe", "alpha", exploratory = TRUE),
    # stored tables, built by normalize's own registry; never in a default plan
    SRS = .streamMethod("table", "table", c("integerCounts", "equalDepth"), depths = "each"),
    VST = .streamMethod("table", "table"))
}

#' A stream: the recipe for one normalised view of `ps_filtered`. `samples` are
#' the sample ids it covers, `taxa` (optional) the subset it is cut to. `table`
#' is only for the stored methods `SRS` and `VST`, and already holds just those samples.
#' @export
newStream <- function(label, method, samples, depth = NA_real_, reps = NA_integer_,
                      seed = NA_integer_, taxa = NULL, params = list(), table = NULL) {
  m <- streamMethods()[[method]]
  if (is.null(m)) stop("newStream: unknown method '", method, "'.", call. = FALSE)
  if (!identical(sub("@.*$", "", label), method))
    stop("newStream: label '", label, "' does not belong to method '", method, "'.", call. = FALSE)
  structure(list(label = label, method = method, kind = m$kind, depth = depth, reps = reps,
                 seed = seed, samples = samples, taxa = taxa, params = params,
                 properties = m$properties, metrics = m$metrics, table = table),
            class = "normStream")
}

#' One rarefaction to `depth`, seeded for determinism. Samples below `depth` are
#' dropped and zero-sum taxa pruned; every kept sample sums to exactly `depth`.
#' The table is the same on a parallel worker, and the caller's random number state is
#' left unchanged.
#' @export
rarefyOnce <- function(ps, depth, seed) {
  keep <- phyloseq::sample_names(ps)[phyloseq::sample_sums(ps) >= depth]
  if (!length(keep)) stop("rarefyOnce: no sample reaches depth ", depth, ".", call. = FALSE)
  ps <- phyloseq::prune_samples(keep, ps)
  ps <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps) > 0, ps)
  .withSeed(seed, suppressMessages(
    phyloseq::rarefy_even_depth(ps, sample.size = depth, rngseed = seed, replace = FALSE,
                                trimOTUs = FALSE, verbose = FALSE)))
}

# Apply `f` to the counts as a samples x taxa matrix, keeping the table's orientation.
.mapCounts <- function(ps, f) {
  tar <- phyloseq::taxa_are_rows(ps)
  m <- as(phyloseq::otu_table(ps), "matrix")
  out <- f(if (tar) t(m) else m)
  phyloseq::otu_table(ps) <- phyloseq::otu_table(if (tar) t(out) else out, taxa_are_rows = tar)
  ps
}

# Stop when the stream names samples or taxa that `ps` does not have.
.checkStreamIds <- function(stream, ps, caller) {
  check <- function(ids, have, what) {
    missing <- setdiff(ids, have)
    if (length(missing))
      stop(caller, ": stream '", stream$label, "' names ", what, " not in ps: ",
           paste(utils::head(missing, 5), collapse = ", "), ".", call. = FALSE)
  }
  check(stream$samples, phyloseq::sample_names(ps), "samples")
  check(stream$taxa, phyloseq::taxa_names(ps), "taxa")
}

# A subset has too few reads in a stream to analyse: inside mapStreams() skip that subset, elsewhere
# stop. A restart, not an error class to catch: an error raised while R evaluates the argument of an S4
# generic, as in otu_table(streamTable(...)), reaches the caller without its class.
.stopTooFewReads <- function(...) {
  skip <- findRestart("streamSkipSubset")
  if (is.null(skip)) stop(..., call. = FALSE)
  invokeRestart(skip, paste0(...))
}

#' The finished phyloseq for a table stream. Built from the samples in
#' `stream$samples` (in `ps`'s own order), normalised as a whole, then cut to
#' `stream$taxa` when set. Stops for recipes, which have no single table, and when none of the
#' subset's taxa are in the table ([mapStreams()] then skips that subset).
#' @export
streamTable <- function(stream, ps) {
  if (stream$kind == "recipe") {
    use <- if (stream$method == "repeatedRarefaction") "use the draws (streamDraw / streamDistance)"
           else "calcAlphaDiversity computes it from the counts"
    stop("streamTable: stream '", stream$label, "' has no single table; ", use, ".", call. = FALSE)
  }
  .checkStreamIds(stream, ps, "streamTable")

  if (stream$method %in% c("SRS", "VST")) {
    if (is.null(stream$table))
      stop("streamTable: stream '", stream$label, "' has no stored table.", call. = FALSE)
    out <- stream$table
  } else {
    ps <- phyloseq::prune_samples(phyloseq::sample_names(ps) %in% stream$samples, ps)
    out <- switch(stream$method,
      raw = , rawDepth = ps,
      relative = phyloseq::transform_sample_counts(ps, function(x) if (sum(x) == 0) x else x / sum(x)),
      clr = {
        pc <- stream$params$pseudocount
        .mapCounts(ps, function(m) if (is.null(pc)) clrTransform(m) else clrTransform(m, pc))
      },
      singleRarefaction = rarefyOnce(ps, stream$depth, stream$seed),
      presence = .mapCounts(rarefyOnce(ps, stream$depth, stream$seed), function(m) (m > 0) * 1),
      stop("streamTable: no builder for method '", stream$method, "'.", call. = FALSE))
  }
  if (!is.null(stream$taxa)) {
    keep <- phyloseq::taxa_names(out) %in% stream$taxa
    if (!any(keep))
      .stopTooFewReads("streamTable: stream '", stream$label, "' has none of the subset's taxa.")
    out <- phyloseq::prune_taxa(keep, out)
  }
  out
}
