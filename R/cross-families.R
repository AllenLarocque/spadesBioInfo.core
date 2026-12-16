# The cross-run family registry and subset selection.

#' The families the cross-run comparison knows, with their sources and compare functions.
#' @return named list; each entry is `list(kind = "compare", sources, compare)`.
#' @export
crossFamilyRegistry <- function() {
  src <- crossSource
  list(
    assembly = list(kind = "compare", compare = compareAssembly, sources = list(
      nst = src("communityAssemblyNST", "nstResults",
                c("subset", "metric_space", "comparison", "group", "group2", "index"),
                c("value", "boot_p")),
      snm = src("communityAssemblySNM", "snmResults",
                c("subset", "source", "metric", "comparison", "group", "group2"),
                c("value", "boot_p")),
      fava = src("communityAssemblyFAVA", "favaResults",
                 c("subset", "comparison", "group", "group2"), c("fava", "boot_p")),
      icamp = src("communityAssemblyICAMP", "icampProcesses",
                  c("subset", "group", "group2", "process"),
                  c("importance", "ci_lower", "ci_upper")),
      icampSignal = src("communityAssemblyICAMP", "icampSignal", "subset",
                        c("fallback", "n_bins", "ra_sig_adj", "mean_r", "r_cumulative_ds",
                          "p_cumulative_ds", "n_samples")))),
    alpha = list(kind = "compare", compare = compareAlpha, sources = list(
      alpha = src("calcAlphaDiversity", "alphaBySample", c("sampleId", "subset"), character(0),
                  extra = function(n) intersect(alphaMetricColumns(), n)),
      phylo = src("calcPhyloDiversity", "phyloBySample", c("sampleId", "subset"), character(0),
                  extra = function(n) intersect(phyloMetricColumns(), n)))),
    response = list(kind = "compare", compare = compareResponse, sources = list(
      coefficients = src("fitResponseModels", "coefficients",
                         c("cohort", "subset", "response", "structure", "term"),
                         c("estimate", "std_error", "conf_low", "conf_high", "p_value",
                           "model_id", "formula", "family", "sample_source")),
      glance = src("fitResponseModels", "glance", c("cohort", "subset", "model_id"),
                   c("n_obs", "converged")))),
    community = list(kind = "compare", compare = compareCommunity, sources = list(
      ordination = src("unconstrainedOrdination", "unconstrainedOrdinationComparison",
                       c("subset", "method"),
                       c("distance", "permanova_F", "permanova_R2", "permanova_p",
                         "betadisper_F", "betadisper_p")),
      rda = src("constrainedOrdination", "constrainedOrdinationSummary", c("subset", "method"),
                c("transform_or_distance", "r2", "adj_r2", "overall_p_restricted")),
      da = src("differentialAbundance", "daResults",
               c("subset", "engine", "model", "rank", "structure", "coef_type", "coef_name",
                 "taxon"),
               c("qval", "N", "error"), unique = FALSE)))
  )
}

#' The streams that can be compared: those every amplicon has.
#'
#' Amplicons are compared only on the same stream label. Check draws (`-r<i>`) are left out. Rows
#' without a stream count as one shared label, so `NA` is returned when every amplicon has such rows.
#' @param rows data.frame with an `amplicon` column and, for runs that have them, `stream`.
#' @param amplicons amplicon names.
#' @return character vector of labels (and perhaps `NA`), in the order of the first amplicon's rows.
#' @export
selectStreams <- function(rows, amplicons) {
  stream <- .streamOf(rows)
  per <- lapply(amplicons, function(a) unique(stream[rows$amplicon == a]))
  shared <- if (length(per)) Reduce(intersect, per) else character()
  shared[!grepl("-r[0-9]+$", shared)]
}

#' Choose the subsets a cross-run comparison shows.
#' @param rows data.frame with `amplicon` and `subset` columns (stacked rows of a family).
#' @param subsets `"shared"` (subsets present for every amplicon) or subset names that every
#'   amplicon must have.
#' @param amplicons amplicon names.
#' @return character vector of selected subsets.
#' @export
selectSubsets <- function(rows, subsets, amplicons) {
  per <- lapply(amplicons, function(a) unique(as.character(rows$subset[rows$amplicon == a])))
  names(per) <- amplicons
  if (identical(subsets, "shared")) {
    return(sort(Reduce(intersect, per)))
  }
  for (s in subsets) for (a in amplicons) {
    if (!(s %in% per[[a]])) stop(sprintf("subset '%s' missing in %s", s, a), call. = FALSE)
  }
  unique(subsets)
}

#' Check subset pairs (one subset per amplicon) and flatten them to a table.
#' @param pairs list of named character vectors (names are amplicons, values subsets).
#' @param amplicons amplicon names, in the order the label uses.
#' @param available named list: amplicon -> its subset names.
#' @return data.frame(label, amplicon, subset), one row per pair and amplicon.
#' @export
validateSubsetPairs <- function(pairs, amplicons, available) {
  out <- list()
  for (p in pairs) {
    bad <- setdiff(amplicons, names(p))
    if (length(bad)) stop(sprintf("subsetPairs: %s:<missing> not found", bad[1L]), call. = FALSE)
    badN <- which(duplicated(names(p)) | !(names(p) %in% amplicons))
    if (length(badN)) {
      stop(sprintf("subsetPairs: %s:%s not found", names(p)[badN[1L]], p[[badN[1L]]]), call. = FALSE)
    }
    p <- p[amplicons]
    for (a in amplicons) {
      if (!(p[[a]] %in% available[[a]])) {
        stop(sprintf("subsetPairs: %s:%s not found", a, p[[a]]), call. = FALSE)
      }
    }
    lab <- paste0(names(p), ":", p, collapse = "|")
    out[[length(out) + 1L]] <- data.frame(label = lab, amplicon = amplicons,
                                          subset = unname(as.character(p)),
                                          stringsAsFactors = FALSE)
  }
  if (length(out)) do.call(rbind, out)
  else data.frame(label = character(), amplicon = character(), subset = character(),
                  stringsAsFactors = FALSE)
}

# Stack the amplicon/subset columns of the named sources (absent or empty ones are skipped).
.stackSubsets <- function(rows, names) {
  parts <- lapply(rows[intersect(names, names(rows))], function(x) {
    if (is.null(x) || !nrow(x)) NULL
    else data.frame(amplicon = as.character(x$amplicon), subset = as.character(x$subset),
                    stringsAsFactors = FALSE)
  })
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (length(parts)) unique(do.call(rbind, parts))
  else data.frame(amplicon = character(), subset = character(), stringsAsFactors = FALSE)
}

# Per-amplicon value from a named vector or list; NA when the name is missing.
.perAmplicon <- function(x, a) {
  if (!is.null(x) && a %in% names(x) && length(x[[a]]) == 1L) as.numeric(x[[a]]) else NA_real_
}

# Selected subsets for a family plus a `no_shared_subset` coverage row when there are none.
.chooseSubsets <- function(family, stacked, params) {
  want <- if (is.null(params$subsets)) "shared" else params$subsets
  amps <- params$amplicons
  # Named subsets are checked only against amplicons that have rows; the others are coverage rows.
  if (!identical(want, "shared")) amps <- intersect(amps, unique(as.character(stacked$amplicon)))
  sel <- selectSubsets(stacked, want, amps)
  cov <- emptyCoverage()
  if (!length(sel) && nrow(stacked)) {
    det <- vapply(params$amplicons, function(a) {
      paste0(a, ": ", paste(sort(stacked$subset[stacked$amplicon == a]), collapse = ","))
    }, "")
    cov <- data.frame(family = family, amplicon = NA_character_, module = NA_character_,
                      table = NA_character_, status = "no_shared_subset",
                      detail = paste(det, collapse = "; "), stringsAsFactors = FALSE)
  }
  list(selected = sel, coverage = cov)
}

# Keep the rows of one source whose stream every amplicon with rows here has; a source that only one run
# has keeps its rows. `within` names a column whose values are matched separately. The coverage rows say
# what is left out: status `no_shared_stream` where nothing is shared, `present` with a "not compared"
# detail where other streams are. Check draws are never compared and not listed.
.matchStreams <- function(family, source, x, amplicons, within = NULL) {
  unit <- if (is.null(within)) rep("", nrow(x)) else as.character(x[[within]])
  keep <- rep(FALSE, nrow(x))
  listed <- function(y) {
    paste(vapply(intersect(amplicons, y$amplicon), function(a) {
      s <- unique(y$stream[y$amplicon == a])
      paste0(a, ": ", paste(ifelse(is.na(s), "no label", s), collapse = ","))
    }, ""), collapse = "; ")
  }
  units <- unique(unit)
  none <- some <- character()
  for (k in seq_along(units)) {
    i <- which(unit == units[k])
    y <- x[i, c("amplicon", "stream")]
    shared <- selectStreams(y, intersect(amplicons, y$amplicon))
    keep[i] <- y$stream %in% shared
    out <- y[!keep[i] & !grepl("-r[0-9]+$", y$stream), ]
    if (!length(shared)) none[units[k]] <- listed(y)
    else if (nrow(out)) some[units[k]] <- listed(out)
  }
  src <- crossFamilyRegistry()[[family]]$sources[[source]]
  row <- function(det, status, prefix = "") {
    if (!length(det)) return(emptyCoverage())
    if (!is.null(within)) det <- vapply(unique(det), function(d)
      paste0(paste(names(det)[det == d], collapse = ", "), " (", d, ")"), "")
    data.frame(family = family, amplicon = NA_character_, module = src$module, table = src$table,
               status = status, detail = paste0(prefix, paste(det, collapse = "; ")),
               stringsAsFactors = FALSE)
  }
  list(rows = x[keep, , drop = FALSE],
       coverage = rbind(row(none, "no_shared_stream"), row(some, "present", "not compared: ")))
}

# Compare one family stream by stream. `sources` are the tables whose streams are matched, each on its
# own; the other tables in `rows` are only joined to them. `one(rows, selected, stream)` gets the rows of
# one stream and its selected subsets and returns a named list of tables, which are stacked behind a
# leading `stream` column.
.compareByStream <- function(family, rows, params, sources, one, within = NULL) {
  rows <- lapply(rows[!vapply(rows, is.null, logical(1))], function(x) { x$stream <- .streamOf(x); x })
  sources <- intersect(sources, names(rows))
  want <- if (is.null(params$subsets)) "shared" else params$subsets
  stacked <- .stackSubsets(rows, sources)
  inFamily <- unique(stacked$amplicon)
  # A named subset that a run lacks altogether is an error; one missing in a single stream is not.
  if (!identical(want, "shared")) selectSubsets(stacked, want, intersect(params$amplicons, inFamily))

  coverage <- list(emptyCoverage())
  for (nm in sources) {
    m <- .matchStreams(family, nm, rows[[nm]], params$amplicons, within)
    rows[[nm]] <- m$rows
    coverage <- c(coverage, list(m$coverage))
  }
  addStream <- function(tables, stream) lapply(tables, function(x)
    data.frame(stream = rep(stream, nrow(x)), x, stringsAsFactors = FALSE, check.names = FALSE))
  parts <- list()
  for (s in unique(unlist(lapply(rows[sources], function(x) x$stream)))) {
    r <- lapply(rows, function(x) x[x$stream %in% s, , drop = FALSE])
    sub <- .stackSubsets(r, sources)
    # A run that has the family but no table on this stream does not hold its subsets back.
    p <- params
    p$amplicons <- setdiff(params$amplicons, setdiff(inFamily, sub$amplicon))
    if (!identical(want, "shared"))
      p$subsets <- intersect(want, selectSubsets(sub, "shared", p$amplicons))
    ch <- .chooseSubsets(family, sub, p)
    if (!is.na(s) && nrow(ch$coverage)) ch$coverage$detail <- paste0("stream ", s, " - ", ch$coverage$detail)
    coverage <- c(coverage, list(ch$coverage))
    parts <- c(parts, list(addStream(one(r, ch$selected, s), s)))
  }
  if (!length(parts)) parts <- list(addStream(one(list(), character(), NA_character_), NA_character_))
  tables <- lapply(stats::setNames(names(parts[[1L]]), names(parts[[1L]])), function(n) {
    x <- do.call(rbind, lapply(parts, `[[`, n))
    rownames(x) <- NULL
    x
  })
  list(tables = tables, coverage = do.call(rbind, coverage))
}
