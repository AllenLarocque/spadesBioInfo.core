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
                         c("subset", "response", "structure", "term"),
                         c("estimate", "std_error", "conf_low", "conf_high", "p_value",
                           "model_id", "formula", "family", "sample_source")),
      glance = src("fitResponseModels", "glance", c("subset", "model_id"),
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
